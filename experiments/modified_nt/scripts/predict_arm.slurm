#!/bin/bash
# One arm of one target of the modified-nucleotide pilot, on one H100.
#
#   sbatch experiments/modified_nt/scripts/predict_arm.slurm <pdb_id> <arm>
#
# Submitted from the Jean Zay checkout ($SCRATCH/nucleo_experiments).
# Outputs: $SCRATCH/nucleo_runs/modnt_<pdb_id>_<arm>/
#
# MSA policy: --use_msa False, for EVERY arm and every target, in THIS series.
# MSA-free is uniform, identical across arms, and recorded here. It lowers absolute
# accuracy; the arm contrast is what is measured. A protein-MSA series is a separate,
# crossed condition and its runs must never be pooled with these.
#
# Stoichiometry and cofactors come from biological assembly 1 (scripts/fetch_refs.py
# and scripts/build_inputs.py), not the asymmetric unit. The first series used the
# ASU and so asked for 5 copies of a 1:1 complex at 21HP (tm 0.067) and half a
# homodimer at 9SFQ.
#
# Templates: off. A homologous template silently carries the structural consequence
# of a modification, and template CSVs are C1'-only so the channel cannot express
# chemistry anyway.
#SBATCH --job-name=modnt
#SBATCH --account=wnk@h100
#SBATCH -C h100
#SBATCH --qos=qos_gpu_h100-t3
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=24
#SBATCH --hint=nomultithread
# 10 h, not 2. A 1450-token job runs 25 samples in 7.5 min, but cost grows with the
# square of the token count and predict_rna.py serialises the diffusion sample axis
# above 2560 tokens (update_inference_configs), so a target near the 3840-token
# budget is a different order of runtime. qos_gpu_h100-t3 allows 20 h.
#SBATCH --time=10:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.out
set -euo pipefail

PDB=$1
ARM=$2
# Sampling budget. The sham placements run as one job over a multi-entry JSON and
# SHARE one arm's budget: placement, not sampling, is the dominant error in that
# arm (placement sd 0.0994 vs per-sample sd 0.0249, with the SE of an arm mean over
# 25 samples already at 0.0050), so spreading the same structures across three
# placements nearly halves its SE instead of tripling the GPU cost.
case "$ARM" in
  sham_all) SEEDS=${SEEDS:-101,102,103}; NSAMP=${NSAMP:-3} ;;   # 3x3 per entry x3 = 27
  *)        SEEDS=${SEEDS:-101,102,103,104,105}; NSAMP=${NSAMP:-5} ;;  # 25
esac
RUN="modnt_${PDB}_${ARM}"
INPUT_JSON="experiments/modified_nt/inputs/${PDB}/${ARM}.json"
# One directory per JOB, never a reused one. A re-run with the same seeds used to
# overwrite file-for-file, and a re-run with different seeds would have left both
# generations in place for the scorer to average under one label. Two job metas
# already ended up in one directory in the first run, so nothing there could say
# which input produced the structures. `latest` is a convenience symlink only.
OUT=$SCRATCH/nucleo_runs/$RUN/job_${SLURM_JOB_ID}

cd "$SLURM_SUBMIT_DIR"
module purge
module load arch/h100
module load miniforge/26.9.4-2
CONDA_ENV=${NUCLEO_CONDA_ENV:-/lustre/fswork/projects/rech/wnk/$USER/conda/envs/nucleo}
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"
[[ $(command -v python) == "$CONDA_ENV"/* ]] || { echo "env not active: python is $(command -v python)" >&2; exit 1; }
[[ -f .env ]] || { echo "no .env in $PWD: copy .env.example and fill it" >&2; exit 1; }
set -a; . ./.env; set +a
export PYTHONPATH=$PWD

[[ -f $INPUT_JSON ]] || { echo "no input json: $INPUT_JSON" >&2; exit 1; }

mkdir -p "$OUT"
cp "$INPUT_JSON" "$OUT/"
ln -sfn "job_${SLURM_JOB_ID}" "$SCRATCH/nucleo_runs/$RUN/latest"
{
  echo "run=$RUN"
  echo "target=$PDB arm=$ARM"
  echo "input=$INPUT_JSON"
  echo "code=$(cat .pushed_rev)"
  echo "host=$(hostname) gpu=$(nvidia-smi --query-gpu=name --format=csv,noheader)"
  echo "msa=off templates=off relax=none(scored raw)"
  echo "seeds=$SEEDS n_sample=$NSAMP"
  echo "input_sha256=$(sha256sum "$INPUT_JSON" | cut -d" " -f1)"
  # The CCD actually in force, resolved by configs_data, not a guessed directory.
  # `ls release_data/ccd_cache/` named a FALLBACK path and never showed the
  # supplement, which lives under $NUCLEO_DATA_ROOT -- so the one line meant to
  # prove which chemistry was built proved nothing, and a mid-series change of the
  # CCD went unrecorded (9SFQ's declared arm moved 0.725 -> 0.734 between two runs
  # labelled the same, because the first built A1I9V as a parent-substituted U).
  python - <<'PYEOF'
import hashlib, os
from configs.configs_data import data_configs
for key in ("ccd_components_file", "ccd_custom_components_file"):
    p = data_configs.get(key)
    if not p or not os.path.exists(p):
        print(f"{key}=ABSENT:{p}")
        continue
    h = hashlib.sha256(open(p, "rb").read()).hexdigest()[:16]
    print(f"{key}={p} sha256={h}")
from nucleo.data.core import ccd
print(f"custom_ccd_enabled={ccd._custom_ccd_enabled()}")
PYEOF
} | tee "$OUT/job_${SLURM_JOB_ID}.meta"

python runner/predict_rna.py --use_wandb False \
  --input_json_path "$INPUT_JSON" \
  --dump_dir "$OUT" \
  --load_checkpoint_dir release_data/checkpoints --model_name nucleo_post_casp \
  --use_msa False \
  --seeds "$SEEDS" --sample_diffusion.N_sample "$NSAMP" \
  --ranking.top_n 5 --ranking.rank_by plddt

# predict_rna.py catches a per-target failure, writes it under ERR/ and still exits 0.
shopt -s nullglob
errs=("$OUT"/ERR/*)
n_cif=$(find "$OUT" -type f -name '*.cif' | wc -l)
n_entries=$(python -c "import json,sys;print(len(json.load(open(sys.argv[1]))))" "$INPUT_JSON")
echo "input entries=$n_entries"
(( ${#errs[@]} == 0 )) || { echo "FAILED: $OUT/ERR holds ${#errs[@]} file(s):" >&2; head -20 "${errs[0]}" >&2; exit 1; }
(( n_cif > 0 )) || { echo "FAILED: no .cif under $OUT" >&2; exit 1; }
echo "ok: $n_cif structure file(s) under $OUT"
