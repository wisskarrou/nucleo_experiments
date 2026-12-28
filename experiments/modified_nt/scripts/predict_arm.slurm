#!/bin/bash
# One arm of one target of the modified-nucleotide pilot, on one H100.
#
#   sbatch experiments/modified_nt/scripts/predict_arm.slurm <pdb_id> <arm>
#
# Submitted from the Jean Zay checkout ($SCRATCH/nucleo_experiments).
# Outputs: $SCRATCH/nucleo_runs/modnt_<pdb_id>_<arm>/
#
# MSA policy: two conditions, selected by MSA= below, never pooled. MSA=0 (the
# default, and the first series) passes --use_msa False, so no chain gets an
# alignment. MSA=1 gives EVERY chain its a3m -- protein from the ColabFold search,
# RNA from rMSA over Rfam + RNAcentral -- and passes --use_msa True. Whichever is
# chosen, it is uniform across arms and targets within a series, and the job meta
# records which ran.
#
# The RNA alignments carry a stated limit: rMSA ran without nt (378 GB compressed,
# not staged at this site), so they are shallower than the ones Nucleo was trained
# on, and seven of the twelve RNA queries are 24 nt or shorter and align to little
# or nothing. Depth per chain is recorded by rmsa_one.slurm, not assumed here.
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
# Sampling budget: 5 seeds x 5 samples = 25 structures per arm.
SEEDS=${SEEDS:-101,102,103,104,105}; NSAMP=${NSAMP:-5}
# MSA=1 runs the crossed protein-MSA condition: the inputs under inputs_msa/, which
# carry an unpairedMsaPath per protein chain, with --use_msa True. The two conditions
# write to different run names and are never pooled. RNA chains have no alignment in
# either condition (no rMSA where these jobs run), so MSA=1 means protein MSAs on.
MSA=${MSA:-0}
if [ "$MSA" = "1" ]; then
  RUN="modnt_${PDB}_${ARM}_msa"
  # The committed inputs carry __MSA_DIR__ and __RNA_MSA_DIR__ instead of real
  # directories, so they are tied to no filesystem and no account; the real ones are
  # substituted into a copy below.
  SRC_JSON="experiments/modified_nt/inputs_msa/${PDB}/${ARM}.json"
  MSA_DIR=${MSA_DIR:-$SCRATCH/nucleo_runs/modnt_protein_msa}
  RNA_MSA_DIR=${RNA_MSA_DIR:-$SCRATCH/nucleo_runs/modnt_rna_msa/a3m}
  USE_MSA=True
else
  RUN="modnt_${PDB}_${ARM}"
  INPUT_JSON="experiments/modified_nt/inputs/${PDB}/${ARM}.json"
  USE_MSA=False
fi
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

[[ -f ${SRC_JSON:-$INPUT_JSON} ]] || { echo "no input json: ${SRC_JSON:-$INPUT_JSON}" >&2; exit 1; }

mkdir -p "$OUT"
if [ "$MSA" = "1" ]; then
  # Materialise beside the output, so the file the model read is kept with the run.
  cp "$SRC_JSON" "$OUT/${ARM}.source.json"
  sed -e "s|__RNA_MSA_DIR__|${RNA_MSA_DIR}|g" -e "s|__MSA_DIR__|${MSA_DIR}|g" \
      "$SRC_JSON" > "$OUT/${ARM}.json"
  # The two placeholders are disjoint -- __MSA_DIR__ needs two underscores before
  # MSA and __RNA_MSA_DIR__ offers only one -- so neither substitution can damage
  # the other and the order does not matter. Both are checked for all the same.
  if grep -q '__MSA_DIR__\|__RNA_MSA_DIR__' "$OUT/${ARM}.json"; then
    echo "an MSA directory placeholder was left unsubstituted in $OUT/${ARM}.json" >&2; exit 1
  fi
  INPUT_JSON="$OUT/${ARM}.json"
else
  cp "$INPUT_JSON" "$OUT/"
fi
# Every a3m the input names must exist AND start with the chain's own sequence. For
# RNA as for protein the loader checks only that the first record has the chain's
# LENGTH, so an alignment of a different molecule of the same length would be used
# without a word -- and with twelve RNA queries keyed by sequence hash, a mix-up
# would be invisible in the output. Depth is printed, not enforced: an alignment of
# one row is a legitimate result for an 8-nt chain and must be recorded, not refused.
if [ "$MSA" = "1" ]; then
  python - "$INPUT_JSON" "$OUT/msa_depths.txt" <<'PYEOF' || exit 1
import json, sys


def first_record_and_depth(path):
    """(first record's sequence, number of records) of an a3m."""
    head, first, rows = None, [], 0
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                rows += 1
                if head is None:
                    head = line
                continue
            if rows == 1:
                first.append(line.strip())
    return head, "".join(first), rows


bad, depths = [], []
for entry in json.load(open(sys.argv[1])):
    for e in entry["sequences"]:
        for kind, key in (("protein", "proteinChain"), ("RNA", "rnaSequence")):
            c = e.get(key)
            if not c:
                continue
            p = c.get("unpairedMsaPath")
            if not p:
                bad.append(f"{kind} chain of {len(c['sequence'])} residues has no unpairedMsaPath")
                continue
            try:
                head, first, rows = first_record_and_depth(p)
            except OSError as exc:
                bad.append(f"{p}: {exc}")
                continue
            if head is None:
                bad.append(f"{p}: not an a3m (no header line)")
                continue
            # a3m insertions are lower case or '.' and are not part of the query row.
            query = "".join(ch for ch in first if not ch.islower() and ch != ".").replace("-", "")
            if query != c["sequence"]:
                bad.append(f"{p}: first record is not this chain's sequence "
                           f"({len(query)} vs {len(c['sequence'])} residues)")
            else:
                depths.append(f"{kind:7} {len(c['sequence']):>4}  {p.rsplit('/', 1)[-1]:<24} rows={rows}")
# Written beside the structures, not only to stdout: the job log lives in the
# pushed checkout, which the next push.sh --delete removes, while pull.sh brings
# $OUT back. For the seven chains of 24 nt or less the depth IS the result of the
# rMSA step, and it must survive with the run it describes.
with open(sys.argv[2], "w") as fh:
    for d in sorted(depths):
        print("msa depth:", d)
        fh.write(d + "\n")
for b in bad:
    print("MSA CHECK FAILED:", b, file=sys.stderr)
sys.exit(1 if bad else 0)
PYEOF
fi

ln -sfn "job_${SLURM_JOB_ID}" "$SCRATCH/nucleo_runs/$RUN/latest"
{
  echo "run=$RUN"
  echo "target=$PDB arm=$ARM"
  echo "input=$INPUT_JSON"
  echo "code=$(cat .pushed_rev)"
  echo "host=$(hostname) gpu=$(nvidia-smi --query-gpu=name --format=csv,noheader)"
  # The condition is read off the input that will be used, not assumed from MSA=1:
  # build_msa_inputs.py --no-rna produces a protein-only input under the same name,
  # and a meta that guessed would label two different conditions identically.
  if [ "$MSA" = "1" ]; then
    echo "msa=$(python -c '
import json, sys
kinds = set()
for entry in json.load(open(sys.argv[1])):
    for e in entry["sequences"]:
        for kind, key in (("protein", "proteinChain"), ("rna", "rnaSequence")):
            c = e.get(key)
            if c and c.get("unpairedMsaPath"):
                kinds.add(kind)
print("+".join(sorted(kinds)) if kinds else "none")
' "$INPUT_JSON") templates=off relax=none(scored raw)"
  else
    echo "msa=off templates=off relax=none(scored raw)"
  fi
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
  --use_msa "$USE_MSA" \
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
