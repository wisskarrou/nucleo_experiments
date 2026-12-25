#!/bin/bash
# Template: one predict_rna.py job on one Jean Zay GPU. Copy it per experiment and edit the #SBATCH lines and the
# command, then submit from the Jean Zay checkout:  sbatch scripts/jz/predict.slurm <run_name> <input_json>
#
# H100 (sm_90), NOT V100: the pinned torch 2.7.1+cu128 is compiled for sm_75/80/86/90/100/120 only, so on a V100
# (sm_70) every kernel dies with "no kernel image is available for execution on the device". Job 376232 proved it,
# and still exited 0 -- hence the output check at the end of this script.
#SBATCH --job-name=nucleo_predict
#SBATCH --account=wnk@h100
#SBATCH -C h100                # gpu_p6, 80 GB H100 (sm_90)
#SBATCH --qos=qos_gpu_h100-dev # dev QOS: short queue, wall time capped at 2h
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=24     # gpu_p6: 24 cores per GPU
#SBATCH --hint=nomultithread
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.out
set -euo pipefail

RUN=$1
INPUT_JSON=$2
OUT=$SCRATCH/nucleo_runs/$RUN

cd "$SLURM_SUBMIT_DIR"
module purge
module load arch/h100
module load miniforge/26.9.4-2
# `conda activate` is a shell function: in a non-interactive shell it is a silent no-op unless the hook is sourced
# first, which leaves PATH on the system python. The env also sits outside the default envs_dirs (the pyg project's
# WORK ran out of inodes), so it is named by prefix, not by name.
CONDA_ENV=${NUCLEO_CONDA_ENV:-/lustre/fswork/projects/rech/wnk/$USER/conda/envs/nucleo}
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"
[[ $(command -v python) == "$CONDA_ENV"/* ]] || { echo "env not active: python is $(command -v python)" >&2; exit 1; }
# .env is not mirrored by push.sh: the Jean Zay checkout carries its own, from .env.example.
[[ -f .env ]] || { echo "no .env in $PWD: copy .env.example and fill it (docs/install.md section 2)" >&2; exit 1; }
set -a; . ./.env; set +a
export PYTHONPATH=$PWD

mkdir -p "$OUT"
echo "run=$RUN input=$INPUT_JSON host=$(hostname) gpu=$(nvidia-smi --query-gpu=name --format=csv,noheader) code=$(cat .pushed_rev)" | tee "$OUT/job_${SLURM_JOB_ID}.meta"
cp "$INPUT_JSON" "$OUT/"

python runner/predict_rna.py --use_wandb False \
  --input_json_path "$INPUT_JSON" \
  --dump_dir "$OUT" \
  --load_checkpoint_dir release_data/checkpoints --model_name nucleo_post_casp \
  --seeds 101 --sample_diffusion.N_sample 5 \
  --ranking.top_n 5 --ranking.rank_by plddt

# predict_rna.py catches a per-sample failure, writes it under ERR/ and still exits 0, so a run that produced no
# structure looks like a finished job. Decide on the outputs instead.
# Count by find, not by glob: predictions sit at $OUT/<name>/seed_<n>/predictions/, and a hand-written glob that
# assumes a depth silently reports zero when the layout differs.
shopt -s nullglob
errs=("$OUT"/ERR/*)
n_cif=$(find "$OUT" -type f -name '*.cif' | wc -l)
(( ${#errs[@]} == 0 )) || { echo "FAILED: $OUT/ERR holds ${#errs[@]} file(s):" >&2; head -3 "${errs[0]}" >&2; exit 1; }
(( n_cif > 0 )) || { echo "FAILED: no .cif under $OUT" >&2; exit 1; }
echo "ok: $n_cif structure file(s) under $OUT"
