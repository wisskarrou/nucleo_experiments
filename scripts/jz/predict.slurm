#!/bin/bash
# Template: one predict_rna.py job on one Jean Zay GPU. Copy it per experiment and edit the #SBATCH lines and the
# command, then submit from the Jean Zay checkout:  sbatch scripts/jz/predict.slurm <run_name> <input_json>
#
# Not yet validated on Jean Zay: check the account, partition and module names against `idrproj` and `module avail`.
#SBATCH --job-name=nucleo_predict
#SBATCH --account=CHANGE_ME@a100
#SBATCH -C a100
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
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
module load arch/a100   # A100 partition; on H100 use -C h100, account @h100 and arch/h100
module load miniforge
conda activate nucleo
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
