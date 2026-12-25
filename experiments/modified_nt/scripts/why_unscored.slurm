#!/bin/bash
#SBATCH --job-name=modnt_why
#SBATCH --partition=gpu_p13
#SBATCH --gres=gpu:1
#SBATCH --qos=qos_gpu-dev
#SBATCH --account=wnk@v100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --time=00:40:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.out
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
module purge
module load miniforge/26.9.4-2
source "$(conda info --base)/etc/profile.d/conda.sh"
set -a; . ./.env; set +a
export PYTHONPATH=$PWD
export NUCLEO_OST=/lustre/fswork/projects/rech/wnk/$USER/conda/envs/nucleo_ost/bin/ost
conda activate /lustre/fswork/projects/rech/wnk/$USER/conda/envs/nucleo
echo "code=$(cat .pushed_rev)"
python -u experiments/modified_nt/scripts/why_unscored.py \
  --runs "$SCRATCH/nucleo_runs" --targets ${TARGETS:-9h8g 9h9i} --arms declared parent
