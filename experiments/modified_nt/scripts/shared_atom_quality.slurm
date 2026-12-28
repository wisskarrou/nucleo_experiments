#!/bin/bash
#SBATCH --job-name=modnt_atomq
#SBATCH --partition=gpu_p13
#SBATCH --gres=gpu:1
#SBATCH --qos=qos_gpu-dev
#SBATCH --account=wnk@v100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --time=02:00:00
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
OUT=$SCRATCH/nucleo_runs/modnt_scores
# See per_residue.slurm: without this the script defaults to the MSA-free runs.
CONDITION=${CONDITION:-}
python -u experiments/modified_nt/scripts/shared_atom_quality.py \
  --runs "$SCRATCH/nucleo_runs" \
  --shared-refs "$OUT/shared_refs" \
  --targets ${TARGETS:-9s1d 11zj 9j5p 13fn 9sfq 9sdf} \
  --per-arm "${PERARM:-25}" \
  ${CONDITION:+--condition "$CONDITION"} \
  --out "$OUT/${TAG:-shared_atom_quality${CONDITION:+_$CONDITION}}.tsv"
