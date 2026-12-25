#!/bin/bash
#SBATCH --job-name=modnt_pres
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
echo "code=$(cat .pushed_rev)  ost=$($NUCLEO_OST --version 2>&1|head -1)"
OUT=$SCRATCH/nucleo_runs/modnt_scores
mkdir -p "$OUT"
python -u experiments/modified_nt/scripts/per_residue_sweep.py \
  --runs "$SCRATCH/nucleo_runs" \
  --targets ${TARGETS:-9s1d 11zj 9j5p 13fn 9sfq 9sdf} \
  --per-arm "${PERARM:-5}" \
  ${SHARED_REFS:+--shared-refs "$SHARED_REFS"} \
  --out "$OUT/per_residue.tsv"

# Shared-atom references: see build_shared_ref.py. Only built when asked, so the
# raw-reference numbers stay reproducible alongside them.
if [ "${SHARED_REF:-0}" = "1" ]; then
  python -u experiments/modified_nt/scripts/build_shared_ref.py \
    --out "$SCRATCH/nucleo_runs/modnt_scores/shared_refs" \
    --targets ${TARGETS:-9s1d 11zj 9j5p 13fn 9sfq 9sdf}
fi

# The shape oracle: the ceiling for any placement-blind method (see shape_oracle.py).
if [ "${ORACLE:-0}" = "1" ]; then
  python -u experiments/modified_nt/scripts/shape_oracle.py \
    --runs "$SCRATCH/nucleo_runs" \
    --targets ${TARGETS:-9s1d 11zj 9j5p 13fn 9sfq 9sdf} \
    --per-arm "${PERARM:-5}" \
    --out "$SCRATCH/nucleo_runs/modnt_scores/shape_oracle.tsv"
fi
