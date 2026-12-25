#!/bin/bash
# Scoring and the OST validation, on the scheduler (AGENTS.md: never a login node).
#
#   sbatch experiments/modified_nt/scripts/score.slurm validate
#   sbatch experiments/modified_nt/scripts/score.slurm sweep
#
# OpenStructure lives in its own env (benchmark/env/nucleo_ost.yml); scoring/tools.py
# runs $NUCLEO_OST. The nucleo env supplies gemmi and the scoring package itself.
#SBATCH --job-name=modnt_score
#SBATCH --account=wnk@v100
#SBATCH --partition=prepost
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --time=06:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.out
set -euo pipefail

MODE=${1:-sweep}
cd "$SLURM_SUBMIT_DIR"

module purge
module load miniforge/26.9.4-2
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate /lustre/fswork/projects/rech/wnk/$USER/conda/envs/nucleo
set -a; . ./.env; set +a
export PYTHONPATH=$PWD

# The OST binary is in the other env; tools.py honours NUCLEO_OST.
export NUCLEO_OST=/lustre/fswork/projects/rech/wnk/$USER/conda/envs/nucleo_ost/bin/ost
[[ -x $NUCLEO_OST ]] || { echo "no ost at $NUCLEO_OST" >&2; exit 1; }
echo "code=$(cat .pushed_rev)  ost=$($NUCLEO_OST --version 2>&1 | head -1)"

case "$MODE" in
  validate)
    python experiments/modified_nt/scripts/validate_ost.py \
      --pairs "$(ls -d $SCRATCH/nucleo_runs/modnt_9s1d_declared/latest/*/seed_101/predictions/*_sample_0.cif 2>/dev/null | head -1):experiments/modified_nt/stage1_gates/refs_assembly1/9S1D.cif.gz"
    ;;
  sweep)
    # Write OUTSIDE the mirror: push.sh runs rsync --delete over this checkout, so
    # a result written into it survives only until the next push.
    mkdir -p "$SCRATCH/nucleo_runs/modnt_scores"
    python experiments/modified_nt/scripts/score_sweep.py \
      --runs "$SCRATCH/nucleo_runs" \
      --out "$SCRATCH/nucleo_runs/modnt_scores/scores.tsv"
    ;;
  *)
    echo "unknown mode: $MODE" >&2; exit 1 ;;
esac
