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
# gpu_p13, not prepost. prepost is 4 nodes with a fixed qos_prepost and no dev QOS;
# at 2 cores these jobs were still scheduled 3-23 hours out on (Priority). The GPU
# goes unused -- OST scoring is CPU work -- but there is no @cpu allocation on this
# project, and per_residue.slurm already runs the same OST scoring on gpu_p13 for
# this reason. 4 cores here is 16 GB (gpu_p13 gives ~4 GB/core), not the 240 GB the
# same request meant on prepost.
#SBATCH --partition=gpu_p13
#SBATCH --gres=gpu:1
#SBATCH --qos=qos_gpu-t3
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
# 2, not 8. IDRIS forbids --mem, so cores ARE the memory dial: on prepost each core
# carries 60 GB, so 8 cores silently reserved 480 GB. score_sweep.py has no
# parallelism (no Pool, no threads) and job 384701 peaked at MaxRSS=193336K = 189 MB,
# so the extra cores bought nothing and the reservation was ~2500x the need -- which
# is what makes these jobs queue for hours behind prepost's 4 nodes.
#SBATCH --cpus-per-task=4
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
    # ARMS defaults to the two arms of this series: the run tree also holds
    # directories from the superseded asymmetric-unit series, whose inputs are a
    # different definition of the same target.
    python experiments/modified_nt/scripts/score_sweep.py \
      --runs "$SCRATCH/nucleo_runs" \
      ${TARGETS:+--targets $TARGETS} \
      --arms ${ARMS:-declared parent} \
      --out "$SCRATCH/nucleo_runs/modnt_scores/${TAG:-scores}.tsv"
    ;;
  localtest)
    # Does the per-residue channel work on structures ALREADY on disk?
    M=$(ls -d $SCRATCH/nucleo_runs/modnt_9s1d_declared/latest/*/seed_101/predictions/*_sample_0.cif 2>/dev/null | head -1)
    python experiments/modified_nt/scripts/local_lddt.py \
      --model "$M" \
      --reference experiments/modified_nt/stage1_gates/refs_assembly1/9S1D.cif.gz \
      --mods "$(python -c "
import json
d=json.load(open('experiments/modified_nt/inputs/9s1d/declared.json'))[0]
print(','.join(str(m['basePosition']) for e in d['sequences'] if 'rnaSequence' in e for m in e['rnaSequence'].get('modifications',[])))")" \
      --keep "$SCRATCH/nucleo_runs/modnt_scores/localtest"
    ;;
  *)
    echo "unknown mode: $MODE" >&2; exit 1 ;;
esac
