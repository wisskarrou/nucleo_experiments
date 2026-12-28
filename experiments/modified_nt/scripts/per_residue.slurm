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
TARGETS=${TARGETS:-9s1d 11zj 9j5p 13fn 9sfq 9sdf}
# TAG names this job's output files. Per-target jobs run in parallel and would
# otherwise all write $OUT/per_residue.tsv over each other.
# Which MSA condition's runs to read. The sweep scripts default to the MSA-FREE
# series, so a job that does not pass this would silently re-score the old runs
# and write them under an MSA-looking name. The condition is also folded into
# the default TAG so the two conditions cannot overwrite each other's output.
CONDITION=${CONDITION:-}
TAG=${TAG:-per_residue${CONDITION:+_$CONDITION}}

# Shared-atom references: see build_shared_ref.py. Built BEFORE the sweep, since
# the sweep is what consumes them. Only when asked, so the raw-reference numbers
# stay reproducible alongside them.
if [ "${SHARED_REF:-0}" = "1" ]; then
  python -u experiments/modified_nt/scripts/build_shared_ref.py \
    --out "$OUT/shared_refs" --verify-ost --targets $TARGETS
fi

# Four references (9SDQ, 9XTC, 9XTD, 9XTE) carry a component OST's compound
# library knows but gives no one-letter code, and OST refuses the file over its
# own inconsistency about it. SEQRES_PATCH=1 writes copies OST will load, with a
# control that the fallback grouping changes no number; point REFS at the result.
if [ "${SEQRES_PATCH:-0}" = "1" ]; then
  python -u experiments/modified_nt/scripts/ost_seqres_patch.py \
    --out "$OUT/ostseqres_refs" --targets $TARGETS \
    --control "${SEQRES_CONTROL:-9h8g}" --runs "$SCRATCH/nucleo_runs"
fi

# The per-residue sweep is the slow block; SWEEP=0 skips it.
if [ "${SWEEP:-1}" = "1" ]; then
  python -u experiments/modified_nt/scripts/per_residue_sweep.py \
    --runs "$SCRATCH/nucleo_runs" \
    --targets $TARGETS \
    --per-arm "${PERARM:-5}" \
    ${CONDITION:+--condition "$CONDITION"} \
    ${REFS:+--refs "$REFS"} \
    ${SHARED_REFS:+--shared-refs "$SHARED_REFS"} \
    ${NOSTEREO:+--no-stereochecks} \
    --out "$OUT/$TAG.tsv"
fi
