#!/bin/bash
# Measure PEAK GPU MEMORY against token count, to set the study's token budget.
#
#   sbatch experiments/modified_nt/scripts/probe_memory.slurm <input.json>
#
# The 2048-token budget was self-imposed and is the binding constraint on the whole
# study: it is what cut the usable pool from 84 targets to 14. Nothing had measured
# what a job of that size actually costs, so the budget was a guess. This samples
# nvidia-smi while a real prediction runs and reports the maximum, which needs no
# change to predict_rna.py and counts the allocator's reserved memory, fragmentation
# included -- which is what actually makes a job die.
#
# One seed, one sample: peak memory is set by the forward pass, not by how many
# samples are drawn.
#SBATCH --job-name=modnt_probe
#SBATCH --account=wnk@h100
#SBATCH -C h100
#SBATCH --qos=qos_gpu_h100-dev
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=24
#SBATCH --hint=nomultithread
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.out
set -uo pipefail          # NOT -e: an OOM is a RESULT here, not a crash

INPUT=$1
NAME=$(basename "$INPUT" .json)
OUT=$SCRATCH/nucleo_runs/modnt_probe_${NAME}_${SLURM_JOB_ID}

cd "$SLURM_SUBMIT_DIR"
module purge
module load arch/h100
module load miniforge/26.9.4-2
CONDA_ENV=${NUCLEO_CONDA_ENV:-/lustre/fswork/projects/rech/wnk/$USER/conda/envs/nucleo}
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"
set -a; . ./.env; set +a
export PYTHONPATH=$PWD
mkdir -p "$OUT"

# Sample GPU memory every 2 s for as long as the prediction runs.
( while true; do
    nvidia-smi --query-gpu=memory.used,memory.total --format=csv,noheader,nounits
    sleep 2
  done ) > "$OUT/gpu_mem.csv" &
SAMPLER=$!
trap 'kill $SAMPLER 2>/dev/null' EXIT

start=$(date +%s)
python runner/predict_rna.py --use_wandb False \
  --input_json_path "$INPUT" \
  --dump_dir "$OUT" \
  --load_checkpoint_dir release_data/checkpoints --model_name nucleo_post_casp \
  --use_msa False \
  --seeds 101 --sample_diffusion.N_sample 1 \
  --ranking.top_n 1 --ranking.rank_by plddt
rc=$?
end=$(date +%s)
kill $SAMPLER 2>/dev/null

peak=$(sort -t, -k1 -n "$OUT/gpu_mem.csv" | tail -1 | cut -d, -f1 | tr -d ' ')
total=$(head -1 "$OUT/gpu_mem.csv" | cut -d, -f2 | tr -d ' ')
ntok=$(grep -h N_token "$SLURM_SUBMIT_DIR/modnt_probe_${SLURM_JOB_ID}.out" 2>/dev/null \
        | sed -E 's/.*N_token ([0-9]+).*/\1/' | head -1)
ncif=$(find "$OUT" -name '*_sample_*.cif' | wc -l)
oom=$(grep -ci "out of memory\|CUDA error" "$SLURM_SUBMIT_DIR/modnt_probe_${SLURM_JOB_ID}.out" 2>/dev/null || echo 0)

{
  echo "input=$INPUT"
  echo "n_token=${ntok:-unknown}"
  echo "peak_mib=$peak  total_mib=$total"
  echo "headroom_mib=$(( total - peak ))"
  echo "seconds=$(( end - start ))"
  echo "exit_code=$rc  n_cif=$ncif  oom_lines=$oom"
  echo "verdict=$( [ "$ncif" -gt 0 ] && echo FITS || echo DOES_NOT_FIT )"
} | tee "$OUT/probe.txt"
