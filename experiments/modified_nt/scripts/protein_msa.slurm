#!/bin/bash
# Protein MSAs for the modified-nucleotide pilot, searched OFFLINE against Jean Zay's
# local ColabFold database.
#
#   sbatch experiments/modified_nt/scripts/protein_msa.slurm
#
# Why not scripts/msa/protein_msa_one.sh: that script posts the sequence to the public
# api.colabfold.com. Jean Zay compute nodes have no network, and sending sequences to an
# outside service is avoidable here because the database is already on the filesystem.
#
# Partition: prepost (3 TB RAM, 20 h). uniref30_2302_db.idx alone is 228 GB; a 191 GB
# cpu_p1 node would thrash.
#SBATCH --job-name=modnt_msa
#SBATCH --account=wnk@v100
#SBATCH --partition=prepost
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=32
#SBATCH --hint=nomultithread
#SBATCH --time=10:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.out
set -euo pipefail

CF=/lustre/fshomisc/sup/hpe/pub/miniforge/26.1.1-3/envs/colabfold-1.6.3-v100/bin
DB=/lustre/fsmisc/dataset/ColabFold/230517
# QUERY/OUT are overridable: the 9SDQ chains were searched after the first seven,
# against the same database, rather than re-running the whole set.
QUERY=${QUERY:-experiments/modified_nt/inputs/proteins.fasta}
OUT=${OUT:-$SCRATCH/nucleo_runs/modnt_protein_msa}

cd "$SLURM_SUBMIT_DIR"
[[ -f $QUERY ]] || { echo "no query fasta: $QUERY" >&2; exit 1; }
[[ -d $DB ]] || { echo "no ColabFold db: $DB" >&2; exit 1; }
mkdir -p "$OUT"

{
  echo "code=$(cat .pushed_rev)"
  echo "host=$(hostname) cpus=$SLURM_CPUS_PER_TASK"
  echo "db=$DB"
  echo "query=$QUERY ($(grep -c '^>' "$QUERY") sequences)"
} | tee "$OUT/job_${SLURM_JOB_ID}.meta"

"$CF/colabfold_search" \
  --mmseqs "$CF/mmseqs" \
  --db1 uniref30_2302_db \
  --db3 colabfold_envdb_202108_db \
  --use-env 1 \
  --use-templates 0 \
  --db-load-mode 0 \
  --threads "$SLURM_CPUS_PER_TASK" \
  "$QUERY" "$DB" "$OUT"

n=$(ls "$OUT"/*.a3m 2>/dev/null | wc -l)
(( n > 0 )) || { echo "FAILED: no a3m written under $OUT" >&2; exit 1; }
echo "ok: $n a3m files under $OUT"
for f in "$OUT"/*.a3m; do
  echo "  $(basename "$f"): $(grep -c '^>' "$f") sequences"
done
