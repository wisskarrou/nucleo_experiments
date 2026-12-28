#!/bin/bash
# Step 1 of 2: DOWNLOAD the rMSA sequence databases on Jean Zay, once.
#
#   sbatch experiments/modified_nt/scripts/rmsa_db_fetch.slurm
#   # then, when it has finished:
#   sbatch experiments/modified_nt/scripts/rmsa_db_build.slurm
#
# Output: $SCRATCH/rmsa_db/ holding Rfam.cm (cmpress'd), rfam_annotations.tsv.gz and
# rnacentral.fasta (makeblastdb'd). That directory is what rmsa_job.sh points -db0,
# -db0to1 and -db1 at. It is built once and reused by every query.
#
# RNAcentral only, NO nt. rMSA.pl takes db1 (RNAcentral, Watson strand) and db2 (nt,
# both strands) and requires at least one, not both; this stages db1. nt is 378 GB
# compressed over 521 volumes and would be more than a terabyte built, for extra
# depth that could only reach the five chains of this study longer than 70 nt. The
# omission is a condition of the series, recorded here and in the run meta, not a
# detail: these alignments are shallower than the ones Nucleo was trained on, which
# used RNAcentral AND nt.
#
# Why the work is split in two, and why archive rather than prepost: prepost has
# four nodes, one of them drained, and its queue was quoting a three-hour wait just
# to start. Only this step needs the network, and it needs almost no CPU; archive is
# the data-movement partition, it has an idle node, and it reaches the outside
# through the IDRIS proxy. The CPU-heavy half then runs on gpu_p13, where 151 nodes
# were idle. Compute nodes have no route out, which is why the first attempt died
# and why the two halves cannot be one job.
#
# Resumable: every step is skipped when its product is already in place, so a job
# that hits the wall clock can simply be resubmitted.
#SBATCH --job-name=rmsa_fetch
#SBATCH --account=wnk@v100
#SBATCH --partition=archive
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --time=20:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.out
set -euo pipefail

cd "$SLURM_SUBMIT_DIR"

RMSA=${RMSA:-$WORK/rMSA_src}
DB=${DB:-$SCRATCH/rmsa_db}
BIN="$RMSA/bin"
SCRIPT="$RMSA/database/script"

mkdir -p "$DB"
cd "$DB"

{
  echo "code=$(cat "$SLURM_SUBMIT_DIR/.pushed_rev")"
  echo "host=$(hostname) cpus=$SLURM_CPUS_PER_TASK"
  echo "rmsa=$RMSA ($(cd "$RMSA" && git rev-parse --short HEAD 2>/dev/null || echo unknown))"
  echo "databases=Rfam.cm + rfam_annotations + rnacentral  (nt: deliberately absent)"
  echo "started=$(date -Is)"
} | tee "$DB/job_${SLURM_JOB_ID}.meta"

# curl, not wget: it resumes a part file with -C - and honours the proxy env vars.
#
# Why the loop is shaped like this. EBI currently serves this file badly: it answers
# 200 and then sends nothing, or closes the connection after roughly a gigabyte. The
# first version of this job also used curl's own --retry, which made things WORSE,
# not better: -C - resolves the resume offset once when curl starts, so an internal
# retry restarts the transfer at byte zero and TRUNCATES the part file. Progress was
# being destroyed by the retry flag. Each attempt here is therefore a fresh curl,
# which re-reads the part file and resumes from its real end, and the bytes gained
# are printed per attempt so a stall is visible rather than inferred.
#
# No --retry, deliberately. Do not add it back.
fetch() {  # fetch <url> <dest>
  local url=$1 dest=$2 attempt before after stalled=0
  [[ -s $dest ]] && { echo "have $dest"; return 0; }
  for attempt in $(seq 1 200); do
    before=$(stat -c%s "$dest.part" 2>/dev/null || echo 0)
    if curl -fsSL -C - --connect-timeout 60 --speed-time 120 --speed-limit 1024 \
            --max-time 7200 -o "$dest.part" "$url"; then
      mv "$dest.part" "$dest"
      echo "got $dest ($(stat -c%s "$dest") bytes) after $attempt attempt(s)"
      return 0
    fi
    after=$(stat -c%s "$dest.part" 2>/dev/null || echo 0)
    echo "attempt $attempt: $before -> $after bytes (+$((after - before)))"
    if [[ $after -le $before ]]; then
      stalled=$((stalled + 1))
      # EBI recovers on its own; only give up if it never moves at all.
      if [[ $stalled -ge 40 ]]; then
        echo "no progress in $stalled consecutive attempts; giving up on $url" >&2
        return 1
      fi
      sleep 60
    else
      stalled=0
      sleep 5
    fi
  done
  echo "could not download $url within 200 attempts" >&2
  return 1
}

EBI=https://ftp.ebi.ac.uk/pub/databases
fetch $EBI/RNAcentral/current_release/sequences/rnacentral_species_specific_ids.fasta.gz rnacentral_species_specific_ids.fasta.gz
fetch $EBI/RNAcentral/current_release/rfam/rfam_annotations.tsv.gz rfam_annotations.tsv.gz
fetch $EBI/RNAcentral/current_release/release_notes.txt release_notes.txt
fetch $EBI/Rfam/CURRENT/Rfam.cm.gz Rfam.cm.gz

# Every archive must be intact before hours of CPU go into it. The first attempt at
# this left a 990-byte file of NCBI 404 HTML named like a database; gzip -t is what
# tells that apart from data.
for f in rnacentral_species_specific_ids.fasta.gz rfam_annotations.tsv.gz Rfam.cm.gz; do
  gzip -t "$f" || { echo "corrupt or not gzip: $f" >&2; exit 1; }
done

echo "=== downloaded under $DB ==="
ls -la "$DB"
echo "finished=$(date -Is)"
echo "next: sbatch experiments/modified_nt/scripts/rmsa_db_build.slurm"
