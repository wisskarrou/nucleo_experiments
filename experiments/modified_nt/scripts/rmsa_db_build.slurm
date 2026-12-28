#!/bin/bash
# Step 2 of 2: BUILD the rMSA sequence databases from what rmsa_db_fetch.slurm
# downloaded. No network is used here.
#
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
# Why prepost after all, despite its queue: catRNAcentral merges identical sequences
# across the whole of RNAcentral and has to hold a sequence-to-accession map for tens
# of millions of records. gpu_p13 nodes have 191 GB; prepost has 3 TB, which is the
# reason protein_msa.slurm already runs there ("a 191 GB cpu_p1 node would thrash").
# An out-of-memory kill here would not merely waste the job: combined with a resume,
# it is the one failure that could leave a PARTIAL database that every later search
# would use without complaint. This job runs once, and the wait overlaps the
# download, so the memory headroom is worth more than the queue position. The twelve
# per-query rMSA jobs, which are small, go to gpu_p13 instead.
#
# Every product is written to a temporary name and moved into place only on success,
# so an interrupted build leaves nothing that a resubmission would mistake for a
# finished database. The guards below test the SAME artifact the consumer tests.
#
# Resumable: every step is skipped when its product is already in place, so a job
# that hits the wall clock can simply be resubmitted.
#SBATCH --job-name=rmsa_build
#SBATCH --account=wnk@v100
#SBATCH --partition=prepost
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
# 4 CPUs, and NO --mem: IDRIS rejects --mem, --mem-per-cpu and --mem-per-gpu
# outright ("should not be used on Jean Zay"), because memory here is allocated in
# proportion to the cores you ask for. On prepost that is 60 GB per core, so CPUs
# are the only memory dial: the first submission asked for 16 cores and therefore
# 16 x 60 = 960 GB, which is why it sat behind the whole partition for an afternoon.
# Every step here (fastaNA, catRNAcentral, makeblastdb, cmpress) is single-threaded,
# so the extra cores bought nothing anyway. 4 cores gives 240 GB; the run that built
# this database peaked at about 10 GB.
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --time=10:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.out
set -euo pipefail

cd "$SLURM_SUBMIT_DIR"

RMSA=${RMSA:-$WORK/rMSA_src}
DB=${DB:-$SCRATCH/rmsa_db}
BIN="$RMSA/bin"
SCRIPT="$RMSA/database/script"

[[ -x $RMSA/rMSA.pl ]] || { echo "no rMSA checkout at $RMSA" >&2; exit 1; }
for t in fastaNA catRNAcentral makeblastdb cmpress; do
  [[ -x $SCRIPT/$t ]] || { echo "missing rMSA tool: $SCRIPT/$t" >&2; exit 1; }
done
mkdir -p "$DB"
cd "$DB"

{
  echo "code=$(cat "$SLURM_SUBMIT_DIR/.pushed_rev")"
  echo "host=$(hostname) cpus=$SLURM_CPUS_PER_TASK"
  echo "rmsa=$RMSA ($(cd "$RMSA" && git rev-parse --short HEAD 2>/dev/null || echo unknown))"
  echo "databases=Rfam.cm + rfam_annotations + rnacentral  (nt: deliberately absent)"
  echo "started=$(date -Is)"
} | tee "$DB/job_${SLURM_JOB_ID}.meta"

# No downloading here: this node has no route out. Everything must already be on
# disk, intact, from rmsa_db_fetch.slurm.
for f in rnacentral_species_specific_ids.fasta.gz rfam_annotations.tsv.gz Rfam.cm.gz; do
  [[ -s $f ]] || { echo "missing $DB/$f: run rmsa_db_fetch.slurm first" >&2; exit 1; }
  gzip -t "$f" || { echo "corrupt or not gzip: $f" >&2; exit 1; }
done

# RNAcentral -> rnacentral.fasta, exactly as database/script/curate.sh does it:
# keep the accession only from each header, strip non-ACGTU, merge identical
# sequences across species into one record with catRNAcentral.
if [[ ! -s rnacentral.fasta ]]; then
  echo "curating rnacentral.fasta"
  rm -f rnacentral.fasta.tmp rnacentral.tsv.tmp
  # set -o pipefail is on: a kill or OOM anywhere in this pipe fails the job here,
  # and only the .tmp names are left behind.
  zcat rnacentral_species_specific_ids.fasta.gz | grep -ohP "^\S+" \
    | "$SCRIPT/fastaNA" - | "$SCRIPT/catRNAcentral" - rnacentral.fasta.tmp rnacentral.tsv.tmp
  [[ -s rnacentral.fasta.tmp ]] || { echo "curation produced nothing" >&2; exit 1; }
  mv rnacentral.fasta.tmp rnacentral.fasta
  mv rnacentral.tsv.tmp rnacentral.tsv
fi
[[ -s rnacentral.fasta ]] || { echo "rnacentral.fasta is empty" >&2; exit 1; }

# A record count is the only cheap check that the database is whole rather than
# merely non-empty, and it is recorded so a later run can be compared with it.
RECORDS=$(grep -c '^>' rnacentral.fasta)
echo "rnacentral records=$RECORDS" | tee -a "$DB/job_${SLURM_JOB_ID}.meta"
# RNAcentral has been well above 30 million distinct sequences since 2022; a curated
# file far below that means the input was truncated, not that the database shrank.
if [[ $RECORDS -lt 20000000 ]]; then
  echo "only $RECORDS records in rnacentral.fasta: the source was probably truncated." >&2
  echo "Delete rnacentral.fasta and the .gz, and refetch." >&2
  exit 1
fi

# Guarded on .nal/.ndb -- what rmsa_one.slurm and rMSA.pl require -- and NOT on
# .00.nin, which appears as soon as the first volume starts and would make an
# interrupted build look finished for ever.
if [[ ! -s rnacentral.fasta.nal && ! -s rnacentral.fasta.ndb ]]; then
  echo "makeblastdb"
  rm -f rnacentral.fasta.n* rnacentral.fasta.[0-9][0-9].n*
  "$SCRIPT/makeblastdb" -in rnacentral.fasta -parse_seqids -hash_index -dbtype nucl
  [[ -s rnacentral.fasta.nal || -s rnacentral.fasta.ndb ]] || {
    echo "makeblastdb finished without writing .nal or .ndb" >&2; exit 1; }
fi

if [[ ! -s Rfam.cm ]]; then
  echo "unzip Rfam.cm"
  gzip -dc Rfam.cm.gz > Rfam.cm.tmp
  mv Rfam.cm.tmp Rfam.cm
fi
# .i1m, the same file rmsa_one.slurm and rMSA.pl check for.
if [[ ! -s Rfam.cm.i1m ]]; then
  echo "cmpress"
  rm -f Rfam.cm.i1*
  "$SCRIPT/cmpress" Rfam.cm
  [[ -s Rfam.cm.i1m ]] || { echo "cmpress finished without writing Rfam.cm.i1m" >&2; exit 1; }
fi

# The db2 sentinel is created ONCE, here, rather than by twelve concurrent query
# jobs: a zero-content gzip is not byte-identical between runs (gzip stores an
# mtime), so creating it in parallel was never the idempotent operation it claimed
# to be. -n drops the timestamp and makes it genuinely reproducible.
[[ -s no_db2.tsv.gz ]] || { gzip -n -c < /dev/null > no_db2.tsv.gz.tmp && mv no_db2.tsv.gz.tmp no_db2.tsv.gz; }

echo "=== staged under $DB ==="
ls -la "$DB"
echo "finished=$(date -Is)"
