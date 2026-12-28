#!/bin/bash
# rMSA for ONE RNA query of the modified-nucleotide study, on Jean Zay.
#
#   sbatch experiments/modified_nt/scripts/rmsa_one.slurm <name>
#   # <name> is a fasta stem under experiments/modified_nt/inputs/rna/, e.g. r00_2010026559
#
# Output: $SCRATCH/nucleo_runs/modnt_rna_msa/<name>.afa (plus rMSA's own by-products).
# scripts/msa/stage_msa.py turns that .afa into the a3m the model reads.
#
# This is the Slurm translation of scripts/msa/rmsa_one.sh, which is LSF (bsub) and
# must not be run here (AGENTS.md). The query fastas are built by build_rna_queries.py
# and are already upper case, T -> U, non-ACGU -> N, as that script writes them.
#
# Databases: Rfam.cm (db0) + RNAcentral (db1), staged by rmsa_db.slurm. NO nt.
#
#   -db2=:   a colon is how db2 is switched off without patching rMSA: rMSA.pl builds
#            its database list with split(/:/,$db2), and in Perl split(/:/,":") yields
#            zero fields, so no second database is searched and none is checked for.
#            An empty -db2= cannot be used: the option regex is (\S+), so an empty
#            value would not match and the argument would be taken as the query fasta.
#
#   -db0to2  maps Rfam families onto db2 and so has nothing to do here, but rMSA
#            refuses to start if the file named is missing, and the name cannot be
#            emptied for the reason above. It is therefore pointed at a zero-content
#            gzip sentinel. The real Rfam.full_region.gz must NOT be used instead:
#            with it, a family whose hit count exceeds max_aln_seqs makes rMSA pop
#            that family off @family_list and redo the pass, which would change the
#            db1 (RNAcentral) alignment -- the nt mapping would quietly alter the
#            result of the search that does run. With the sentinel the db2 pass finds
#            nothing, pops nothing, and retrieves nothing, which is what is wanted.
#
# Partition: gpu_p13. This is CPU-only work, but there is no @cpu allocation on this
# project (only @v100, @a100 and @h100), so it has to be charged to a GPU account
# either way. prepost is the natural home and has four nodes, one drained, quoting a
# three-hour wait; gpu_p13 had 151 idle. The GPU this requests goes unused -- that is
# the cost of not queueing, and twelve queries would otherwise serialise over three
# usable prepost nodes.
#SBATCH --job-name=rmsa
#SBATCH --account=wnk@v100
#SBATCH --partition=gpu_p13
#SBATCH --gres=gpu:1
#SBATCH --qos=qos_gpu-t3
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=20
#SBATCH --hint=nomultithread
#SBATCH --time=20:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.out
set -euo pipefail

[[ $# -eq 1 ]] || { echo "usage: sbatch $0 <query name>" >&2; exit 2; }
NAME=$1
[[ "$NAME" =~ ^[A-Za-z0-9_-]+$ ]] || { echo "name must match [A-Za-z0-9_-]+: $NAME" >&2; exit 2; }

cd "$SLURM_SUBMIT_DIR"

RMSA=${RMSA:-$WORK/rMSA_src}
DB=${DB:-$SCRATCH/rmsa_db}
OUT=${OUT:-$SCRATCH/nucleo_runs/modnt_rna_msa}
SRC="experiments/modified_nt/inputs/rna/${NAME}.fasta"

# rMSA itself is self-contained binaries and perl, but scripts/msa/stage_msa.py at
# the end runs from the repo, so the env is loaded here as the predict job loads it.
# No arch/h100 module: this is a prepost node and there is no GPU to match.
module purge
module load miniforge/26.9.4-2
CONDA_ENV=${NUCLEO_CONDA_ENV:-/lustre/fswork/projects/rech/wnk/$USER/conda/envs/nucleo}
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$CONDA_ENV"
[[ $(command -v python) == "$CONDA_ENV"/* ]] || { echo "env not active: python is $(command -v python)" >&2; exit 1; }
export PYTHONPATH=$PWD

[[ -s $SRC ]] || { echo "no query fasta: $SRC" >&2; exit 1; }
[[ -x $RMSA/rMSA.pl ]] || { echo "no rMSA at $RMSA" >&2; exit 1; }
for f in "$DB/Rfam.cm" "$DB/Rfam.cm.i1m" "$DB/rnacentral.fasta" "$DB/rfam_annotations.tsv.gz"; do
  [[ -s $f ]] || { echo "database not staged: $f (run rmsa_db.slurm first)" >&2; exit 1; }
done
[[ -s $DB/rnacentral.fasta.nal || -s $DB/rnacentral.fasta.ndb ]] || {
  echo "rnacentral.fasta is not in blastn format (makeblastdb did not finish)" >&2; exit 1; }

# The db2 sentinel is built once by rmsa_db_build.slurm and only checked here;
# twelve concurrent jobs creating it was a race for no reason.
SENTINEL="$DB/no_db2.tsv.gz"
[[ -s $SENTINEL ]] || { echo "missing $SENTINEL: run rmsa_db_build.slurm first" >&2; exit 1; }

mkdir -p "$OUT"
cp "$SRC" "$OUT/${NAME}.fasta"

# The product of this job is the a3m, not the .afa. Gating the early exit on the
# .afa would report success on every resubmission after a staging failure, with
# nothing staged.
if [[ -s $OUT/a3m/${NAME}.a3m ]]; then
  echo "already have $OUT/a3m/${NAME}.a3m; nothing to do"; exit 0
fi
SKIP_SEARCH=0
if [[ -s $OUT/${NAME}.afa ]]; then
  echo "$OUT/${NAME}.afa exists but its a3m does not; re-staging without re-searching"
  SKIP_SEARCH=1
fi

TMP=${JOBSCRATCH:-/tmp/$USER}/rMSA_${NAME}_${SLURM_JOB_ID}
mkdir -p "$TMP"

# rMSA's -tmpdir only tells rMSA where to put ITS files. The tools it shells out to
# do not read it: GNU sort, split and join spill to $TMPDIR, which defaults to the
# compute node's small local /tmp. Sorting the 451 MB rfam_annotations needs several
# GB there, and the first attempt died with
#     sort: write failed: /tmp/sortXXXXXX: No space left on device
# while building the Rfam-to-RNAcentral mapping. rMSA's own &System ignores exit
# codes, so the run CONTINUED with a truncated mapping and would have produced a
# quietly shallower alignment that looked like a successful search. Pointing TMPDIR
# at the same Lustre job scratch is what stops that.
export TMPDIR="$TMP"
export TMP="$TMP" TEMP="$TMP"

# A result whose code revision is unknown is not a result: check, do not let a
# missing .pushed_rev degrade to "code=" inside an echo, which set -e cannot catch.
[[ -s .pushed_rev ]] || { echo "no .pushed_rev in $PWD: push before submitting" >&2; exit 1; }

{
  echo "name=$NAME length=$(sed -n 2p "$SRC" | tr -d '\n' | wc -c)"
  echo "code=$(cat .pushed_rev)"
  echo "host=$(hostname) cpus=$SLURM_CPUS_PER_TASK"
  echo "rmsa=$RMSA ($(cd "$RMSA" && git rev-parse --short HEAD 2>/dev/null || echo unknown))"
  echo "db0=$DB/Rfam.cm db1=$DB/rnacentral.fasta db2=none(nt not staged)"
  echo "query_sha256=$(sha256sum "$SRC" | cut -d' ' -f1)"
  echo "started=$(date -Is)"
} | tee "$OUT/${NAME}.meta"

# A query below the search tools' own minimum is not searched at all. Easel cannot
# even classify an 8 nt string as nucleotide -- the first attempt on the 8 nt chain
# of 21HP/21KM died with "Unable to guess alphabet for query file" -- and blastn
# word sizes are larger than the query. Such a chain gets a query-only a3m, which is
# the honest result: depth 1, no homologues, recorded as a SKIPPED search rather
# than a failed one.
#
# The gate is on length alone and deliberately narrow. A broader "if the search
# produced nothing, fall back to query-only" rule would have swallowed today's
# real bug -- the truncated Rfam mapping above -- and reported an infrastructure
# failure as a biological finding. Above this threshold a missing .afa stays a hard
# error.
QLEN=$(sed -n 2p "$SRC" | tr -d '\n' | wc -c)
MIN_SEARCHABLE=${MIN_SEARCHABLE:-12}
if (( QLEN < MIN_SEARCHABLE )); then
  echo "query is $QLEN nt, below the $MIN_SEARCHABLE nt the search tools accept: staging query-only"
  mkdir -p "$OUT/a3m"
  { echo ">$NAME"; sed -n 2p "$SRC" | tr -d '\n'; echo; } > "$OUT/a3m/${NAME}.a3m"
  { echo "search_skipped=below_tool_minimum (${QLEN}nt < ${MIN_SEARCHABLE}nt)"
    echo "rows_afa=0"; echo "rows_a3m=1"; echo "finished=$(date -Is)"
  } | tee -a "$OUT/${NAME}.meta"
  echo "ok: $OUT/a3m/${NAME}.a3m (query only, 1 row)"
  exit 0
fi

# cd into the output directory, as scripts/msa/rmsa_one.sh does, so anything rMSA
# writes relative to the working directory lands beside the run and not in the
# pushed checkout, which the next push.sh --delete would remove.
if [[ $SKIP_SEARCH -eq 0 ]]; then
( cd "$OUT" && "$RMSA/rMSA.pl" "$OUT/${NAME}.fasta" \
  -db0="$DB/Rfam.cm" \
  -db1="$DB/rnacentral.fasta" \
  -db0to1="$DB/rfam_annotations.tsv.gz" \
  -db2=: \
  -db0to2="$SENTINEL" \
  -cpu="$SLURM_CPUS_PER_TASK" \
  -timeout=15h \
  -tmpdir="$TMP" )
# -timeout bounds EACH cmsearch step. rMSA's default is 0, no limit, which means a
# slow search is stopped by the 20 h wall clock instead -- killed mid-step, with no
# .afa written. rMSA's own &System ignores exit codes, so a timeout merely ends that
# search and the pipeline carries on with the hits it already has: a shallower
# alignment, recorded as such by rows_afa below, rather than no alignment at all.
# 15 h leaves room for the remaining steps inside the 20 h allocation.
fi

[[ -s $OUT/${NAME}.afa ]] || { echo "rMSA ended without $OUT/${NAME}.afa" >&2; exit 1; }

# Stage the alignment as the a3m the model reads, with Nucleo's own converter rather
# than a reimplementation: it maps T -> U, strips insertions, drops the columns where
# the query has a gap, and REFUSES to write anything if the first row does not come
# back as the chain's sequence. The sequence it is checked against is the one from
# the input JSON (via index.json), not the N-masked query rMSA was given.
SEQ=$(python - "$NAME" <<'PYEOF'
import json, sys, pathlib
idx = json.loads(pathlib.Path("experiments/modified_nt/inputs/rna/index.json").read_text())
for rec in idx:
    if rec["name"] == sys.argv[1]:
        print(rec["sequence"]); break
else:
    sys.exit(f"{sys.argv[1]} is not in index.json")
PYEOF
)
[[ -n $SEQ ]] || { echo "no sequence for $NAME in index.json" >&2; exit 1; }

mkdir -p "$OUT/a3m"
python scripts/msa/stage_msa.py --afa "$OUT/${NAME}.afa" --seq "$SEQ" --out "$OUT/a3m/${NAME}.a3m"

# Depth is the point of recording here: for the short chains of this study the
# alignment may be the query alone, and that has to be a recorded number rather
# than something inferred later from a model's behaviour.
# grep -c exits 1 when it counts zero, which under set -e would kill the job after
# a successful search and before the depth was ever recorded. || true keeps the
# number, which for the short chains of this study may legitimately be small.
DEPTH=$(grep -c '^>' "$OUT/${NAME}.afa" || true)
STAGED=$(grep -c '^>' "$OUT/a3m/${NAME}.a3m" || true)
{ echo "rows_afa=$DEPTH"; echo "rows_a3m=$STAGED"; echo "finished=$(date -Is)"; } \
  | tee -a "$OUT/${NAME}.meta"
echo "ok: $OUT/a3m/${NAME}.a3m  ($STAGED rows, from $DEPTH in the rMSA output)"
