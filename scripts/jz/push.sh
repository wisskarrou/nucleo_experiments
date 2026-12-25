#!/usr/bin/env bash
# Mirror this checkout's code to Jean Zay (ssh host jz2) before a GPU job.
#
#   bash scripts/jz/push.sh [--dry-run]
#
# Remote copy: $JZ_REPO, default $SCRATCH/nucleo_experiments on Jean Zay. --delete keeps it an exact mirror, so a file
# removed here is removed there. Excluded paths are never sent and never deleted on Jean Zay: weights, the CCD, the
# compiled layer-norm kernel, .env (Jean Zay has its own) and run outputs, which live there only.
set -euo pipefail

HOST=${JZ_HOST:-jz2}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
# $SCRATCH is set by Jean Zay's login profile, which a plain `ssh host cmd` does not read: ask a login shell.
DEST=${JZ_REPO:-$(ssh "$HOST" 'bash -lc "printf %s \"\$SCRATCH\""')/nucleo_experiments}
[[ $DEST == /* && $DEST != /nucleo_experiments ]] || { echo "could not resolve \$SCRATCH on $HOST (got '$DEST')" >&2; exit 1; }

# A dry run must not touch Jean Zay: no remote mkdir, no revision stamp.
dry=0
for a in "$@"; do [[ $a == --dry-run || $a == -n ]] && dry=1; done

[[ $dry == 1 ]] || ssh "$HOST" "mkdir -p '$DEST'"
rsync -az --delete "$@" \
  --exclude='.git/' --exclude='.env' --exclude='.DS_Store' \
  --exclude='__pycache__/' --exclude='*.pyc' --exclude='.pytest_cache/' --exclude='*.egg-info/' \
  --exclude='*.so' --exclude='/nucleo/model/layer_norm/build_torch_*/' \
  --exclude='/release_data/ccd_cache/' --exclude='/release_data/checkpoints/**.pt' \
  --exclude='/release_data/checkpoints/.download/' \
  --exclude='output/' --exclude='wandb/' --exclude='logs/' --exclude='**/predictions/' --exclude='/runs/' --exclude='/.pushed_rev' \
  `# Slurm writes %x_%j.out into the SUBMIT directory, which is this mirror. Without` \
  `# this exclude, --delete destroys the logs of jobs that are still running: it` \
  `# already silently removed the protein-MSA job's log (379676) mid-experiment,` \
  `# leaving a COMPLETED job with no record of what it did.` \
  --exclude='*.out' --exclude='*.err' \
  `# Likewise any results a job writes INTO the mirror. This already destroyed a` \
  `# finished scoring table once (experiments/modified_nt/results/scores.tsv, 38` \
  `# min of CPU). Jobs should write to $SCRATCH/nucleo_runs/ instead; this is the` \
  `# belt to that braces.` \
  --exclude='/experiments/*/results/' \
  "$REPO/" "$HOST:$DEST/"
# The commit the mirror was pushed from, '+dirty' when it had uncommitted changes; jobs record it with their outputs.
rev=$(git -C "$REPO" rev-parse --short HEAD)
[[ -z $(git -C "$REPO" status --porcelain) ]] || rev="$rev+dirty"
if [[ $dry == 1 ]]; then
  echo "dry run: $REPO -> $HOST:$DEST ($rev), nothing written"
else
  ssh "$HOST" "printf '%s\\n' '$rev' > '$DEST/.pushed_rev'"
  echo "pushed $REPO -> $HOST:$DEST ($rev)"
fi
