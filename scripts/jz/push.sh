#!/usr/bin/env bash
# Mirror this checkout's code to Jean Zay (ssh host jz2) before a GPU job.
#
#   bash scripts/jz/push.sh [--dry-run]
#
# Remote copy: $JZ_REPO, default $WORK/nucleo_experiments on Jean Zay. --delete keeps it an exact mirror, so a file
# removed here is removed there. Excluded paths are never sent and never deleted on Jean Zay: weights, the CCD, the
# compiled layer-norm kernel, .env (Jean Zay has its own) and run outputs, which live there only.
set -euo pipefail

HOST=${JZ_HOST:-jz2}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
DEST=${JZ_REPO:-$(ssh "$HOST" 'printf %s "$WORK"')/nucleo_experiments}

ssh "$HOST" "mkdir -p '$DEST'"
rsync -az --delete "$@" \
  --exclude='.git/' --exclude='.env' --exclude='.DS_Store' \
  --exclude='__pycache__/' --exclude='*.pyc' --exclude='.pytest_cache/' --exclude='*.egg-info/' \
  --exclude='*.so' --exclude='/nucleo/model/layer_norm/build_torch_*/' \
  --exclude='/release_data/ccd_cache/' --exclude='/release_data/checkpoints/**.pt' \
  --exclude='/release_data/checkpoints/.download/' \
  --exclude='output/' --exclude='wandb/' --exclude='logs/' --exclude='**/predictions/' --exclude='/runs/' --exclude='/.pushed_rev' \
  "$REPO/" "$HOST:$DEST/"
# The commit the mirror was pushed from, '+dirty' when it had uncommitted changes; jobs record it with their outputs.
rev=$(git -C "$REPO" rev-parse --short HEAD)
[[ -z $(git -C "$REPO" status --porcelain) ]] || rev="$rev+dirty"
ssh "$HOST" "printf '%s\\n' '$rev' > '$DEST/.pushed_rev'"
echo "pushed $REPO -> $HOST:$DEST ($rev)"
