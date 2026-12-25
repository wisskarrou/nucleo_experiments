#!/usr/bin/env bash
# Copy run outputs back from Jean Zay for analysis on this machine.
#
#   bash scripts/jz/pull.sh <run_name> [rsync options, e.g. --exclude='*.cif']
#
# Source: $JZ_RUNS/<run_name>, default $SCRATCH/nucleo_runs/<run_name> on Jean Zay. Destination: runs/<run_name>
# here (git-ignored). Never deletes anything on either side.
set -euo pipefail

[[ $# -ge 1 ]] || { echo "usage: $0 <run_name> [rsync options]" >&2; exit 2; }
HOST=${JZ_HOST:-jz2}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
RUN=$1; shift
# $SCRATCH comes from the login profile, which a plain `ssh host cmd` does not read: ask a login shell.
RUNS=${JZ_RUNS:-$(ssh "$HOST" 'bash -lc "printf %s \"\$SCRATCH\""')/nucleo_runs}
[[ $RUNS == /* && $RUNS != /nucleo_runs ]] || { echo "could not resolve \$SCRATCH on $HOST (got '$RUNS')" >&2; exit 1; }
SRC=$RUNS/$RUN

mkdir -p "$REPO/runs/$RUN"
rsync -az "$@" "$HOST:$SRC/" "$REPO/runs/$RUN/"
echo "pulled $HOST:$SRC -> runs/$RUN"
