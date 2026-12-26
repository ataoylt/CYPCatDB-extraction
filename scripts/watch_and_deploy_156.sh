#!/usr/bin/env bash
# Wait for the GPU host to become reachable, then deploy and run the whole
# modelling stack on it automatically.
#
# The GPU jobs must not run on the laptop, so this watcher polls the host and
# fires the deploy script the first time SSH succeeds.  It keeps a log so the
# run can be audited afterwards.
#
# Usage:
#   nohup ./scripts/watch_and_deploy_156.sh > work/watch_156.log 2>&1 &
#   ./scripts/watch_and_run_models_156.sh --once    # single check, no waiting
set -uo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
HOST="${PCYP_SSH_HOST:-192.168.18.156}"
USER="${PCYP_SSH_USER:-dldx}"
REMOTE="${USER}@${HOST}"
INTERVAL="${PCYP_WATCH_INTERVAL:-60}"
MAX_WAIT="${PCYP_WATCH_MAX_WAIT:-1440}"   # minutes
LOG="$REPO/work/watch_156.log"

mkdir -p "$REPO/work"
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

if [[ "${1:-}" == "--once" ]]; then
  if ssh -o ConnectTimeout=8 -o BatchMode=yes "$REMOTE" true 2>/dev/null; then
    log "reachable"
    exit 0
  fi
  log "not reachable"
  exit 1
fi

log "watching ${REMOTE} every ${INTERVAL}s (max ${MAX_WAIT} min)"
DEADLINE=$(( $(date +%s) + MAX_WAIT * 60 ))
ATTEMPT=0

while [[ $(date +%s) -lt $DEADLINE ]]; do
  ATTEMPT=$((ATTEMPT + 1))
  if ssh -o ConnectTimeout=8 -o BatchMode=yes "$REMOTE" true 2>/dev/null; then
    log "${REMOTE} is reachable on attempt ${ATTEMPT}; deploying now"
    bash "$REPO/scripts/deploy_and_run_models_156.sh"
    RC=$?
    log "deploy finished with rc=${RC}"
    exit $RC
  fi
  log "attempt ${ATTEMPT}: ${REMOTE} not reachable yet"
  sleep "$INTERVAL"
done

log "gave up after ${MAX_WAIT} minutes"
exit 1
