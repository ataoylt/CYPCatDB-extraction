#!/usr/bin/env bash
# Wait for chem dry-run (SMILES online) to finish, then enrich enzyme sequences.
# Does NOT promote to SSOT.
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO"
source venv/bin/activate

CHEM_PID="${1:-}"
LOG="$REPO/output/post_extract_dryrun/chem/watch_chem_then_seq.log"
mkdir -p "$(dirname "$LOG")"

log() { echo "[watch-chem-seq] $(date '+%F %T') $*" | tee -a "$LOG"; }

if [[ -z "$CHEM_PID" ]]; then
  # auto-detect running chem_dryrun_funnel
  CHEM_PID=$(pgrep -f "chem_dryrun_funnel.py" | head -1 || true)
fi

if [[ -n "${CHEM_PID}" ]] && kill -0 "$CHEM_PID" 2>/dev/null; then
  log "waiting for chem_dryrun_funnel PID=$CHEM_PID …"
  while kill -0 "$CHEM_PID" 2>/dev/null; do
    sleep 30
  done
  log "chem_dryrun finished (PID $CHEM_PID exited)"
else
  log "no running chem_dryrun found — proceeding to sequence enrichment"
fi

# Prefer latest chem funnel outputs
if [[ -f output/post_extract_dryrun/chem/online_run.log ]]; then
  log "online_run.log tail:"
  tail -n 15 output/post_extract_dryrun/chem/online_run.log | tee -a "$LOG" || true
fi

log "starting enzyme sequence enrichment (candidate layer only)"
./venv/bin/python3 -u scripts/enrich_candidate_sequences.py 2>&1 | tee -a "$LOG"
log "done — see output/post_extract_dryrun/chem/sequence_enrichment_report.json"
