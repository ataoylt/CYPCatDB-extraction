#!/usr/bin/env bash
# 监控 PDF 抽取进度；全部完成后自动跑 post_pdf_extract_pipeline.sh
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO"
LOG="$REPO/output/logs/extract_watch_finalize.log"
PID="${P450_EXTRACT_PID:-}"

if [[ -z "$PID" ]]; then
  PID=$(pgrep -f "p450_data_crew.py --extract-pdf-new" | head -1 || true)
fi

echo "[$(date -Iseconds)] watch start pid=${PID:-none}" | tee -a "$LOG"

while [[ -n "$PID" ]] && kill -0 "$PID" 2>/dev/null; do
  if [[ -f output/logs/extract_pdf_LATEST.path ]]; then
    L=$(cat output/logs/extract_pdf_LATEST.path)
    tail -1 "$L" 2>/dev/null | tee -a "$LOG" || true
  fi
  sleep 300
done

echo "[$(date -Iseconds)] extract finished — running post_pdf_extract_pipeline" | tee -a "$LOG"
bash scripts/post_pdf_extract_pipeline.sh 2>&1 | tee -a "$LOG"
echo "[$(date -Iseconds)] all done" | tee -a "$LOG"
