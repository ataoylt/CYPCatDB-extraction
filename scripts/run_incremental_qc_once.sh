#!/usr/bin/env bash
# 抽取进行中：每 N 分钟对新增 PDF 抽取结果做轻量 QC（不阻塞主抽取进程）
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO"
INTERVAL="${P450_INCREMENTAL_INTERVAL_SEC:-1800}"
LOG="$REPO/output/logs/post_extract_incremental.log"

echo "[$(date -Iseconds)] incremental QC start (interval=${INTERVAL}s)" >> "$LOG"
bash scripts/post_pdf_extract_pipeline.sh --incremental >> "$LOG" 2>&1 || true
echo "[$(date -Iseconds)] incremental QC done" >> "$LOG"
