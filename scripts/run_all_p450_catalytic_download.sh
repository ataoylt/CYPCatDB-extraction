#!/usr/bin/env bash
# Broad P450 catalytic literature download (OA wave + optional non-OA wave).
# Resume-safe: skips PMIDs that already have PDFs / are in the manifest.
set -euo pipefail
cd "$(dirname "$0")/.."
set -a
# shellcheck disable=SC1091
source .env
set +a
export UNPAYWALL_EMAIL="${UNPAYWALL_EMAIL:-${P450_ENTREZ_EMAIL:-}}"
export PYTHONUNBUFFERED=1
export P450_BULK_STRICT_FILTER=0
export P450_BULK_PAGE_SIZE="${P450_BULK_PAGE_SIZE:-500}"
export P450_BULK_DOWNLOAD_DELAY_SEC="${P450_BULK_DOWNLOAD_DELAY_SEC:-0.2}"
export P450_BULK_SEARCH_DELAY_SEC="${P450_BULK_SEARCH_DELAY_SEC:-0.4}"

WAVE="${1:-oa}"
mkdir -p output/logs

BASE_Q='("Cytochrome P450" OR CYP450 OR "P450") AND (cataly* OR hydroxylation OR epoxidation OR demethylation OR monooxygenase OR "enzyme activity" OR "in vitro" OR microsome OR "heterologous expression" OR substrate OR "reaction mechanism")'

if [[ "$WAVE" == "oa" ]]; then
  export P450_EPMC_QUERY="${BASE_Q} AND OPEN_ACCESS:Y"
  export P450_BULK_DOWNLOAD_TARGET="${P450_BULK_DOWNLOAD_TARGET:-5000}"
  export P450_BULK_FETCH_CAP="${P450_BULK_FETCH_CAP:-10000}"
  export P450_BULK_MANIFEST=output/literature_bulk_manifest_all_p450_catalytic_oa.csv
  LOG="output/logs/bulk_all_p450_catalytic_oa_$(date +%Y%m%d_%H%M%S).log"
elif [[ "$WAVE" == "all" ]]; then
  export P450_EPMC_QUERY="$BASE_Q"
  export P450_BULK_DOWNLOAD_TARGET="${P450_BULK_DOWNLOAD_TARGET:-8000}"
  export P450_BULK_FETCH_CAP="${P450_BULK_FETCH_CAP:-10000}"
  export P450_BULK_MANIFEST=output/literature_bulk_manifest_all_p450_catalytic.csv
  LOG="output/logs/bulk_all_p450_catalytic_all_$(date +%Y%m%d_%H%M%S).log"
elif [[ "$WAVE" == "retry" ]]; then
  export P450_BULK_MANIFEST="${P450_BULK_MANIFEST:-output/literature_bulk_manifest_all_p450_catalytic_oa.csv}"
  LOG="output/logs/bulk_all_p450_catalytic_retry_$(date +%Y%m%d_%H%M%S).log"
  echo "$LOG"
  exec ./venv/bin/python3 -u -c 'from pathlib import Path; from literature_bulk_download import run_bulk_retry; run_bulk_retry(Path(".").resolve())' 2>&1 | tee "$LOG"
else
  echo "Usage: $0 [oa|all|retry]" >&2
  exit 2
fi

echo "$LOG" > "output/logs/bulk_all_p450_catalytic_${WAVE}_LATEST.path"
echo "wave=$WAVE target=$P450_BULK_DOWNLOAD_TARGET manifest=$P450_BULK_MANIFEST"
echo "log=$LOG"
./venv/bin/python3 -u -c 'from pathlib import Path; from literature_bulk_download import run_bulk_download; run_bulk_download(Path(".").resolve())' 2>&1 | tee "$LOG"
