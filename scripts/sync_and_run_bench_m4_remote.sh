#!/usr/bin/env bash
# Sync frozen M3 interpretation + M4 fusion to 192.168.18.156 and train on CUDA.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
HOST="${PCYP_SSH_HOST:-192.168.18.156}"
USER="${PCYP_SSH_USER:-dldx}"
REMOTE="${USER}@${HOST}"
SSH_OPTS=(-o ConnectTimeout=20 -o StrictHostKeyChecking=accept-new)
RSYNC_SSH=(ssh "${SSH_OPTS[@]}")

REMOTE_PCYP="$(ssh "${SSH_OPTS[@]}" "$REMOTE" 'DESKTOP="$HOME/Desktop"; [[ -d "$HOME/桌面" ]] && DESKTOP="$HOME/桌面"; echo "$DESKTOP/ylt/pcyp"')"
echo "remote root: ${REMOTE_PCYP}"

ssh "${SSH_OPTS[@]}" "$REMOTE" "mkdir -p '${REMOTE_PCYP}/scripts' '${REMOTE_PCYP}/output/pcypcat_bench_v1.0/cache' '${REMOTE_PCYP}/output/pcypcat_bench_v1.0/results'"

rsync -az -e "${RSYNC_SSH[*]}" \
  "${REPO}/scripts/pcypcat_bench_common.py" \
  "${REPO}/scripts/pcypcat_bench_m3_gin.py" \
  "${REPO}/scripts/pcypcat_bench_m4_fusion.py" \
  "${REMOTE}:${REMOTE_PCYP}/scripts/"

rsync -az -e "${RSYNC_SSH[*]}" \
  "${REPO}/output/pcypcat_bench_v1.0/PCYPCat-Bench_v1.0.csv" \
  "${REPO}/output/pcypcat_bench_v1.0/INTERPRETATION_M2.md" \
  "${REPO}/output/pcypcat_bench_v1.0/INTERPRETATION_M3.md" \
  "${REMOTE}:${REMOTE_PCYP}/output/pcypcat_bench_v1.0/"

rsync -az -e "${RSYNC_SSH[*]}" \
  "${REPO}/output/pcypcat_bench_v1.0/cache/esm2_t33_650M_mean.npz" \
  "${REMOTE}:${REMOTE_PCYP}/output/pcypcat_bench_v1.0/cache/"

PY="\$HOME/miniconda3/envs/pcyp-rxn/bin/python"
LOG="${REMOTE_PCYP}/output/pcypcat_bench_v1.0/results/m4_fusion.log"
OUT="${REMOTE_PCYP}/output/pcypcat_bench_v1.0/results/m4_fusion.tsv"

ssh "${SSH_OPTS[@]}" "$REMOTE" "nohup ${PY} '${REMOTE_PCYP}/scripts/pcypcat_bench_m4_fusion.py' \
  --bench '${REMOTE_PCYP}/output/pcypcat_bench_v1.0/PCYPCat-Bench_v1.0.csv' \
  --esm-cache '${REMOTE_PCYP}/output/pcypcat_bench_v1.0/cache/esm2_t33_650M_mean.npz' \
  --out '${OUT}' \
  > '${LOG}' 2>&1 & echo started_pid=\$! log=${LOG}"
