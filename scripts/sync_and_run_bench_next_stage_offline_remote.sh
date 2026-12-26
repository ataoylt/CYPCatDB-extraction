#!/usr/bin/env bash
# Offline B3/B4/Proposed on 192.168.18.156. Does not retrain B1.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
HOST="${PCYP_SSH_HOST:-192.168.18.156}"
USER="${PCYP_SSH_USER:-dldx}"
REMOTE="${USER}@${HOST}"
SSH_OPTS=(-o ConnectTimeout=20 -o StrictHostKeyChecking=accept-new)
RSYNC_SSH=(ssh "${SSH_OPTS[@]}")

REMOTE_PCYP="$(ssh "${SSH_OPTS[@]}" "$REMOTE" 'DESKTOP="$HOME/Desktop"; [[ -d "$HOME/桌面" ]] && DESKTOP="$HOME/桌面"; echo "$DESKTOP/ylt/pcyp"')"
echo "remote root: ${REMOTE_PCYP}"

CHEMBERTA_LOCAL="${REPO}/output/pcypcat_bench_v1.0/models/ChemBERTa-zinc-base-v1"
ESM_LOCAL="${REPO}/output/pcypcat_bench_v1.0/models/esm2_t33_650M_UR50D"
REV_LOCAL="${REPO}/output/pcypcat_bench_v1.0/models/ChemBERTa-zinc-base-v1.revision.json"
B1_TSV="${REPO}/output/pcypcat_bench_v1.0/results/b1_morgan_xgboost_w1.tsv"
B1_PRED="${REPO}/output/pcypcat_bench_v1.0/results/b1_morgan_xgboost_w1_predictions.tsv"

test -f "${CHEMBERTA_LOCAL}/config.json"
test -f "${CHEMBERTA_LOCAL}/pytorch_model.bin"
test -f "${CHEMBERTA_LOCAL}/vocab.json"
test -f "${CHEMBERTA_LOCAL}/merges.txt"
test -f "${CHEMBERTA_LOCAL}/tokenizer_config.json"
test -d "${ESM_LOCAL}"
test -f "${B1_TSV}"
test -f "${B1_PRED}"

ssh "${SSH_OPTS[@]}" "$REMOTE" "mkdir -p \
  '${REMOTE_PCYP}/scripts' \
  '${REMOTE_PCYP}/output/pcypcat_bench_v1.0/models/ChemBERTa-zinc-base-v1' \
  '${REMOTE_PCYP}/output/pcypcat_bench_v1.0/models/esm2_t33_650M_UR50D' \
  '${REMOTE_PCYP}/output/pcypcat_bench_v1.0/cache' \
  '${REMOTE_PCYP}/output/pcypcat_bench_v1.0/results'"

rsync -az -e "${RSYNC_SSH[*]}" \
  "${REPO}/scripts/pcypcat_bench_common.py" \
  "${REPO}/scripts/pcypcat_bench_next_stage.py" \
  "${REMOTE}:${REMOTE_PCYP}/scripts/"

rsync -az -e "${RSYNC_SSH[*]}" \
  "${REPO}/output/pcypcat_bench_v1.0/PCYPCat-Bench_v1.0.csv" \
  "${REMOTE}:${REMOTE_PCYP}/output/pcypcat_bench_v1.0/"

rsync -az -e "${RSYNC_SSH[*]}" \
  "${CHEMBERTA_LOCAL}/" \
  "${REMOTE}:${REMOTE_PCYP}/output/pcypcat_bench_v1.0/models/ChemBERTa-zinc-base-v1/"

rsync -az -e "${RSYNC_SSH[*]}" \
  "${REV_LOCAL}" \
  "${REPO}/output/pcypcat_bench_v1.0/models/esm2_t33_650M_UR50D.revision.json" \
  "${REMOTE}:${REMOTE_PCYP}/output/pcypcat_bench_v1.0/models/"

rsync -az -e "${RSYNC_SSH[*]}" \
  "${ESM_LOCAL}/" \
  "${REMOTE}:${REMOTE_PCYP}/output/pcypcat_bench_v1.0/models/esm2_t33_650M_UR50D/"

rsync -az -e "${RSYNC_SSH[*]}" \
  "${B1_TSV}" "${B1_PRED}" \
  "${REMOTE}:${REMOTE_PCYP}/output/pcypcat_bench_v1.0/results/"

rsync -az -e "${RSYNC_SSH[*]}" \
  "${REPO}/output/pcypcat_bench_v1.0/cache/esm2_t33_650M_mean.npz" \
  "${REMOTE}:${REMOTE_PCYP}/output/pcypcat_bench_v1.0/cache/"

PY="\$HOME/miniconda3/envs/pcyp-rxn/bin/python"
LOG="${REMOTE_PCYP}/output/pcypcat_bench_v1.0/results/next_stage_b3b4_proposed.log"
OUTDIR="${REMOTE_PCYP}/output/pcypcat_bench_v1.0/results"
CHEM="${REMOTE_PCYP}/output/pcypcat_bench_v1.0/models/ChemBERTa-zinc-base-v1"
ESM="${REMOTE_PCYP}/output/pcypcat_bench_v1.0/models/esm2_t33_650M_UR50D"

ssh "${SSH_OPTS[@]}" "$REMOTE" "export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 HF_HUB_DISABLE_TELEMETRY=1; \
nohup ${PY} '${REMOTE_PCYP}/scripts/pcypcat_bench_next_stage.py' \
  --bench '${REMOTE_PCYP}/output/pcypcat_bench_v1.0/PCYPCat-Bench_v1.0.csv' \
  --esm-mean '${REMOTE_PCYP}/output/pcypcat_bench_v1.0/cache/esm2_t33_650M_mean.npz' \
  --outdir '${OUTDIR}' \
  --chemberta-dir '${CHEM}' \
  --esm-dir '${ESM}' \
  --models B3,B4,Proposed \
  --merge-b1 '${OUTDIR}/b1_morgan_xgboost_w1.tsv' \
  > '${LOG}' 2>&1 & echo started_pid=\$! log=${LOG}"
