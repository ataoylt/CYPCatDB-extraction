#!/usr/bin/env bash
# Deploy and run the DeepMetab original-model reproduction on GPU server 156.
#
# Nothing heavy runs on the Mac.  The local machine only:
#   1. rsyncs the DeepMetab repo + reproduction script to the server,
#   2. triggers the remote run over SSH,
#   3. rsyncs the results back.
#
# The remote run has three stages:
#   1  substrate module  — 254 molecules, 5-model ensemble
#   2  SOM module        — 67 molecules, 5 atom + 5 bond models
#   3  rules module      — 67 molecules, product generation vs ground truth
#
# Usage
#   ./scripts/p2_deploy_repro_156.sh --check
#   ./scripts/p2_deploy_repro_156.sh --stage all
#
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
HOST="${PCYP_SSH_HOST:-192.168.18.156}"
USER="${PCYP_SSH_USER:-dldx}"
REMOTE="${USER}@${HOST}"
SSH_OPTS=(-o ConnectTimeout=25 -o StrictHostKeyChecking=accept-new
          -o ServerAliveInterval=30 -o ServerAliveCountMax=6)
RSYNC_SSH=(-e "ssh ${SSH_OPTS[*]}")
STAMP="$(date +%Y%m%d_%H%M%S)"
# the REMOTE home, not the local one — $HOME here is the Mac home
REMOTE_HOME="${PCYP_SSH_HOME:-/home/dldx}"
REMOTE_ROOT="$REMOTE_HOME/pcyp_deepmetab_repro_${STAMP}"
LOCAL_OUT="$REPO/outputs/p2_deepmetab_reproduction_20261124"

log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
STAGE="all"

if [[ "${1:-}" == "--check" ]]; then
    log "checking $REMOTE ..."
    ssh "${SSH_OPTS[@]}" "$REMOTE" '
        echo "host: $(hostname)  user: $(whoami)"
        echo "--- GPU ---"
        nvidia-smi --query-gpu=name,memory.total,memory.used --format=csv,noheader 2>/dev/null || echo "no nvidia-smi"
        echo "--- conda ---"
        conda env list 2>/dev/null | sed -n "1,12p"
        echo "--- disk ---"
        df -h ~ | tail -1
    '
    exit $?
fi
if [[ "${1:-}" == "--stage" ]]; then STAGE="$2"; fi

# ------------------------------------------------------------------ stage
log "staging DeepMetab repo to $REMOTE_ROOT"
ssh "${SSH_OPTS[@]}" "$REMOTE" "mkdir -p '$REMOTE_ROOT/work' '$REMOTE_ROOT/scripts'"

# the repo incl. the 224 MB of weights
rsync -az "${RSYNC_SSH[@]}" --exclude '__pycache__' \
    "$REPO/work/model4_sequence_ranker/DeepMetab" \
    "$REMOTE:$REMOTE_ROOT/work/"

rsync -az "${RSYNC_SSH[@]}" \
    "$REPO/scripts/p2_deepmetab_reproduction.py" \
    "$REMOTE:$REMOTE_ROOT/scripts/"

# ------------------------------------------------------------------ run
cat > /tmp/pcyp_repro_run.sh <<'REMOTE_SCRIPT'
set -euo pipefail
ROOT="$1"
STAGE="$2"
cd "$ROOT"

echo "[remote] host: $(hostname)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || true

# --- locate a python with chemprop -------------------------------------
PY=""
# DeepMetab targets the chemprop 1.x API (chemprop.utils.load_checkpoint,
# chemprop.train.predict).  The 2.x line removed it, so the environment MUST
# be chemprop 1.7.1 on python 3.8 — the combination the upstream README
# specifies.
for cand in "$HOME/miniconda3/envs/deepmetab/bin/python" \
            "$HOME/anaconda3/envs/deepmetab/bin/python" \
            "/opt/conda/envs/deepmetab/bin/python" \
            "$HOME/miniconda3/envs/DeepMetab/bin/python" \
            "$HOME/anaconda3/envs/DeepMetab/bin/python"; do
    if [ -x "$cand" ] && "$cand" -c "from chemprop.utils import load_checkpoint" 2>/dev/null; then
        PY="$cand"; break
    fi
done
if [ -z "$PY" ]; then
    echo "[remote] creating the deepmetab env (python 3.8 + chemprop 1.7.1)"
    "$HOME/miniconda3/bin/conda" create -y -n deepmetab python=3.8 >/dev/null 2>&1 || true
    "$HOME/miniconda3/envs/deepmetab/bin/python" -m pip install -q \
        "chemprop==1.7.1" 2>&1 | tail -3 || true
    PY="$HOME/miniconda3/envs/deepmetab/bin/python"
fi
echo "[remote] python: $PY"
"$PY" -c "import chemprop,rdkit,torch,sys;print(' chemprop',chemprop.__version__,'rdkit',rdkit.__version__,'torch',torch.__version__,'cuda',torch.cuda.is_available())"

cd "$ROOT/work/DeepMetab"
mkdir -p "$ROOT/outputs/p2_deepmetab_reproduction_20261124"

echo "[remote] === running reproduction (stage=$STAGE) ==="
export PCYP_ROOT="$ROOT"
export PCYP_DEEPMETAB_DIR="$ROOT/work/DeepMetab"
export PCYP_OUT_DIR="$ROOT/outputs/p2_deepmetab_reproduction_20261124"
"$PY" "$ROOT/scripts/p2_deepmetab_reproduction.py" --stage "$STAGE" 2>&1

echo "[remote] === done ==="
ls -la "$ROOT/outputs/p2_deepmetab_reproduction_20261124/"
REMOTE_SCRIPT

log "launching remote reproduction"
# The run is detached on the remote side (setsid + nohup) so that it survives
# the local SSH session ending.  A foreground SSH call would be killed
# whenever the local shell is terminated, which silently loses the run.
# the runner script is uploaded rather than piped: a `<` redirect on the
# remote side refers to a path on the REMOTE filesystem, and /tmp/... would
# not exist there
rsync -az "${RSYNC_SSH[@]}" /tmp/pcyp_repro_run.sh "$REMOTE:$REMOTE_ROOT/run.sh"
ssh "${SSH_OPTS[@]}" "$REMOTE" "setsid nohup bash '$REMOTE_ROOT/run.sh' '$REMOTE_ROOT' '$STAGE' > '$REMOTE_ROOT/run.log' 2>&1 < /dev/null & echo started"
log "waiting for the remote run to finish"
for i in $(seq 1 120); do
    if ssh "${SSH_OPTS[@]}" "$REMOTE" \
        "test -f '$REMOTE_ROOT/outputs/p2_deepmetab_reproduction_20261124/P2_DEEPMETAB_REPRODUCTION.json'" 2>/dev/null; then
        log "remote run finished"
        break
    fi
    sleep 15
done
log "fetching the remote log tail"
ssh "${SSH_OPTS[@]}" "$REMOTE" "tr '\r' '\n' < '$REMOTE_ROOT/run.log' | grep -v 'it/s]' | tail -40" || true

# -------------------------------------------------------------- retrieve
log "pulling results back"
mkdir -p "$LOCAL_OUT"
rsync -az "${RSYNC_SSH[@]}" \
    "$REMOTE:$REMOTE_ROOT/outputs/p2_deepmetab_reproduction_20261124/" \
    "$LOCAL_OUT/"

log "done -> $LOCAL_OUT"
ls -la "$LOCAL_OUT"
