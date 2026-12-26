#!/usr/bin/env bash
# Deploy the manuscript-figure generation stack to the GPU server 156 and
# bring the results back to the local repository.
#
# NOTHING heavy runs on the Mac.  The local machine only:
#   1. rsyncs the scripts and the read-only database snapshot,
#   2. triggers the remote run over SSH,
#   3. rsyncs the finished figures back.
#
# Remote stages
#   01  RDKit chemistry panels       (Fig 2a, Fig 4a)   - CPU
#   02  resolve PDB / AlphaFold      (structure sources) - CPU + network
#   03  download coordinates          (PDB + AFDB)        - CPU + network
#   04  PyMOL rendering               (Fig 3 / structure) - CPU (ray tracing)
#   05  assemble PPTX                 (editable deck)    - CPU
#
# Usage
#   ./scripts/manuscript_figures_20261124/deploy_156.sh --check   # connectivity
#   ./scripts/manuscript_figures_20261124/deploy_156.sh           # full run
#
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
HOST="${PCYP_SSH_HOST:-192.168.18.156}"
USER="${PCYP_SSH_USER:-dldx}"
REMOTE="${USER}@${HOST}"
SSH_OPTS=(-o ConnectTimeout=25 -o StrictHostKeyChecking=accept-new
          -o ServerAliveInterval=30 -o ServerAliveCountMax=6)
RSYNC_SSH=(ssh "${SSH_OPTS[@]}")
STAMP="$(date +%Y%m%d_%H%M%S)"
REMOTE_ROOT="$HOME/pcyp_manuscript_figures_${STAMP}"
LOCAL_OUT="$REPO/outputs/manuscript_figures_20261124"

log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }

# ------------------------------------------------------------------ check
if [[ "${1:-}" == "--check" ]]; then
    log "checking $REMOTE ..."
    ssh "${SSH_OPTS[@]}" "$REMOTE" '
        echo "host: $(hostname)"
        echo "user: $(whoami)"
        echo "--- GPU ---"
        nvidia-smi --query-gpu=name,memory.total --format=csv,noheader 2>/dev/null || echo "no nvidia-smi"
        echo "--- conda envs ---"
        conda env list 2>/dev/null | sed -n "1,12p"
        echo "--- python ---"
        which python python3; python3 -V
        echo "--- modules ---"
        python3 -c "import rdkit; print(\"rdkit\", rdkit.__version__)" 2>&1 | tail -1
        python3 -c "import matplotlib; print(\"matplotlib\", matplotlib.__version__)" 2>&1 | tail -1
        echo "--- PyMOL (must be the OPEN-SOURCE build) ---"
        for c in "$HOME/miniconda3/envs/pymol-os/bin/python" \
                 "$HOME/anaconda3/envs/pymol-os/bin/python" \
                 "/opt/anaconda3/envs/pymol-os/bin/python" \
                 "$(command -v python3)"; do
            if [ -x "$c" ] && "$c" -c "import pymol" 2>/dev/null; then
                echo "candidate: $c -> $(conda list -p "$(dirname "$(dirname "$c")")" 2>/dev/null | grep -i pymol | head -1)"
            fi
        done
        echo "NOTE: the Schrödinger commercial PyMOL stamps an 'Evaluation Only'"
        echo "      watermark on rendered images — it must not be used here."
    '
    exit $?
fi

# --------------------------------------------------------------- prepare
log "staging payload"
DB_REL="data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
ssh "${SSH_OPTS[@]}" "$REMOTE" "mkdir -p '$REMOTE_ROOT/scripts' '$REMOTE_ROOT/data/curation/publication_v1'"

rsync -az "${RSYNC_SSH[@]}" \
    "$REPO/scripts/manuscript_figures_20261124/" \
    "$REMOTE:$REMOTE_ROOT/scripts/"

# the database is read-only on the server; never modified there
rsync -az "${RSYNC_SSH[@]}" \
    "$REPO/$DB_REL" \
    "$REMOTE:$REMOTE_ROOT/$DB_REL"

log "remote root: $REMOTE_ROOT"

# ----------------------------------------------------------------- run
cat > /tmp/pcyp_remote_run.sh <<'REMOTE_SCRIPT'
set -euo pipefail
ROOT="$1"
cd "$ROOT"

PY=$(command -v python3)
echo "[remote] python: $PY"

# --- dependencies -----------------------------------------------------
$PY - <<'EOF' || true
import importlib, subprocess, sys
need = []
for mod, pkg in [("rdkit", "rdkit"), ("matplotlib", "matplotlib"), ("pptx", "python-pptx")]:
    try:
        importlib.import_module(mod)
    except ImportError:
        need.append(pkg)
if need:
    print("installing:", need)
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", *need], check=False)
EOF

# PyMOL may live in a conda env; find it.
# IMPORTANT: only the OPEN-SOURCE PyMOL build may be used.  The
# Schrödinger commercial build stamps an "Evaluation Only" watermark on
# every rendered image, which must not appear in a manuscript figure.
# The renderer itself refuses to run unless the open-source build is
# confirmed, so we prefer an env that provides pymol-open-source.
PYMOL_PY=""
for cand in "$HOME/miniconda3/envs/pymol-os/bin/python" \
            "$HOME/anaconda3/envs/pymol-os/bin/python" \
            "/opt/anaconda3/envs/pymol-os/bin/python" \
            "/opt/conda/envs/pymol-os/bin/python"; do
    if [ -x "$cand" ] && "$cand" -c "import pymol" 2>/dev/null; then
        if "$cand" -c "import importlib.metadata as md,sys,os; \
            any((d.metadata.get('Name') or '').lower()=='pymol-open-source' \
                for d in md.distributions())" 2>/dev/null; then
            PYMOL_PY="$cand"; break
        fi
        # no metadata marker: check the conda env root
        root="$(dirname "$(dirname "$cand")")"
        if ls "$root/conda-meta/"pymol-open-source*.json >/dev/null 2>&1; then
            PYMOL_PY="$cand"; break
        fi
    fi
done
if [ -z "$PYMOL_PY" ]; then
    echo "[remote] WARNING: open-source PyMOL not found - stage 04 will be skipped."
    echo "[remote]          Install it with: conda create -n pymol-os -c conda-forge pymol-open-source"
fi
echo "[remote] pymol interpreter: ${PYMOL_PY:-<none>}"

mkdir -p outputs/manuscript_figures_20261124/{rdkit,pymol,panels}

echo "[remote] === stage 01: RDKit chemistry panels ==="
$PY scripts/manuscript_figures_20261124/m1_rdkit_panels.py || true

echo "[remote] === stage 02: resolve PDB / AlphaFold sources ==="
$PY scripts/manuscript_figures_20261124/m3_resolve_structures.py || true

echo "[remote] === stage 03: download coordinates ==="
$PY scripts/manuscript_figures_20261124/m3b_download_coordinates.py || true

echo "[remote] === stage 04: PyMOL rendering ==="
if [ -n "$PYMOL_PY" ]; then
    $PYMOL_PY scripts/manuscript_figures_20261124/m4_pymol_render.py || true
else
    echo "[remote] PyMOL not available - skipping stage 04"
fi

echo "[remote] === stage 05: assemble PPTX ==="
$PY scripts/manuscript_figures_20261124/m5_build_pptx.py || true

echo "[remote] === done ==="
find outputs/manuscript_figures_20261124 -name '*.png' | wc -l
REMOTE_SCRIPT

log "launching remote run"
ssh "${SSH_OPTS[@]}" "$REMOTE" "bash -s '$REMOTE_ROOT'" < /tmp/pcyp_remote_run.sh

# ------------------------------------------------------------- retrieve
log "pulling results back"
rsync -az "${RSYNC_SSH[@]}" \
    "$REMOTE:$REMOTE_ROOT/outputs/manuscript_figures_20261124/" \
    "$LOCAL_OUT/"

log "done -> $LOCAL_OUT"
find "$LOCAL_OUT" -name '*.png' | wc -l
