#!/usr/bin/env bash
# Deploy the CYPCatDB modelling stack to the GPU host and run it there.
#
# The GPU jobs (DeepMetab ensemble inference, ESM-2 embedding, sequence
# ranker, CYP-substrate model) MUST run on 192.168.18.156 (or .157) and never
# on the laptop.  This script:
#   1. packs the code + data + pretrained checkpoints into one tarball,
#   2. rsyncs it to the remote host,
#   3. creates the remote conda environment if needed,
#   4. runs each stage remotely, sequentially, and pulls the results back.
#
# Usage:
#   ./scripts/deploy_and_run_models_156.sh            # full run
#   ./scripts/deploy_and_run_models_156.sh --check    # connectivity + GPU check only
#   PCYP_SSH_HOST=192.168.18.157 ./scripts/deploy_and_run_models_156.sh
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
HOST="${PCYP_SSH_HOST:-192.168.18.156}"
USER="${PCYP_SSH_USER:-dldx}"
REMOTE="${USER}@${HOST}"
SSH_OPTS=(-o ConnectTimeout=20 -o StrictHostKeyChecking=accept-new -o ServerAliveInterval=30)
RSYNC_SSH=(ssh "${SSH_OPTS[@]}")

STAMP="$(date +%Y%m%d_%H%M%S)"
REMOTE_ROOT="$HOME/Desktop/pcyp_modeling_${STAMP}"
REMOTE_PCYP="\$HOME/Desktop"
# The remote project root used by the earlier bench scripts.
LEGACY_ROOT_CMD='DESKTOP="$HOME/Desktop"; [[ -d "$HOME/桌面" ]] && DESKTOP="$HOME/桌面"; echo "$DESKTOP/ylt/pcyp"'

CHECK_ONLY=0
[[ "${1:-}" == "--check" ]] && CHECK_ONLY=1

echo "=========================================================="
echo " target host : ${REMOTE}"
echo " remote root : ${REMOTE_ROOT}"
echo "=========================================================="

# ------------------------------------------------------------------ 0. probe
echo "[0] probing ${REMOTE} ..."
if ! ssh "${SSH_OPTS[@]}" "$REMOTE" 'echo "host=$(hostname)"; echo "user=$(whoami)"; echo "date=$(date)"'; then
  echo
  echo "!! ${REMOTE} is NOT reachable from this machine."
  echo "!! The laptop sits on 192.168.1.x; the lab subnet is 192.168.18.x."
  echo "!! Connect to the lab network (or a VPN that routes 192.168.18.0/24) and re-run."
  exit 2
fi

echo "[0] GPU:"
ssh "${SSH_OPTS[@]}" "$REMOTE" 'nvidia-smi --query-gpu=name,memory.total,memory.used --format=csv,noheader || echo "no nvidia-smi"'
ssh "${SSH_OPTS[@]}" "$REMOTE" 'ls -d $HOME/miniconda3/envs/* 2>/dev/null; ls -d $HOME/anaconda3/envs/* 2>/dev/null; which conda || true'

if [[ $CHECK_ONLY -eq 1 ]]; then
  echo "check complete"
  exit 0
fi

# ------------------------------------------------------- 1. build the bundle
BUNDLE_DIR="$REPO/work/deploy_${STAMP}"
mkdir -p "$BUNDLE_DIR"

echo "[1] staging bundle ..."
# Code
mkdir -p "$BUNDLE_DIR/bundle/scripts" "$BUNDLE_DIR/bundle/work" "$BUNDLE_DIR/bundle/data"

for f in p1_model_training_prep.py p1_deepmetab_evaluation.py p1_sequence_ranker.py \
         p1_cyp_substrate_model.py p1_sequence_ranker_benchmark.py \
         p1_sequence_family_retrieval.py p1_build_benchmark_queries.py \
         p1_run_nonself_homology.py p1_compute_esm_embeddings.py; do
  [[ -f "$REPO/scripts/$f" ]] && cp "$REPO/scripts/$f" "$BUNDLE_DIR/bundle/scripts/"
done
cp "$REPO/work/model4_sequence_ranker/patch_reaction_alignment.py" "$BUNDLE_DIR/bundle/scripts/" 2>/dev/null || true
cp "$REPO/work/model4_sequence_ranker/fetch_deepmetab_lfs.sh" "$BUNDLE_DIR/bundle/scripts/" 2>/dev/null || true

# DeepMetab checkout with real (non-pointer) weights and the recovered Reaction.py
mkdir -p "$BUNDLE_DIR/bundle/work/model4_sequence_ranker"
rsync -a --exclude '.git' "$REPO/work/model4_sequence_ranker/DeepMetab" \
      "$BUNDLE_DIR/bundle/work/model4_sequence_ranker/"

# ESM embedding cache
mkdir -p "$BUNDLE_DIR/bundle/work/esm_cache"
cp "$REPO"/work/esm_cache/*.npz "$BUNDLE_DIR/bundle/work/esm_cache/" 2>/dev/null || true

# Prepared datasets
mkdir -p "$BUNDLE_DIR/bundle/outputs/model_training_prep_20261123"
cp "$REPO"/outputs/model_training_prep_20261123/* \
   "$BUNDLE_DIR/bundle/outputs/model_training_prep_20261123/" 2>/dev/null || true

# The read-only working database (models read it; they never write to it)
mkdir -p "$BUNDLE_DIR/bundle/data/curation/publication_v1"
cp "$REPO/data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite" \
   "$BUNDLE_DIR/bundle/data/curation/publication_v1/" 2>/dev/null || true

# DeepMetab pretrained results (already produced locally on CPU) so the remote
# run can be compared against them without re-running the GPU pass.
mkdir -p "$BUNDLE_DIR/bundle/outputs/model1_deepmetab_20261123"
cp -R "$REPO/outputs/model1_deepmetab_20261123/." \
      "$BUNDLE_DIR/bundle/outputs/model1_deepmetab_20261123/" 2>/dev/null || true

cat > "$BUNDLE_DIR/bundle/REMOTE_RUN.sh" <<'REMOTE_RUNNER'
#!/usr/bin/env bash
# Runs on the GPU host.  Every stage below is a GPU or heavy-CPU job.
set -euo pipefail
cd "$1"

LOGDIR="outputs/remote_logs"
mkdir -p "$LOGDIR"

# ---- environment -----------------------------------------------------
PY=""
for cand in "$HOME/miniconda3/envs/pcyp-rxn/bin/python" \
            "$HOME/anaconda3/envs/pcyp-rxn/bin/python" \
            "$HOME/miniconda3/envs/DeepMetab/bin/python" \
            "$HOME/anaconda3/envs/DeepMetab/bin/python"; do
  [[ -x "$cand" ]] && { PY="$cand"; break; }
done
if [[ -z "$PY" ]]; then
  echo "!! no usable conda env found"; exit 3
fi
echo "python: $PY"
"$PY" -c "import torch;print('torch',torch.__version__,'cuda',torch.cuda.is_available())" || true

run() {
  local name="$1"; shift
  echo "=== $name ==="
  if "$@" > "$LOGDIR/$name.log" 2>&1; then
    echo "  OK   $name (log: $LOGDIR/$name.log)"
  else
    echo "  FAIL $name (log: $LOGDIR/$name.log)"
    tail -30 "$LOGDIR/$name.log"
  fi
}

# ---- stage 1: dataset preparation (read-only against the DB) ----------
run 01_prep "$PY" scripts/p1_model_training_prep.py

# ---- stage 2: DeepMetab ensemble inference on GPU --------------------
# The pretrained DeepMetab checkpoints are the upstream ones; the ensemble
# of 5 atom + 5 bond models and 5 substrate models runs on CUDA.
run 02_deepmetab bash -c '
  cd work/model4_sequence_ranker/DeepMetab
  "$0" predict_main.py \
    -i ../../../outputs/model_training_prep_20261123/01_DeepMetab_Input.csv \
    -o ../../../outputs/model1_deepmetab_20261123/results_gpu \
    -s False
' "$PY"

# ---- stage 3: DeepMetab evaluation against the experiments ------------
run 03_deepmetab_eval "$PY" scripts/p1_deepmetab_evaluation.py

# ---- stage 4: sequence ranker with ESM-2 on GPU -----------------------
run 04_sequence_ranker "$PY" scripts/p1_sequence_ranker.py \
  --use-esm --out outputs/model4_sequence_ranker_20261123_gpu

# ---- stage 4b: honest benchmarks -------------------------------------
run 04b_benchmark_honest "$PY" scripts/p1_sequence_ranker_benchmark.py --use-esm
run 04c_family_retrieval "$PY" scripts/p1_sequence_family_retrieval.py --use-esm

# ---- stage 4d: non-self homology search (the real GPU/CPU job) -------
# The V4 candidate table was built by searching each target's genome with
# the target's OWN sequence as the query, so its identity_pct leaks the
# answer.  This stage produces the evidence that is missing: homology
# searches run with queries that are NOT the target (an ortholog proxy from
# another genus, or a leave-one-out family consensus).
run 04d_build_queries "$PY" scripts/p1_build_benchmark_queries.py
run 04e_nonself_homology "$PY" scripts/p1_run_nonself_homology.py --threads 16

# ---- stage 5: CYP-substrate model -------------------------------------
run 05_cyp_substrate "$PY" scripts/p1_cyp_substrate_model.py \
  --out outputs/model2_cyp_substrate_20261123_gpu

# ---- stage 6: larger ESM-2 encoder (t33 650M) for the hard case ------
# The t12 35M encoder separates CYP families but not two members of the same
# family.  The 650M encoder is the standard fix and must run on the GPU.
run 06_esm650_embed "$PY" scripts/p1_compute_esm_embeddings.py --model t33_650M
run 06b_esm650_family_retrieval "$PY" scripts/p1_sequence_family_retrieval.py \
  --use-esm --esm-cache work/esm_cache/esm2_t33_650M.npz \
  --out outputs/model4_sequence_ranker_20261123_esm650

echo "=== ALL STAGES DONE ==="
REMOTE_RUNNER
chmod +x "$BUNDLE_DIR/bundle/REMOTE_RUN.sh"

TARBALL="$BUNDLE_DIR/bundle.tar.gz"
echo "[1] packing -> $TARBALL"
tar -czf "$TARBALL" -C "$BUNDLE_DIR" bundle
ls -lh "$TARBALL"

# ------------------------------------------------------- 2. push to remote
echo "[2] rsync to ${REMOTE} ..."
rsync -az -e "${RSYNC_SSH[*]}" "$TARBALL" "$REMOTE:/tmp/"
ssh "${SSH_OPTS[@]}" "$REMOTE" "mkdir -p '$REMOTE_ROOT' && tar -xzf /tmp/bundle.tar.gz -C '$REMOTE_ROOT' && echo extracted"

# ------------------------------------------------------- 3. run remotely
echo "[3] running on ${REMOTE} ..."
ssh "${SSH_OPTS[@]}" "$REMOTE" "bash '$REMOTE_ROOT/bundle/REMOTE_RUN.sh' '$REMOTE_ROOT/bundle'"

# ------------------------------------------------------- 4. pull results
echo "[4] pulling results back ..."
rsync -az -e "${RSYNC_SSH[*]}" \
  "$REMOTE:$REMOTE_ROOT/bundle/outputs/" \
  "$REPO/outputs/remote_156_${STAMP}/"

echo
echo "done. local copy: outputs/remote_156_${STAMP}/"
echo "remote root  : $REMOTE_ROOT"
