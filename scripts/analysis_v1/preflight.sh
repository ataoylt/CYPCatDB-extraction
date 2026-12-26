#!/usr/bin/env bash
set -euo pipefail
failed=0
check() {
  local label="$1"; shift
  if command -v "$1" >/dev/null 2>&1; then printf 'OK\t%s\t%s\n' "$label" "$(command -v "$1")"
  else printf 'MISSING\t%s\t%s\n' "$label" "$1"; failed=1; fi
}
check Python python3
check MMseqs2 "${MMSEQS_BIN:-mmseqs}"
check MAFFT "${MAFFT_BIN:-mafft}"
if [[ -n "${IQTREE_BIN:-}" ]]; then
  check IQ-TREE "$IQTREE_BIN"
else
  iqtree_found=""
  for candidate in iqtree3 iqtree2 iqtree; do
    if command -v "$candidate" >/dev/null 2>&1; then iqtree_found="$candidate"; break; fi
  done
  if [[ -n "$iqtree_found" ]]; then
    printf 'OK\tIQ-TREE\t%s\n' "$(command -v "$iqtree_found")"
  else
    printf 'MISSING\tIQ-TREE\tiqtree3/iqtree2/iqtree\n'; failed=1
  fi
fi
check Foldseek "${FOLDSEEK_BIN:-foldseek}"
check TM-align "${TMALIGN_BIN:-TMalign}"
check Java "${JAVA_BIN:-java}"
if [[ -z "${P2RANK_CMD:-}" ]]; then
  printf 'MISSING\tP2Rank\tset P2RANK_CMD to the absolute path of official prank\n'; failed=1
elif [[ "$P2RANK_CMD" != /* || ! -x "$P2RANK_CMD" ]]; then
  printf 'INVALID\tP2Rank\tP2RANK_CMD must be an executable absolute path: %s\n' "$P2RANK_CMD"; failed=1
else
  printf 'OK\tP2Rank\t%s\n' "$P2RANK_CMD"
fi
python3 - <<'PY' || failed=1
import numpy, scipy
from rdkit import rdBase
print('OK\tPython libraries\tRDKit='+rdBase.rdkitVersion+'; NumPy='+numpy.__version__+'; SciPy='+scipy.__version__)
PY
exit "$failed"
