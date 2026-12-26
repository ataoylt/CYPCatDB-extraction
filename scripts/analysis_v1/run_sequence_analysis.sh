#!/usr/bin/env bash
set -euo pipefail
INPUT="${1:?input directory required}"
OUT="${2:?output directory required}"
THREADS="${THREADS:-16}"
MMSEQS_BIN="${MMSEQS_BIN:-mmseqs}"
MAFFT_BIN="${MAFFT_BIN:-mafft}"
IQTREE_BIN="${IQTREE_BIN:-}"
if [[ -z "${IQTREE_BIN:-}" ]]; then
  for candidate in iqtree3 iqtree2 iqtree; do
    if command -v "$candidate" >/dev/null 2>&1; then IQTREE_BIN="$candidate"; break; fi
  done
fi
IQTREE_BIN="${IQTREE_BIN:-}"
mkdir -p "$OUT" "$OUT/mmseqs_tmp"
for tool in "$MMSEQS_BIN" "$MAFFT_BIN"; do command -v "$tool" >/dev/null || { echo "missing required tool: $tool" >&2; exit 2; }; done
[[ -n "$IQTREE_BIN" ]] && command -v "$IQTREE_BIN" >/dev/null || { echo "missing IQ-TREE; set IQTREE_BIN or install iqtree3/iqtree2" >&2; exit 2; }
FASTA="$INPUT/sequences.faa"
test -s "$FASTA" || { echo "missing sequences.faa" >&2; exit 2; }

# All-v-all identities used by the sequence–chemistry association stage.
"$MMSEQS_BIN" easy-search "$FASTA" "$FASTA" "$OUT/mmseqs_all_vs_all.tsv" "$OUT/mmseqs_tmp/search" \
  --format-output 'query,target,fident,qcov,tcov,evalue,bits' --min-seq-id 0.0 -c 0.0 --max-seqs 100000 --threads "$THREADS"

for identity in 0.30 0.40 0.50 0.60 0.70 0.80 0.90; do
  tag="${identity/./}"
  "$MMSEQS_BIN" easy-cluster "$FASTA" "$OUT/cluster_${tag}" "$OUT/mmseqs_tmp/cluster_${tag}" \
    --min-seq-id "$identity" -c 0.80 --cov-mode 0 --threads "$THREADS"
done

"$MAFFT_BIN" --auto --thread "$THREADS" "$FASTA" > "$OUT/sequences.mafft.faa"
"$IQTREE_BIN" -s "$OUT/sequences.mafft.faa" -m MFP -B 1000 --alrt 1000 -T AUTO --prefix "$OUT/cyp_reference"
python3 - "$OUT" <<'PY'
import hashlib,json,sys
from pathlib import Path
out=Path(sys.argv[1]); required=[out/'mmseqs_all_vs_all.tsv',out/'sequences.mafft.faa',out/'cyp_reference.treefile']
missing=[str(x) for x in required if not x.exists() or x.stat().st_size==0]
payload={'state':'COMPLETED' if not missing else 'FAILED','missing':missing,'files':{str(x.name):hashlib.sha256(x.read_bytes()).hexdigest() for x in required if x.exists()}}
(out/'sequence_analysis_summary.json').write_text(json.dumps(payload,indent=2)+'\n')
if missing: raise SystemExit(3)
PY

