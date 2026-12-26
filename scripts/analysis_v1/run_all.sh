#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
OUT="${1:-$ROOT/outputs/methods_2_4_2_5_server_run}"
STRUCTURES="${STRUCTURES:-}"
P2RANK_CMD="${P2RANK_CMD:-}"
[[ -n "$STRUCTURES" ]] || { echo "STRUCTURES is required; provide the absolute directory containing the verified PDB/mmCIF files" >&2; exit 2; }
[[ "$STRUCTURES" == /* && -d "$STRUCTURES" ]] || { echo "STRUCTURES must be an existing absolute directory: $STRUCTURES" >&2; exit 2; }
[[ -n "$P2RANK_CMD" ]] || { echo "P2RANK_CMD is required; provide the absolute path to the official prank executable" >&2; exit 2; }
[[ "$P2RANK_CMD" == /* && -x "$P2RANK_CMD" ]] || { echo "P2RANK_CMD must be an executable absolute path: $P2RANK_CMD" >&2; exit 2; }
export STRUCTURES P2RANK_CMD
"$ROOT/scripts/analysis_v1/preflight.sh"
mkdir -p "$OUT"/{inputs,chemical,sequence,structure,association,logs}
python3 "$ROOT/scripts/analysis_v1/prepare_inputs.py" --out "$OUT/inputs" --structure-dir "$STRUCTURES" | tee "$OUT/logs/01_prepare.log"
python3 "$ROOT/scripts/analysis_v1/suggest_pathway_mappings.py" --input "$OUT/inputs" \
 --out "$OUT/inputs/pathway_event_map_candidates.tsv" | tee "$OUT/logs/01b_pathway_candidates.log"
python3 "$ROOT/scripts/analysis_v1/pathway_chemical_analysis.py" --input "$OUT/inputs" --out "$OUT/chemical" \
 --catalog "$ROOT/scripts/analysis_v1/pathway_catalog.tsv" | tee "$OUT/logs/02_chemical.log"
"$ROOT/scripts/analysis_v1/run_sequence_analysis.sh" "$OUT/inputs" "$OUT/sequence" | tee "$OUT/logs/03_sequence.log"
"$ROOT/scripts/analysis_v1/run_structure_analysis.sh" "$OUT/inputs" "$OUT/structure" | tee "$OUT/logs/04_structure.log"
python3 "$ROOT/scripts/analysis_v1/association_analysis.py" --input "$OUT/inputs" --chemical "$OUT/chemical" \
 --sequence "$OUT/sequence" --structure "$OUT/structure" --out "$OUT/association" | tee "$OUT/logs/05_association.log"
python3 - "$OUT" <<'PY'
import hashlib,json,sys
from pathlib import Path
out=Path(sys.argv[1]); files=[p for p in out.rglob('*') if p.is_file()]
manifest={str(p.relative_to(out)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
(out/'SHA256SUMS.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(f'COMPLETED: {len(files)} files; {out}')
PY

