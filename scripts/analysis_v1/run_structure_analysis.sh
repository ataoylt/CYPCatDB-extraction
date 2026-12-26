#!/usr/bin/env bash
set -euo pipefail
INPUT="${1:?input directory required}"
OUT="${2:?output directory required}"
THREADS="${THREADS:-16}"
FOLDSEEK_BIN="${FOLDSEEK_BIN:-foldseek}"
TMALIGN_BIN="${TMALIGN_BIN:-TMalign}"
P2RANK_CMD="${P2RANK_CMD:-}"
JAVA_BIN="${JAVA_BIN:-java}"
mkdir -p "$OUT" "$OUT/foldseek_tmp" "$OUT/p2rank"
for tool in "$FOLDSEEK_BIN" "$TMALIGN_BIN" "$JAVA_BIN"; do command -v "$tool" >/dev/null || { echo "missing required tool: $tool" >&2; exit 2; }; done
[[ -n "$P2RANK_CMD" ]] || { echo "P2RANK_CMD is required and must point to the official prank executable" >&2; exit 2; }
[[ "$P2RANK_CMD" == /* && -x "$P2RANK_CMD" ]] || { echo "P2RANK_CMD must be an executable absolute path: $P2RANK_CMD" >&2; exit 2; }
MANIFEST="$INPUT/structures.tsv"; test -s "$MANIFEST" || { echo "missing structures.tsv" >&2; exit 2; }
STRUCT_DIR="$OUT/structures"; mkdir -p "$STRUCT_DIR"
python3 - "$MANIFEST" "$STRUCT_DIR" <<'PY'
import csv,os,sys
from pathlib import Path
rows=csv.DictReader(open(sys.argv[1]),delimiter='\t'); dst=Path(sys.argv[2]); n=0
for r in rows:
 if not r['mapping_status'].startswith('EXACT'): continue
 p=Path(r['path']);
 if not p.exists(): continue
 link=dst/(r['structure_id']+p.suffix.lower())
 if not link.exists(): os.symlink(p.resolve(),link)
 n+=1
if n<2: raise SystemExit('need at least two identity-mapped structures')
PY

"$FOLDSEEK_BIN" createdb "$STRUCT_DIR" "$OUT/structure_db"
"$FOLDSEEK_BIN" easy-search "$OUT/structure_db" "$OUT/structure_db" "$OUT/foldseek_all_vs_all.tsv" "$OUT/foldseek_tmp/search" \
 --format-output 'query,target,fident,alntmscore,qtmscore,ttmscore,qcov,tcov,evalue,bits' -c 0.8 --cov-mode 0 --threads "$THREADS"

# TM-align is run only for non-self Foldseek pairs with qTM or tTM >= 0.5.
python3 - "$OUT/foldseek_all_vs_all.tsv" "$STRUCT_DIR" "$OUT/tmalign_pairs.tsv" "$TMALIGN_BIN" <<'PY'
import csv,glob,re,subprocess,sys
from pathlib import Path
src,sd,out,exe=Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]),sys.argv[4]
files={p.stem:p for p in sd.iterdir()}; seen=set(); rows=[]
with src.open() as f:
 for r in csv.reader(f,delimiter='\t'):
  if len(r)<10 or r[0]==r[1]: continue
  key=tuple(sorted(r[:2]));
  if key in seen or max(float(r[4]),float(r[5]))<0.5: continue
  seen.add(key); a=files.get(r[0]); b=files.get(r[1]);
  if not a or not b: continue
  p=subprocess.run([exe,str(a),str(b)],text=True,capture_output=True,check=True).stdout
  tm=[float(x) for x in re.findall(r'TM-score=\s*([0-9.]+)',p)]
  rms=re.search(r'RMSD=\s*([0-9.]+)',p); ali=re.search(r'Aligned length=\s*(\d+)',p)
  rows.append([r[0],r[1],max(tm) if tm else '',rms.group(1) if rms else '',ali.group(1) if ali else ''])
with out.open('w',newline='') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['structure_id_1','structure_id_2','tm_score_max','rmsd','aligned_length']);w.writerows(rows)
PY

for f in "$STRUCT_DIR"/*; do "$P2RANK_CMD" predict -f "$f" -o "$OUT/p2rank/$(basename "$f")"; done
python3 - "$OUT" <<'PY'
import hashlib,json,sys
from pathlib import Path
out=Path(sys.argv[1]); req=[out/'foldseek_all_vs_all.tsv',out/'tmalign_pairs.tsv']; pockets=list((out/'p2rank').rglob('*predictions.csv'))
missing=[str(x) for x in req if not x.exists() or x.stat().st_size==0]
p={'state':'COMPLETED' if not missing and pockets else 'FAILED','missing':missing,'p2rank_prediction_files':len(pockets)}
(out/'structure_analysis_summary.json').write_text(json.dumps(p,indent=2)+'\n')
if p['state']!='COMPLETED': raise SystemExit(3)
PY

