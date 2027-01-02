"""Read-only checks, Python 3.8+. Does not infer grades or reproduce manual review.
Run python check_frozen_audit.py [--export frozen.csv] [--pool candidate_ids.tsv]
Optional UTF-8 CSV/TSV export must contain record_id, quality_grade and
chemical_qc_status (PASS, REVIEW, FAIL, SKIPPED or SKIP). Pool must be a
candidate-only file with a record_id header, not all events_lock rows.
"""
import csv, argparse
from pathlib import Path
from collections import Counter

def require(test, message):
    if not test:
        raise SystemExit('FAILED: '+message)

def read(path):
    with open(path, encoding='utf-8-sig', newline='') as handle:
        data=list(csv.DictReader(handle,delimiter='\t' if Path(path).suffix.lower()=='.tsv' else ','))
    rows={r['record_id'].strip():r for r in data}
    require(len(rows)==len(data) and '' not in rows,'duplicate or empty record_id')
    return rows

def key(r):
    qc=r['chemical_qc_status'].upper().strip()
    return r['quality_grade'].upper().strip(), ('SKIPPED' if qc=='SKIP' else qc)

def eligible(r):
    g,q=key(r)
    return g in ('GOLD','SILVER','BRONZE') and q=='PASS'

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--export')
parser.add_argument('--pool')
args=parser.parse_args()
a=read(Path(__file__).with_name('CYPCatDB_Audit22_EN.csv'))
require(Counter(map(key,a.values()))=={('SILVER','FAIL'):9,('EXCLUDED','PASS'):9,('EXCLUDED','REVIEW'):4},'grade by QC')
require(Counter(r['decision_basis'] for r in a.values())=={'Missing enzyme':11,'Composite exclusion code':2,'Net conversion in the assay system':3,'Prior single-step assignment':5,'Enzyme-specific evidence':1},'basis')
ex=[r for r in a.values() if key(r)[0]=='EXCLUDED']
require(len({r['PMID'] for r in ex})==7 and all(not r['enzyme'].strip() for r in ex),'excluded metadata')
require(all(not eligible(r) and r['eligible_for_modeling']=='No' for r in a.values()),'eligibility')
print('22 unique audit rows checked. Eligible by rule: 0.')
if args.export:
    d=read(args.export)
    expected={'GOLD':[357,0,0,0],'SILVER':[1147,20,9,32],'BRONZE':[2,236,0,256],'MERGED':[223,12,2,11],'EVIDENCE_ARCHIVE':[4,1,22,446],'EXCLUDED':[56,24,20,14]}
    counts=Counter(map(key,d.values()))
    require(len(d)==2894 and all(counts[g,q]==v for g,vals in expected.items() for q,v in zip(['PASS','REVIEW','FAIL','SKIPPED'],vals)),'Table S4')
    require(all(i in d and key(d[i])==key(a[i]) for i in a),'audit rows vs export')
    ids={i for i,r in d.items() if eligible(r)}
    require(len(ids)==1506,'candidate count')
    print('Export matches Table S4 and the 22 grade/QC pairs.')
else: print('Full export not checked.')
if args.pool:
    pool=set(read(args.pool))
    require(len(pool)==1506 and not pool.intersection(a),'candidate pool size or audit overlap')
    if args.export: require(pool==ids,'candidate membership differs from export')
    print('Candidate file checked. Overlap: 0.')
else: print('Actual candidate file not checked.')
