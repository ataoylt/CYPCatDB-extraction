#!/usr/bin/env python3
"""Read the signed/applied reference layer. Never changes frozen or production data."""
from pathlib import Path
import argparse,csv,hashlib,json
ROOT=Path(__file__).resolve().parents[1]
def load_current(validate=True):
 pointer=json.loads((ROOT/'data/curation/reference_sequences/current.json').read_text())
 release=ROOT/pointer['release_directory']
 if validate:
  assert hashlib.sha256((release/'release_manifest.tsv').read_bytes()).hexdigest()==pointer['release_manifest_sha256']
  for r in csv.DictReader((release/'release_manifest.tsv').open(),delimiter='\t'):
   assert hashlib.sha256((release/r['path']).read_bytes()).hexdigest()==r['sha256'],r['path']
 rows=list(csv.DictReader((ROOT/pointer['admitted_records']).open(),delimiter='\t'))
 assert len(rows)==pointer['reference_count'] and len({r['enzyme_id'] for r in rows})==len(rows)
 return pointer,rows
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--enzyme',action='append');args=p.parse_args();pointer,rows=load_current()
 selected=[r for r in rows if r['enzyme_id'] in args.enzyme] if args.enzyme else []
 if args.enzyme:assert len(selected)==len(set(args.enzyme)),'Requested Enzyme not in current admitted references'
 print(json.dumps({'batch_id':pointer['batch_id'],'status':pointer['status'],'admitted_reference_records':len(rows),'selected':[{k:v for k,v in r.items() if k!='protein_sequence'} for r in selected]},ensure_ascii=False,indent=2))
