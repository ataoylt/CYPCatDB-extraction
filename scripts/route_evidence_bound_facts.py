"""Read-only name-screen versus frozen v0.8; chemical identity remains OPEN."""
from pathlib import Path
import csv,json,re,hashlib
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/PCYPCatDB_evidence_bound_regression_20261102'
def norm(s):return re.sub(r'\s+',' ',s).strip().casefold()
def member(s):
 m=re.findall(r'CYP\d+[A-Za-z]*\d*[A-Za-z]*',s,re.I)
 return m[0].upper() if len(m)==1 else norm(s)
def write(p,rows,fields):
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
def run(group):
 folder=OUT/group;guards={r['fact_id']:r for r in csv.DictReader((folder/'GUARDED_FACT_REVIEW.tsv').open(),delimiter='\t')}
 baseline=json.loads((ROOT/'outputs/PCYPCatDB_v09_expansion_20261101/PROTECTED_BASELINE.json').read_text());ep=next(p for p in baseline if p.endswith('events_submission.tsv'));cp=next(p for p in baseline if p.endswith('claims_submission.tsv'))
 events=list(csv.DictReader(open(ep),delimiter='\t'));claims=list(csv.DictReader(open(cp),delimiter='\t'));index={}
 for e in events:index.setdefault((member(e['enzyme']),norm(e['source_organism']),norm(e['substrate']),norm(e['product'])),[]).append(e)
 records=[json.loads(f.read_text()) for f in (folder/'documents').glob('*.json')];rows=[];chem=[]
 try:
  from rdkit import Chem
  from rdkit.Chem import rdMolDescriptors
 except ImportError:Chem=None
 for record in records:
  pmid=record['document_key'].split(':',1)[-1]
  for f in record['facts']:
   fid=hashlib.sha256((record['document_key']+f['signature']).encode()).hexdigest()[:24];g=guards[fid];fields=f['fields'];vals={k:fields.get(k,{}).get('v','') for k in ['enzyme','source_taxon','substrate','product']}
   hits=index.get((member(vals['enzyme']),norm(vals['source_taxon']),norm(vals['substrate']),norm(vals['product'])),[]) if all(vals.values()) else []
   ids={e['event_id'] for e in hits};same=[c for c in claims if c['event_id'] in ids and pmid in re.findall(r'\b\d{6,9}\b',c['pmid'])]
   if g['guarded_status']=='HOLD':route='HOLD'
   elif g['guarded_route']!='CYP_EVENT_OR_EXISTING_CLAIM_DEDUP_REQUIRED':route=g['guarded_route']
   elif hits:route='EXISTING_EVENT_SAME_PUBLICATION_EXPERIMENT_DEDUP_PENDING' if same else 'EXISTING_EVENT_NEW_CLAIM_CANDIDATE_NOT_APPROVED'
   else:route='UNRESOLVED_EVENT_MATCH_NOT_PROVEN_NEW_EVENT'
   rows.append({'fact_id':fid,'document_key':record['document_key'],**vals,'screen_route':route,'strict_name_event_ids':';'.join(sorted(ids)),'same_publication_claim_ids':';'.join(c['claim_id'] for c in same),'name_match_proves_chemical_identity':'N','primary_structure_check':'NOT_DONE','final_new_event_decision':'PENDING','formal_admission':'N'})
   for e in hits:
    for side in ['substrate','product']:
     raw=e[side+'_smiles'];m=Chem.MolFromSmiles(raw) if raw and Chem else None
     chem.append({'fact_id':fid,'event_id':e['event_id'],'side':side,'frozen_smiles':raw,'parse':'PASS' if m else 'MISSING_INVALID_OR_RUNTIME_UNAVAILABLE','formula':rdMolDescriptors.CalcMolFormula(m) if m else '', 'primary_graph_match':'NOT_VERIFIED','source_structure_override':'N'})
 write(folder/'EVENT_CLAIM_ROUTING_NOT_ADMITTED.tsv',rows,list(rows[0]) if rows else ['fact_id'])
 write(folder/'FROZEN_GRAPH_PARSE_NOT_PRIMARY_CHEMISTRY_APPROVAL.tsv',chem,list(chem[0]) if chem else ['fact_id','event_id','primary_graph_match'])
 print(group,'facts',len(rows),'strict_name_anchors',sum(bool(r['strict_name_event_ids']) for r in rows),'frozen_structure_checks',len(chem))
if __name__=='__main__':
 import sys;run(sys.argv[1] if len(sys.argv)>1 else 'original5')
