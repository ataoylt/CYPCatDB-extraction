#!/usr/bin/env python3
from __future__ import annotations
import csv,hashlib,json,sqlite3
from collections import Counter
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/unresolved_hold_evidence_audit_20261201'
def norm(s):
 import re
 return re.sub(r'[^a-z0-9]','',(s or '').lower())
def sid(*x):return hashlib.sha256('|'.join(x).encode()).hexdigest()[:24]
def main():
 OUT.mkdir(parents=True,exist_ok=True);p=json.loads((ROOT/'data/curation/publication_v1/current.json').read_text());db=sqlite3.connect(ROOT/p['database']);db.row_factory=sqlite3.Row;db.execute('pragma foreign_keys=on');now=datetime.now(timezone.utc).isoformat()
 db.execute('''CREATE TABLE IF NOT EXISTS unresolved_two_field_external_match (
 result_id TEXT PRIMARY KEY,event_id TEXT NOT NULL REFERENCES event(event_id),source_row_id TEXT,matched_pair TEXT NOT NULL,status TEXT NOT NULL,claim_id TEXT REFERENCES evidence_claim(claim_id),detail TEXT NOT NULL,created_utc TEXT NOT NULL)''')
 sources=[]
 for r in db.execute("select * from p450rdb_external_source where species_scope='PLANT'"):
  raw=json.loads(r['raw_row_json']);sources.append((r,raw))
 rows=[];counts=Counter();db.execute('begin immediate')
 try:
  events=list(db.execute("""select e.* from event_assessment a join event e on e.event_id=a.event_id where a.positive_disposition='UNRESOLVED'"""))
  for e in events:
   matches=[]
   for s,raw in sources:
    fields=[]
    if norm(e['reported_enzyme'])==norm(s['reported_enzyme']):fields.append('ENZYME')
    sub=(norm(e['substrate_name'])==norm(raw.get('Substrate1')) or (e['substrate_smiles'] and e['substrate_smiles']==raw.get('sub_Smiles1','')))
    pro=(norm(e['product_name'])==norm(raw.get('Product1')) or (e['product_smiles'] and e['product_smiles']==raw.get('pro_Smiles1','')))
    if sub:fields.append('SUBSTRATE')
    if pro:fields.append('PRODUCT')
    if len(fields)>=2:matches.append((s,','.join(fields)))
   has_orig=db.execute("select 1 from evidence_claim where event_id=? and (evidence_type='ORIGINAL_PDF_EXACT_QUOTE' or evidence_type in ('In vitro','In vivo')) limit 1",(e['event_id'],)).fetchone()
   if len(matches)==1:
    s,pair=matches[0];status='TWO_FIELD_EXTERNAL_PLUS_ORIGINAL' if has_orig else 'TWO_FIELD_EXTERNAL_SOURCE_STILL_MISSING';claim=''
    if has_orig:
     claim='PCYP_TWO_FIELD_EXT_'+sid(e['event_id'],s['source_row_id'])
     db.execute("""insert or ignore into evidence_claim (claim_id,event_id,pmid,doi,title,evidence_type,claim_role,legacy_table,legacy_row_id,reported_enzyme,reported_substrate,reported_product,v02_span_source,v02_source_location,v02_repair_status) values (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",(claim,e['event_id'],s['reported_pmid'] or '',s['reported_doi'] or '',s['reported_title'] or 'P450RDB two-field corroboration','EXTERNAL_DATABASE_TWO_FIELD_ENTITY_MATCH','EXTERNAL_DB_TWO_FIELD_CORROBORATION_NOT_DIRECT_PROOF','P450RDB',s['source_row_id'],e['reported_enzyme'],e['substrate_name'],e['product_name'],'P450RDB external row',f"{s['source_row_id']}; matched {pair}",'Two-field external corroboration; not complete directed-pair proof.'))
    detail=f"{s['source_row_id']}; exact {pair} match"
    source=s['source_row_id']
   elif len(matches)>1:status='MULTIPLE_TWO_FIELD_EXTERNAL_MATCHES';claim='';source='';pair='';detail=f'{len(matches)} matching external rows; no Claim created'
   else:status='NO_TWO_FIELD_EXTERNAL_MATCH';claim='';source='';pair='';detail='No local plant P450RDB row matched any two Event entities exactly'
   counts[status]+=1;db.execute('insert or replace into unresolved_two_field_external_match values (?,?,?,?,?,?,?,?)',('TFM_'+sid(e['event_id'],status,source),e['event_id'],source,pair,status,claim or None,detail,now));rows.append({'event_id':e['event_id'],'enzyme':e['reported_enzyme'],'substrate':e['substrate_name'],'product':e['product_name'],'source_row_id':source,'matched_pair':pair,'status':status,'claim_id':claim,'detail':detail})
  db.commit()
 except:db.rollback();raise
 with (OUT/'UNRESOLVED_178_TWO_FIELD_EXTERNAL_MATCH.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
 (OUT/'UNRESOLVED_178_TWO_FIELD_EXTERNAL_MATCH_SUMMARY.json').write_text(json.dumps({'events':len(rows),'counts':counts},ensure_ascii=False,indent=2)+'\n')
 print(json.dumps({'events':len(rows),'counts':counts},ensure_ascii=False,default=dict))
if __name__=='__main__':main()
