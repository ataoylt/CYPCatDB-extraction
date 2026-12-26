#!/usr/bin/env python3
"""Generate review-only pathway mapping candidates; never marks them CURATED."""
from __future__ import annotations
import argparse,re
from pathlib import Path
from common import read_tsv,write_tsv

RULES={
 'artemisinin':r'artemisinin|amorpha|cyp71av1', 'taxol':r'taxol|paclitaxel|taxadien|cyp725',
 'tanshinone':r'tanshinone|miltiradiene|cyp76ah|cyp76ak', 'mia_vinblastine':r'vinblastine|vindoline|catharanthine|tabersonine',
 'bia_morphine':r'morphine|reticuline|salutaridine|cyp719|cyp80g', 'aflatoxin':r'aflatoxin|sterigmatocystin|orda',
 'trichothecene':r'trichothecene|deoxynivalenol|tri4|tri1', 'lovastatin':r'lovastatin|monacolin|lova',
 'macrolide':r'erythromycin|filipin|epothilone|rapamycin|pikc|eryf|epok', 'meroterpenoid':r'meroterpenoid',
}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args()
 rows=[]
 for e in read_tsv(a.input/'events.tsv'):
  if e['evidence_eligible']!='Y':continue
  text=' '.join(e.get(k,'') for k in ['enzyme_name','substrate_name','product_name','reaction_type','source_organism']).lower()
  for pid,pat in RULES.items():
   hits=sorted(set(re.findall(pat,text,re.I)))
   if hits:rows.append({'event_id':e['event_id'],'pathway_id':pid,'step_id':'','mapping_status':'RULE_CANDIDATE',
     'evidence_note':'term match only; curator must verify pathway and step: '+','.join(hits)})
 write_tsv(a.out,rows,['event_id','pathway_id','step_id','mapping_status','evidence_note'])
 print(f'{len(rows)} review-only candidates -> {a.out}')
if __name__=='__main__':main()
