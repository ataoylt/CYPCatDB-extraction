#!/usr/bin/env python3
"""Audit the current V3 core pathway layer without filling missing biology."""
from __future__ import annotations
import csv, json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
V3=ROOT/'outputs/core_biosynthetic_pathway_panel_v3_20261203'
OUT=V3/'acceptance_audit_current'

def read(p):
 with p.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,x):
 with p.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(x[0]),delimiter='\t');w.writeheader();w.writerows(x)

def main():
 OUT.mkdir(exist_ok=True)
 core=read(V3/'CORE_PATHWAY_COMPLETENESS_LEDGER.tsv')
 edges=read(V3/'CORE_REFERENCE_EDGE_LEDGER.tsv')
 by={}
 for e in edges:by.setdefault(e['pathway_id'],[]).append(e)
 rows=[]; gaps=[]
 for p in core:
  pid=p['Pathway_ID']; x=by.get(pid,[]); mapped=[e for e in x if e['Mapping_Decision']=='ACCEPTED_FROZEN_EVENT']
  ref_only=[e for e in x if e['Mapping_Decision']!='ACCEPTED_FROZEN_EVENT']
  # The existing ledger contains only progressively collected edges, so it may
  # demonstrate partial support but cannot establish a complete route.
  chem='PARTIAL' if x else 'FAIL'
  reaction='PARTIAL' if x else 'FAIL'
  enzyme='PARTIAL' if x else 'FAIL'
  evidence='PARTIAL' if x else 'FAIL'
  mapping='PARTIAL' if mapped else 'FAIL'
  outcome='PARTIAL' if x else 'FAIL'
  gaps_text=[]
  if not x:gaps_text.append('No source-linked reference reaction edge has been entered.')
  else:
   gaps_text.append('Full start-to-end graph is not yet represented in the V3 ledger.')
   if ref_only:gaps_text.append(f'{len(ref_only)} reference-only non-CYP/unmapped edge(s) need source/structure closure.')
   gaps_text.append('Standardized structures have not yet been entered for every reference node.')
  rows.append({'Pathway_ID':pid,'Pathway_Name':p['Pathway_Name'],'Reference_Edges_Current':len(x),'Mapped_Frozen_Events_Current':len(mapped),'Reference_Only_Edges_Current':len(ref_only),'Chemical_Completeness':chem,'Reaction_Completeness':reaction,'Enzyme_Completeness':enzyme,'Evidence_Completeness':evidence,'Database_Mapping_Completeness':mapping,'Acceptance_Outcome':outcome,'Drawing_Eligible':'N','Coverage_Eligible':'N','Ablation_Eligible':'N','Specific_Gaps':' '.join(gaps_text)})
  for text in gaps_text:gaps.append({'Pathway_ID':pid,'Audit_Axis':'current V3 acceptance','Status':'OPEN','Gap':text})
 write(OUT/'SIX_PATHWAY_COMPLETENESS_AUDIT.tsv',rows)
 write(OUT/'SIX_PATHWAY_OPEN_GAPS.tsv',gaps)
 s={'pathways':len(rows),'PASS':sum(r['Acceptance_Outcome']=='PASS' for r in rows),'PARTIAL':sum(r['Acceptance_Outcome']=='PARTIAL' for r in rows),'FAIL':sum(r['Acceptance_Outcome']=='FAIL' for r in rows),'drawing_eligible':0,'coverage_eligible':0}
 (OUT/'SUMMARY.json').write_text(json.dumps(s,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
 print(json.dumps(s,ensure_ascii=False))
if __name__=='__main__':main()
