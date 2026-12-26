#!/usr/bin/env python3
"""Seal V3 scope and create the only permitted next-stage acceptance ledger."""
from __future__ import annotations
import csv, hashlib, json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
V3=ROOT/'outputs/core_biosynthetic_pathway_panel_v3_20261203'
MASTER=ROOT/'deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv'

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def main():
 with (V3/'CORE_PATHWAY_COMPLETENESS_LEDGER.tsv').open(encoding='utf-8',newline='') as f:
  core=list(csv.DictReader(f,delimiter='\t'))
 checks=[]
 for r in core:
  checks.append({'Pathway_ID':r['Pathway_ID'],'Pathway_Name':r['Pathway_Name'],
   'Start_and_End_Fixed':'Y' if r['Start_Compound'] and r['Final_Product'] else 'N',
   'All_Required_Nodes_With_Structure':'PENDING', 'Directed_Edge_Graph_Complete':'PENDING',
   'CYP_Identity_And_Species_Complete':'PENDING','Every_Edge_Source_Traceable':'PENDING',
   'Event_Mapping_Or_Unmatched_Status_Complete':'PENDING','Unresolved_Edges_Explicit':'PENDING',
   'Drawing_Eligible':'N','Coverage_Eligible':'N','Ablation_Eligible':'N',
   'Acceptance_Outcome':'PENDING_COMPLETE_PATHWAY_AUDIT'})
 with (V3/'CORE_PATHWAY_COMPLETENESS_ACCEPTANCE.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(checks[0]),delimiter='\t');w.writeheader();w.writerows(checks)
 manifest={'scope_version':'V3','scope_status':'FROZEN_NO_NEW_PATHWAYS','core_pathways':[r['Pathway_ID'] for r in core],
  'prohibited':['new pathway candidates','coverage calculation before acceptance','reaction ablation before acceptance','use of sanguinarine as berberine reference'],
  'next_deliverable':'six-pathway completeness acceptance result','frozen_master_sha256':sha(MASTER)}
 (V3/'SCOPE_FREEZE.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
 print(json.dumps(manifest,ensure_ascii=False))
if __name__=='__main__':main()
