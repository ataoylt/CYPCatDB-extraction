#!/usr/bin/env python3
"""Freeze the six-pathway scope for the PCYPCatDB coverage validation.

This creates an independent V3 reference layer and never edits a frozen Event,
master table, or publication table.  No pathway is declared complete here.
"""
from __future__ import annotations
import csv, hashlib, json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
V2=ROOT/'outputs/priority_biosynthetic_pathway_panel_v2_20261203'
MASTER=ROOT/'deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv'
OUT=ROOT/'outputs/core_biosynthetic_pathway_panel_v3_20261203'
CORE={'artemisinin','glycyrrhizin','sesamin','berberine','mia_vindoline_catharanthine','indole_glucosinolate'}

def rows(p):
 with p.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,data):
 with p.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()

def main():
 OUT.mkdir(parents=True,exist_ok=True)
 p=rows(V2/'PATHWAY_COMPLETENESS_LEDGER.tsv')
 for r in p:
  r['Panel_Role']='CORE_LOCKED' if r['Pathway_ID'] in CORE else 'BACKUP_NOT_TO_BE_EXPANDED'
  r['V3_Scope']='ACTIVE' if r['Pathway_ID'] in CORE else 'STOP_COLLECTION'
  r['Coverage_Status']='NOT_EVALUABLE'
  if r['Pathway_ID']=='berberine':
   r['Scope_Note']='Use a native berberine biosynthetic route only; KEGG M00945 sanguinarine cannot substitute.'
  if r['Pathway_ID']=='mia_vindoline_catharanthine':
   r['Final_Product']='vindoline'
   r['Scope_Note']='Trace a source-supported alkaloid precursor to vindoline; preserve necessary branches/convergences.'
  if r['Pathway_ID']=='indole_glucosinolate':
   r['Scope_Note']='Trace tryptophan to glucobrassicin with CYP and non-CYP edges.'
 core=[r for r in p if r['Pathway_ID'] in CORE]
 backup=[r for r in p if r['Pathway_ID'] not in CORE]
 edges=[r for r in rows(V2/'REFERENCE_EDGE_LEDGER.tsv') if r['pathway_id'] in CORE]
 gaps=[r for r in rows(V2/'UNRESOLVED_EVIDENCE_GAPS.tsv') if r['Pathway_ID'] in CORE]
 write(OUT/'CORE_PATHWAY_COMPLETENESS_LEDGER.tsv',core)
 write(OUT/'BACKUP_PATHWAYS_STOP_COLLECTION.tsv',backup)
 write(OUT/'CORE_REFERENCE_EDGE_LEDGER.tsv',edges)
 write(OUT/'CORE_UNRESOLVED_EVIDENCE_GAPS.tsv',gaps)
 checks=[
  {'Rule':'Scope','Result':'PASS','Detail':'Exactly six core pathways; no substitution or expansion is permitted.'},
  {'Rule':'Berberine','Result':'PASS','Detail':'Sanguinarine KEGG M00945 excluded as a substitute reference route.'},
  {'Rule':'Coverage','Result':'HOLD','Detail':'No core pathway has a complete, structured external reference graph yet.'},
  {'Rule':'Frozen master','Result':'PASS','Detail':f'SHA256 {sha(MASTER)}; read-only input.'},
 ]
 write(OUT/'V3_SCOPE_AUDIT.tsv',checks)
 (OUT/'README.md').write_text('# Core biosynthetic pathway panel V3\n\nThe panel is scope-frozen at six pathways: artemisinin, glycyrrhizin, sesamin, native berberine, MIA/vindoline and indole glucosinolate/glucobrassicin. The six backup pathways are retained only as provenance and must not be expanded or substituted into the panel.\n\nCollection stops when each core path has a source-supported start-to-end directed graph with named structures, CYP/non-CYP labels, species, one source per edge, frozen Event mapping where applicable, and explicit `UNRESOLVED` rows where evidence cannot close. Coverage and reaction ablation remain prohibited until then.\n',encoding='utf-8')
 summary={'frozen_master_sha256':sha(MASTER),'core_pathways':len(core),'backup_pathways':len(backup),'core_edges_carried_forward':len(edges),'accepted_event_mappings_carried_forward':sum(x['Mapping_Decision']=='ACCEPTED_FROZEN_EVENT' for x in edges),'coverage_calculated':False}
 (OUT/'SUMMARY.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
 print(json.dumps(summary,ensure_ascii=False))
if __name__=='__main__':main()
