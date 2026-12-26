#!/usr/bin/env python3
"""Create the sole public GOLD/SILVER/BRONZE/ISOLATED/EXCLUDED release grade."""
from __future__ import annotations
import csv,json,hashlib
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
MASTER=Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_MASTER_FROZEN_20261127/PCYPCatDB_MASTER_TABLE_20261130_R6_V3_5.tsv')
OUT=ROOT/'outputs/PCYPCatDB_GOLD_FIVE_TIER_RELEASE_20261201'
def main():
 OUT.mkdir(parents=True,exist_ok=True)
 with MASTER.open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
 out=[]
 for r in rows:
  record=r['Record_Type'];qc=r['Chemical_Validation_Status'];dual=r['Dual_SMILES_Status'];seq=r['Enzyme_Identity_Status'];passed=r['Evidence_Passed']=='Y'
  quote=bool((r['Original_Evidence_Quote'] or '').strip() and (r['Evidence_Locator'] or '').strip())
  external=bool((r['External_Corroboration_Status'] or '').strip())
  identity_clear=bool((r['Enzyme_Standard_Name'] or '').strip() and (r['Source_Organism'] or '').strip()) and seq not in {'HOLD_ORGANISM_MISMATCH','P450RDB_REPORTED_NOT_INDEPENDENTLY_VERIFIED','P450RDB_REPORTED_NOT_PRIMARY_VERIFIED'}
  provenance_ok=passed or (quote and external)
  # Priority is intentional: explicit errors > unresolved key fields > quality tiers.
  if record=='EXCLUDED_HISTORY' or r['Evidence_Policy_Grade']=='NEG' or qc in {'FAIL','CONFLICT','STRUCTURE_CONFLICT_PENDING_CURATION'}:
   grade='EXCLUDED';reason='Explicit exclusion, negative/error evidence, or chemical conflict.'
  elif record in {'Core-set candidate, not in database (pending review)','UNRESOLVED','HOLD_FOR_HUMAN'} or r['Evidence_Review_Status'] in {'SOURCE_REVIEWED_UNRESOLVED','HUMAN_ADJUDICATION_REQUIRED','P450RDB_ORIGINAL_CONFLICT_HOLD'} or not passed:
   grade='ISOLATED';reason='A key enzyme, structure, catalytic-evidence, or admission question remains unresolved.'
  elif dual=='DUAL_BOTH' and qc=='PASS' and identity_clear and provenance_ok:
   grade='GOLD';reason='Enzyme identity, dual structures, PASS chemical QC, and either direct traceable evidence or traceable original evidence plus external corroboration are present.'
  elif quote and dual=='DUAL_BOTH' and qc=='PASS':
   grade='SILVER';reason='Reliable catalytic evidence and chemistry are present; one non-key completeness field is below GOLD.'
  elif passed or quote:
   grade='BRONZE';reason='A credible source is retained but one or more completeness fields remain limited.'
  else:
   grade='ISOLATED';reason='No sufficient evidence basis for normal release.'
  out.append({'Linked_Event_ID':r['Linked_Event_IDs'],'PMID':r['PMID'],'Enzyme':r['Enzyme_Standard_Name'],'Source_Organism':r['Source_Organism'],'Substrate':r['Substrate_Name'],'Product':r['Product_Name'],'GOLD_FIVE_TIER':grade,'Grade_Rationale':reason,'Dual_SMILES_Status':dual,'Chemical_QC':qc,'Evidence_Traceable':'Y' if quote else 'N','Sequence_Status':seq})
 with (OUT/'PCYPCatDB_GOLD_FIVE_TIER_RELEASE.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=out[0].keys(),delimiter='\t');w.writeheader();w.writerows(out)
 counts=Counter(x['GOLD_FIVE_TIER'] for x in out)
 (OUT/'GOLD_FIVE_TIER_SUMMARY.json').write_text(json.dumps({'records':len(out),'distribution':counts,'source_master_sha256':hashlib.sha256(MASTER.read_bytes()).hexdigest()},ensure_ascii=False,indent=2)+'\n')
 (OUT/'GOLD_FIVE_TIER_POLICY.md').write_text('# PCYPCatDB 唯一公开五级分级\n\n公开发布仅使用 GOLD、SILVER、BRONZE、ISOLATED、EXCLUDED。内部审核字段仅作溯源，不作为并列公开评级。\n',encoding='utf-8')
 print(json.dumps({'records':len(out),'distribution':counts},ensure_ascii=False,default=dict))
if __name__=='__main__':main()
