#!/usr/bin/env python3
"""Create the first manually scoped reference-edge ledger for pathway curation.

Rows carry an explicit `edge_status`; only rows marked MAPPED_FROZEN_EVENT
may be rendered green in a future complete-pathway coverage figure.  This
script does not modify frozen release inputs or calculate coverage.
"""
from __future__ import annotations
import csv, hashlib
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
MASTER=ROOT/'deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv'
OUT=ROOT/'outputs/important_pathway_reference_panel_v1_20261203/priority_reference_edges'

ROWS=[
 # pathway, step, substrate, product, CYP?, frozen Event, external source, status, note
 ('sesamin','S01','(+)-pinoresinol','(+)-piperitol','CYP81Q1','PCYP_EVT_43d09ec5c89df69f','PMID:16785429','MAPPED_FROZEN_EVENT','First methylenedioxy bridge.'),
 ('sesamin','S02','(+)-piperitol','(+)-sesamin','CYP81Q1','PCYP_EVT_6b81cdef09280498','PMID:16785429','MAPPED_FROZEN_EVENT','Second methylenedioxy bridge.'),
 ('ginsenoside_ppt','G01','dammarenediol-II','protopanaxadiol','CYP716A47','PCYP_EVT_1cec51aedcd0cb0e','PMID:22039120','MAPPED_FROZEN_EVENT','C12 hydroxylation in Panax ginseng.'),
 ('ginsenoside_ppt','G02','protopanaxadiol','protopanaxatriol','CYP716A53v2','PCYP_EVT_230526d0354bfd5e','PMID:22875608','MAPPED_FROZEN_EVENT','C6 hydroxylation in Panax ginseng.'),
 ('glycyrrhizin','L01','beta-amyrin','11-oxo-beta-amyrin','CYP88D6','PCYP_EVT_47d556e5dcd015b8','PMID:18779566','MAPPED_FROZEN_EVENT','Net C11 oxidation; finer intermediate resolution still required.'),
 ('glycyrrhizin','L02','11-oxo-beta-amyrin','glycyrrhetinic acid','CYP72A154','PCYP_EVT_3fce6fd4f49d93d0','PMID:22128119','MAPPED_FROZEN_EVENT','Source-linked net C30 oxidation. Serial intermediates must be separately confirmed before a granular graph is frozen.'),
 ('artemisinin','A01','farnesyl diphosphate','amorpha-4,11-diene','ADS','', 'PMID:16458889','REFERENCE_ONLY_NON_CYP','Non-CYP terpene synthase; structure and direct reference edge need versioned import.'),
 ('artemisinin','A02','amorpha-4,11-diene','artemisinic alcohol','CYP71AV1','PCYP_EVT_23cdfd8a0285cb69','PMID:16458889','MAPPED_FROZEN_EVENT','CYP oxidation edge.'),
 ('artemisinin','A03','artemisinic alcohol','artemisinic aldehyde','CYP71AV1','PCYP_EVT_9cadbac66f8b52c8','PMID:16458889','MAPPED_FROZEN_EVENT','CYP oxidation edge.'),
 ('artemisinin','A04','artemisinic aldehyde','dihydroartemisinic aldehyde','DBR2','', 'Curated route note 2026-12-02','REFERENCE_ONLY_NON_CYP','Non-CYP reductase; requires independent source citation before coverage use.'),
 ('artemisinin','A05','dihydroartemisinic aldehyde','dihydroartemisinic acid','ALDH1','', 'Curated route note 2026-12-02','REFERENCE_ONLY_NON_CYP','Non-CYP dehydrogenase; requires independent source citation before coverage use.'),
 ('artemisinin','A06','dihydroartemisinic acid','artemisinin','non-enzymatic photooxidation','', 'Curated route note 2026-12-02','REFERENCE_ONLY_NON_CYP','Non-enzymatic terminal conversion; requires independent source citation before coverage use.'),
 ('brassinolide','B01','6-deoxocastasterone','castasterone','CYP85A2','PCYP_EVT_75c0421203e42919','PMID:16024588','MAPPED_FROZEN_EVENT','C6 oxidation; late-pathway reference edge.'),
 ('brassinolide','B02','castasterone','brassinolide','CYP85A2','PCYP_EVT_5ab0da29040ca9c1','PMID:16024588','MAPPED_FROZEN_EVENT','Baeyer–Villiger oxidation; terminal reference edge.'),
]

def sha(p):
 h=hashlib.sha256();
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()

def main():
 OUT.mkdir(parents=True,exist_ok=True)
 with MASTER.open(encoding='utf-8-sig',newline='') as f:
  master={r['Linked_Event_IDs']:r for r in csv.DictReader(f,delimiter='\t')}
 out=[]
 for pathway,step,sub,prod,enzyme,event,source,status,note in ROWS:
  r=master.get(event,{})
  if event and not r: raise ValueError(f'Missing frozen Event {event}')
  if r and (r['Substrate_Name']!=sub or r['Product_Name']!=prod):
   raise ValueError(f'Name mismatch for {event}: {r["Substrate_Name"]} -> {r["Product_Name"]}')
  out.append({'pathway_id':pathway,'reference_step_id':step,'substrate':sub,'product':prod,'enzyme_label':enzyme,
              'frozen_event_id':event,'edge_status':status,'reference_source':source,
              'event_pmid':r.get('PMID',''),'frozen_evidence_grade':r.get('Evidence_Policy_Grade',''),
              'chemical_validation':r.get('Chemical_Validation_Status',''),'note':note})
 with (OUT/'PRIORITY_REFERENCE_EDGE_LEDGER.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t');w.writeheader();w.writerows(out)
 (OUT/'README.md').write_text('# Priority reference-edge ledger\n\nThis is a source-linked extraction sheet, not a published denominator. Eight CYP edges are mapped to frozen Events. Five non-CYP artemisinin edges are retained as reference-only context; three have incomplete independent citation capture and therefore cannot be used for coverage or ablation until closed. The glycyrrhizin C30 conversion is intentionally kept as a source-linked net endpoint until its serial intermediates are independently confirmed.\n',encoding='utf-8')
 (OUT/'SUMMARY.json').write_text(__import__('json').dumps({'master_sha256':sha(MASTER),'edges':len(out),'mapped_frozen_events':sum(x['edge_status']=='MAPPED_FROZEN_EVENT' for x in out),'reference_only_non_cyp':sum(x['edge_status']=='REFERENCE_ONLY_NON_CYP' for x in out),'coverage_eligible_pathways':[]},indent=2)+'\n')
 print(len(out),sum(x['edge_status']=='MAPPED_FROZEN_EVENT' for x in out))
if __name__=='__main__':main()
