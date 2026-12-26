"""Export typed summary tables from the active PCYPCatDB SQLite library."""
from __future__ import annotations
import csv,hashlib,json,sqlite3
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
CURRENT=ROOT/'data/curation/publication_v1/current.json'
OUT=ROOT/'work/pcyp_summary_workbook/data.json'
def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''): h.update(b)
 return h.hexdigest()
def rows(c,q,heads): return [dict(zip(heads,r)) for r in c.execute(q)]
def main():
 ptr=json.loads(CURRENT.read_text());db=ROOT/ptr['database'];c=sqlite3.connect(db)
 data={
  'metadata':{'database':str(db),'sha256':digest(db),'generated_date':'2026-11-22','integrity_check':c.execute('pragma integrity_check').fetchone()[0],'foreign_key_violations':len(c.execute('pragma foreign_key_check').fetchall())},
  'overview':[
   {'Metric':'Formal Event','Count':c.execute('select count(*) from event').fetchone()[0],'Meaning':'All current Event rows, including history, positive, hold and exclusion.'},
   {'Metric':'Evidence Claim','Count':c.execute('select count(*) from evidence_claim').fetchone()[0],'Meaning':'All primary, experimental, pathway and external evidence claims.'},
   {'Metric':'Verified Core','Count':c.execute("select count(*) from event_assessment where positive_disposition='VERIFIED_CORE'").fetchone()[0],'Meaning':'Strict direct-catalysis core under the existing gate.'},
   {'Metric':'Evidence-qualified P1 Event','Count':c.execute('select count(*) from v1_evidence_qualified_event').fetchone()[0],'Meaning':'P1 VERIFIED/PARTIAL rows with Event, dual SMILES assertion and original-PDF Claim.'},
   {'Metric':'P1 candidate evidence queue','Count':c.execute('select count(*) from v1_p1_candidate_evidence_queue').fetchone()[0],'Meaning':'Complete source evidence but no formal Event yet.'},
   {'Metric':'P1 structure assertions','Count':c.execute('select count(*) from p1_event_structure_assertion').fetchone()[0],'Meaning':'Versioned master dual-SMILES assertions.'},
   {'Metric':'V4 Phase2 sequence candidates','Count':c.execute('select count(*) from pcyp_v4_phase2_sequence_candidate').fetchone()[0],'Meaning':'Genome-derived candidate sequences; not formal references or catalytic proof.'},
  ],
  'event_versions':rows(c,"select coalesce(source_event_version,'legacy') as Version,count(*) as Count from event group by 1 order by 2 desc",['Version','Count']),
  'event_tiers':rows(c,"select coalesce(evidence_tier,'null') as Tier,count(*) as Count from event group by 1 order by 2 desc",['Tier','Count']),
  'scientific_status':rows(c,"select coalesce(evidence_grade,'Not assigned') as Evidence_grade,coalesce(review_state,'Not assigned') as Review_state,coalesce(positive_disposition,'Not assessed') as Disposition,count(*) as Count from event e join event_assessment a on a.event_id=e.event_id group by 1,2,3 order by 4 desc",['Evidence grade','Review state','Disposition','Count']),
  'taxonomy':rows(c,"select plant_status as Plant_status,count(*) as Count from source_taxonomy group by 1 order by 2 desc",['Plant status','Count']),
  'p1_coverage':rows(c,"select scientific_verdict as Verdict,count(*) as Event_count from v1_p1_event_evidence_coverage group by 1 order by 2 desc",['Verdict','Event count']),
  'candidate_queue_summary':rows(c,"select disposition as Disposition,count(*) as Count from v1_p1_candidate_evidence_queue group by 1 order by 2 desc",['Disposition','Count']),
  'claims':rows(c,"select coalesce(evidence_type,'') as Evidence_type,coalesce(claim_role,'') as Claim_role,count(*) as Count from evidence_claim group by 1,2 order by 3 desc",['Evidence type','Claim role','Count']),
  'sequence_candidates':rows(c,"select evidence_grade as Evidence_grade,import_action as Import_action,count(*) as Count from pcyp_v4_phase2_sequence_candidate group by 1,2 order by 1,2",['Evidence grade','Import action','Count']),
  'candidate_queue':rows(c,"select candidate_event_id,candidate_id,scientific_verdict,disposition,reason,next_action,pmid,reported_enzyme,reported_substrate,reported_product,substrate_smiles,product_smiles,exact_source_excerpt,source_location,original_quote_sha256,source_pdf_sha256 from v1_p1_candidate_evidence_queue order by disposition,candidate_event_id",['Candidate Event ID','Candidate ID','Scientific verdict','Disposition','Reason','Next action','PMID','Enzyme','Substrate','Product','Substrate SMILES','Product SMILES','Original PDF excerpt','Source location','Quote SHA256','PDF SHA256']),
  'dictionary':[
   {'Item':'Verified Core','Definition':'Existing strict direct-catalysis gate; not interchangeable with old Gold.'},
   {'Item':'Evidence-qualified Event','Definition':'P1 VERIFIED/PARTIAL Event with dual-SMILES assertion and literal original-PDF Claim; not automatically G6 or Core.'},
   {'Item':'Literature Association','Definition':'Literature or external database association with limited direct experimental closure.'},
   {'Item':'Candidate evidence queue','Definition':'P1 record with complete retained evidence but no Event, most often because species or identity is unresolved.'},
   {'Item':'P1 structure assertion','Definition':'Append-only master substrate/product SMILES assertion; it never overwrites a frozen Event row.'},
   {'Item':'External database evidence','Definition':'P450RDB, UniProtKB or NCBI Taxonomy corroboration; never substitutes for original experimental proof.'},
  ]
 }
 OUT.parent.mkdir(parents=True,exist_ok=True);OUT.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
 package=ROOT/'outputs/PCYPCatDB_v1_database_summary_20261122'
 package.mkdir(parents=True,exist_ok=True)
 with (package/'P1_CANDIDATE_EVIDENCE_QUEUE_292.tsv').open('w',encoding='utf-8',newline='') as f:
  writer=csv.DictWriter(f,fieldnames=list(data['candidate_queue'][0]),delimiter='\t');writer.writeheader();writer.writerows(data['candidate_queue'])
 print(OUT)
if __name__=='__main__': main()
