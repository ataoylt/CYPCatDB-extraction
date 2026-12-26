"""Apply only paper-linked, plant-scoped UniProtKB/NCBI P1 candidates.

This deliberately narrow writer admits no record merely because an external
database has a similar name.  Each row must have: a literal local-PDF excerpt,
dual SMILES in the P1 master route, a single NCBI plant taxon, and a UniProtKB
reference list containing that same PMID.  It creates evidence-limited Event
and Claim rows only; it never sets Gold, G6, verified-core, or human verdict.
"""
from __future__ import annotations

import csv, hashlib, json, os, shutil, sqlite3
from datetime import datetime, timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
CURRENT=ROOT/'data/curation/publication_v1/current.json'
LINK=ROOT/'outputs/p1_crossdb_species_resolution_20261122/P1_UNIPROT_NCBI_PUBMED_LINKAGE.tsv'
RECEIPT=ROOT/'outputs/p1_crossdb_species_resolution_20261122/P1_UNIPROT_NCBI_SQLITE_APPLIER_RECEIPT.json'

def digest(p:Path)->str:
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def ident(prefix:str,*parts:str)->str:
 return prefix+hashlib.sha256('|'.join(parts).encode()).hexdigest()[:16]
def main():
 pointer=json.loads(CURRENT.read_text()); dbp=ROOT/pointer['database']; before=digest(dbp)
 if before!=pointer['sha256']: raise RuntimeError('active-pointer hash mismatch')
 candidates=[r for r in csv.DictReader(LINK.open(encoding='utf-8'),delimiter='\t')
             if r['proposed_route']=='EXTERNAL_CORROBORATION_CANDIDATE_FOR_EVIDENCE_LIMITED_EVENT']
 if len(candidates)!=2: raise RuntimeError(f'expected exactly 2 strict candidates, got {len(candidates)}')
 backup=dbp.with_suffix('.before_uniprot_ncbi_external.sqlite')
 if not backup.exists(): shutil.copy2(dbp,backup)
 now=datetime.now(timezone.utc).isoformat(); applied=[]
 db=sqlite3.connect(dbp); db.execute('PRAGMA foreign_keys=ON'); db.execute('BEGIN IMMEDIATE')
 try:
  for cand in candidates:
   eid=cand['event_id']; raw=db.execute('select route_json from p1_source_review_current where event_id=?',(eid,)).fetchone()
   if raw is None: raise RuntimeError(f'missing current P1 route {eid}')
   route=json.loads(raw[0]); review=route['review']
   if db.execute('select 1 from event where event_id=?',(eid,)).fetchone(): raise RuntimeError(f'Event already exists {eid}')
   if route['source_excerpt_status']=='NO_REPLAYABLE_EXCERPT' or not route.get('substrate_smiles') or not route.get('product_smiles'):
    raise RuntimeError(f'primary quote or dual SMILES missing {eid}')
   if route['pmid']!=cand['pmid'] or route['enzyme']!=cand['enzyme']: raise RuntimeError(f'linkage mismatch {eid}')
   species=cand['uniprot_organism'].split(' (')[0]; enzid=ident('ENZ_UNIPROT_NCBI_',route['enzyme'],species)
   if not db.execute('select 1 from enzyme where enzyme_id=?',(enzid,)).fetchone():
    db.execute('''insert into enzyme(enzyme_id,enzyme_name,organism,sequence_identity_status,sequence_candidate_present,sequence_candidate_accession,sequence_candidate_grade,formal_reference_admitted,formal_reference_accession,formal_reference_grade,exact_construct_verified_on_formal_reference,public_event_count,core_event_count,source_identity_version) values(?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
     (enzid,route['enzyme'],species,'UNIPROT_SAME_PMID_EXTERNAL_CORROBORATION','Y',cand['uniprot_accession'],'EXTERNAL_DATABASE','N','','','N',0,0,'v1.0_P1_UNIPROT_NCBI_EXTERNAL'))
   db.execute('update enzyme set public_event_count=public_event_count+1 where enzyme_id=?',(enzid,))
   db.execute('''insert into event(event_id,enzyme_id,reported_enzyme,source_organism,substrate_name,product_name,reaction_type,assay_system,release_collection,frozen_tier,frozen_evidence_status,evidence_tier,experimental_support_g6,claim_support_g2,reported_substrate_status,reported_product_status,substrate_smiles,product_smiles,structure_released,chemical_status_frozen,structure_release_rule,frozen_product_structure_status,claim_count,source_event_version,is_public_candidate) values(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
    (eid,enzid,route['enzyme'],species,route['substrate'],route['product'],'','', 'EXTENDED',None,None,'P1_PRIMARY_UNIPROT_NCBI_EXTERNAL','false','false','REPORTED','REPORTED',route['substrate_smiles'],route['product_smiles'],'Y',None,'P1_MASTER_DUAL_SMILES',None,2,'v1.0_P1_UNIPROT_NCBI_EXTERNAL',1))
   grade=None if cand['scientific_verdict']=='VERIFIED' else 'C'
   db.execute('insert into event_assessment values(?,?,?,?,?,?,?)',(eid,grade,'P1_SOURCE_PENDING_G6' if grade is None else 'P1_EVIDENCE_QUALIFIED_EXTERNAL_ASSOCIATION','NOT_ASSESSED' if grade is None else 'LITERATURE_ASSOCIATION','N','',now))
   db.execute('insert into source_taxonomy(event_id,original_label,taxid,species_taxid,accepted_name,plant_status,resolution_method,provenance) values(?,?,?,?,?,?,?,?)',
    (eid,cand['uniprot_organism'],'',None,species,'PLANT','UNIPROTKB_SAME_PMID_PLUS_NCBI_TAXONOMY',f"UniProtKB:{cand['uniprot_accession']}; NCBI:{cand['ncbi_division']}; PMID:{cand['pmid']}"))
   paper='UNIPROT_NCBI:'+eid
   db.execute('insert into paper(paper_id,pmid,doi,title,body_status,si_status,reading_status) values(?,?,?,?,?,?,?)',(paper,route['pmid'],'','P1 original PDF plus UniProtKB/NCBI corroboration','P1_ORIGINAL_PDF','NOT_SYSTEMATICALLY_LOCATED','AI_SOURCE_REVIEWED'))
   db.execute('insert into paper_event values(?,?)',(paper,eid))
   decision={'event_id':eid,'uniprot':cand['uniprot_accession'],'ncbi_division':cand['ncbi_division'],'pmid':cand['pmid']}
   db.execute('''insert into review_decision(event_id,paper_id,evidence_grade,review_state,enzyme_identity,source_species,substrate_support,product_support,experiment_support,assay_system,locator,finding,boundary,reason_code,body_asset_sha256,si_scope,graph_status,construct_status,dispute,reviewer,human_signoff,created_utc,supersedes,decision_sha256) values(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
    (eid,paper,grade,'P1_SOURCE_PENDING_G6' if grade is None else 'P1_EVIDENCE_QUALIFIED_EXTERNAL_ASSOCIATION','P1_LITERAL_PDF_EXCERPT','UNIPROTKB_SAME_PMID_NCBI_PLANT','P1_MASTER_DUAL_SMILES','P1_MASTER_DUAL_SMILES','P1_SOURCE_REVIEWED','NOT_INDEPENDENTLY_VERIFIED',review['locator'],review['basis'],'External identifiers corroborate source organism only; no G6/Gold/verified-core assertion.','P1_UNIPROT_NCBI_SAME_PMID',route['quote_pdf_sha256'],'NOT_SYSTEMATICALLY_REVIEWED','NOT_VERIFIED','NOT_VERIFIED','N','CODEX_AI_ASSISTED_P1_EXTERNAL_IMPORT','NOT_RECORDED',now,None,hashlib.sha256(json.dumps(decision,sort_keys=True).encode()).hexdigest()))
   for kind,role,title,span,location in [
     ('ORIGINAL_PDF','PRIMARY_DIRECT_CANDIDATE_PENDING_G6' if grade is None else 'PRIMARY_PARTIAL_CONTEXT','P1 original source excerpt',route['source_excerpt'],f"PDF p.{route['source_excerpt_pages'][0]}; SHA256 {route['quote_pdf_sha256']}; {review['locator']}"),
     ('EXTERNAL_UNIPROT_NCBI','EXTERNAL_DB_CORROBORATION_NOT_DIRECT_PROOF','UniProtKB/NCBI Taxonomy external corroboration',f"UniProtKB {cand['uniprot_accession']} cites PMID {cand['pmid']}; NCBI division {cand['ncbi_division']}",f"UniProtKB:{cand['uniprot_accession']}; NCBI Taxonomy; same PMID"),
   ]:
    cid=ident('PCYP_P1_UNC_',eid,kind)
    db.execute('''insert into evidence_claim(claim_id,event_id,pmid,doi,title,evidence_type,claim_role,legacy_table,legacy_row_id,reported_enzyme,reported_substrate,reported_product,v02_span_source,v02_source_location,v02_repair_status) values(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
     (cid,eid,route['pmid'],'',title,'ORIGINAL_PDF_EXACT_QUOTE' if kind=='ORIGINAL_PDF' else 'EXTERNAL_DATABASE_SAME_PMID_TAXON_CORROBORATION',role,'P1_1907' if kind=='ORIGINAL_PDF' else 'UniProtKB_NCBI',route['candidate_id'] if kind=='ORIGINAL_PDF' else cand['uniprot_accession'],route['enzyme'],route['substrate'],route['product'],span,location,'EXTERNAL_CORROBORATION_NOT_DIRECT_PROOF' if kind!='ORIGINAL_PDF' else cand['scientific_verdict']))
    db.execute('insert into p1_formal_claim_binding values(?,?,?,?,?,?,?)',(cid,eid,hashlib.sha256(raw[0].encode()).hexdigest(),kind,cand['uniprot_accession'] if kind!='ORIGINAL_PDF' else None,route['source_excerpt_sha256'] if kind=='ORIGINAL_PDF' else None,now))
   applied.append(eid)
  if db.execute('pragma foreign_key_check').fetchone(): raise RuntimeError('foreign key violation')
  if db.execute('pragma integrity_check').fetchone()[0]!='ok': raise RuntimeError('integrity failure')
  db.commit()
 except Exception:
  db.rollback(); raise
 finally: db.close()
 after=digest(dbp); pointer['previous_sha256']=before;pointer['sha256']=after;pointer['last_operation']='P1_UNIPROT_NCBI_SAME_PMID_EXTERNAL_SYNC'
 CURRENT.write_text(json.dumps(pointer,ensure_ascii=False,indent=2)+'\n')
 RECEIPT.write_text(json.dumps({'applied_event_ids':applied,'events_added':len(applied),'claims_added':len(applied)*2,'before_sha256':before,'after_sha256':after,'backup':str(backup),'integrity_check':'ok','foreign_key_violations':0,'rule':'No Gold/G6/verified-core/human-verdict write.'},ensure_ascii=False,indent=2)+'\n')
 print(RECEIPT)
if __name__=='__main__': main()
