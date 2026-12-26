"""Write reviewed P1 original excerpts and exact external support to v1.0.

All routes are staged, including quotes not replayed and species mismatches.
Formal original Claims require exact local-PDF replay. External corroboration
requires exact PMID/enzyme/directed pair plus plant species agreement for an
existing Event. Missing Events with a unique exact P450RDB match enter only as
grade C or pending G6, never as Verified Core. Human verdicts are untouched.
"""
import datetime as dt
import hashlib
import json
import os
import re
import sqlite3
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
CURRENT=ROOT/'data/curation/publication_v1/current.json'
ROUTES=ROOT/'work/P1_evidence_review_20261118/P1_FORMAL_SOURCE_ROUTES.jsonl'
SUMMARY=ROOT/'work/P1_evidence_review_20261118/P1_FORMAL_SOURCE_ROUTES_SUMMARY.json'
RECEIPT=ROOT/'work/P1_evidence_review_20261118/P1_FORMAL_SYNC_RECEIPT.json'
P450RDB_CSV=Path('/Users/yangliantao/Desktop/p450rdb/1. Reactions.csv')

def file_sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def canon(v):return json.dumps(v,ensure_ascii=False,sort_keys=True,separators=(',',':'))
def hashv(v):return hashlib.sha256(canon(v).encode()).hexdigest()
def binomial(s):return ' '.join(re.findall(r'[A-Za-z]+',s or '')[:2])
def old_snapshot(db,t):
 limit=db.execute(f'SELECT COALESCE(MAX(rowid),0) FROM {t}').fetchone()[0];h=hashlib.sha256()
 for row in db.execute(f'SELECT * FROM {t} WHERE rowid<=? ORDER BY rowid',(limit,)):
  h.update(json.dumps(list(row),ensure_ascii=False,separators=(',',':')).encode()+b'\n')
 return limit,h.hexdigest()
def verify_old(db,t,snap):
 limit,want=snap;h=hashlib.sha256()
 for row in db.execute(f'SELECT * FROM {t} WHERE rowid<=? ORDER BY rowid',(limit,)):
  h.update(json.dumps(list(row),ensure_ascii=False,separators=(',',':')).encode()+b'\n')
 if h.hexdigest()!=want:raise RuntimeError(f'frozen rows changed: {t}')
def filtered_digest(db,table,where):
 h=hashlib.sha256()
 for row in db.execute(f'SELECT * FROM {table} WHERE {where} ORDER BY rowid'):
  h.update(json.dumps(list(row),ensure_ascii=False,separators=(',',':')).encode()+b'\n')
 return h.hexdigest()
def schema(db):
 db.execute('''CREATE TABLE IF NOT EXISTS p1_source_review_import (
   route_sha256 TEXT PRIMARY KEY,event_id TEXT NOT NULL,candidate_id TEXT NOT NULL,
   pmid TEXT NOT NULL,scientific_verdict TEXT NOT NULL,quote_replay_status TEXT NOT NULL,
   quote_sha256 TEXT NOT NULL,pdf_sha256 TEXT NOT NULL,external_support_status TEXT NOT NULL,
   review_origin TEXT NOT NULL,route_json TEXT NOT NULL,source_routes_file_sha256 TEXT NOT NULL,
   human_verdict TEXT NOT NULL CHECK(human_verdict=''),imported_utc TEXT NOT NULL)''')
 db.execute('CREATE INDEX IF NOT EXISTS p1_source_review_event_idx ON p1_source_review_import(event_id)')
 db.execute('''CREATE VIEW IF NOT EXISTS p1_source_review_current AS
   SELECT r.* FROM p1_source_review_import r
   WHERE r.rowid=(SELECT MAX(x.rowid) FROM p1_source_review_import x WHERE x.event_id=r.event_id)''')
 db.execute('''CREATE TABLE IF NOT EXISTS p1_formal_claim_binding (
   claim_id TEXT PRIMARY KEY REFERENCES evidence_claim(claim_id),event_id TEXT NOT NULL REFERENCES event(event_id),
   route_sha256 TEXT NOT NULL REFERENCES p1_source_review_import(route_sha256),
   claim_kind TEXT NOT NULL,external_source_row_id TEXT,original_quote_sha256 TEXT,
   created_utc TEXT NOT NULL)''')
 db.execute('''CREATE TABLE IF NOT EXISTS p1_new_event_link (
   event_id TEXT PRIMARY KEY REFERENCES event(event_id),p450rdb_source_row_id TEXT NOT NULL,
   source_species_basis TEXT NOT NULL,route_sha256 TEXT NOT NULL,created_utc TEXT NOT NULL)''')
 db.execute('''CREATE TABLE IF NOT EXISTS p1_external_source_snapshot (
   source_row_id TEXT PRIMARY KEY,source_csv_sha256 TEXT NOT NULL,
   raw_row_sha256 TEXT NOT NULL,raw_row_json TEXT NOT NULL,created_utc TEXT NOT NULL)''')

def main():
 summary=json.loads(SUMMARY.read_text())
 if file_sha(ROUTES)!=summary['routes_sha256']:raise RuntimeError('P1 route file changed')
 routes=[json.loads(line) for line in ROUTES.read_text().splitlines() if line.strip()]
 assert len(routes)==summary['reviewed_events']
 if file_sha(P450RDB_CSV)!=summary['p450rdb_csv_sha256']:
  raise RuntimeError('P450RDB CSV changed from matched source')
 with P450RDB_CSV.open(encoding='latin-1',newline='') as f:
  external_rows=list(__import__('csv').DictReader(f))
 pointer=json.loads(CURRENT.read_text());path=ROOT/pointer['database'];before=file_sha(path)
 if before!=pointer['sha256']:raise RuntimeError('Activity pointer hash mismatch; retry after writer checkpoint')
 db=sqlite3.connect(path,timeout=20);db.execute('PRAGMA foreign_keys=ON');db.execute('PRAGMA busy_timeout=20000')
 frozen={t:old_snapshot(db,t) for t in ('evidence_claim','review_decision','paper','paper_event')}
 old_events=filtered_digest(db,'event',"COALESCE(source_event_version,'')!='v1.0_P1_EXTERNAL_CORRESPONDENCE'")
 old_enzymes=filtered_digest(db,'enzyme',"COALESCE(source_identity_version,'')!='v1.0_P1_EXTERNAL_CORRESPONDENCE'")
 now=dt.datetime.now(dt.timezone.utc).isoformat()
 counts=dict(staged=0,new_events=0,original_claims=0,external_claims=0,
             species_mismatch_hold=0,missing_event_unlinked_hold=0)
 try:
  db.execute('BEGIN IMMEDIATE');schema(db)
  for route in routes:
   eid=route['event_id'];review=route['review'];verdict=review['verdict']
   route_json=canon(route);route_sha=hashlib.sha256(route_json.encode()).hexdigest()
   if not db.execute('SELECT 1 FROM p1_source_review_import WHERE route_sha256=?',(route_sha,)).fetchone():
    db.execute('''INSERT INTO p1_source_review_import VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
      (route_sha,eid,route['candidate_id'],route['pmid'],verdict,route['quote_replay_status'],
       route['primary_quote_sha256'],route['quote_pdf_sha256'],route['external_support_status'],
       review['review_origin'],route_json,summary['routes_sha256'],'',now))
    counts['staged']+=1
   existing=db.execute('SELECT event_id FROM event WHERE event_id=?',(eid,)).fetchone()
   external=route['external_p450rdb_match']
   status=route['external_support_status']
   if status=='SPECIES_MISMATCH_HOLD':counts['species_mismatch_hold']+=1
   if not existing:
    if not external or status!='EVENT_SPECIES_UNKNOWN_HOLD' or verdict in {'NEGATIVE','MISATTRIBUTED','UNRESOLVED'}:
     counts['missing_event_unlinked_hold']+=1
     continue
    species=binomial(external['source_species'])
    enz_id='ENZ_P1_'+hashlib.sha256((route['enzyme']+'|'+species).encode()).hexdigest()[:16]
    if not db.execute('SELECT 1 FROM enzyme WHERE enzyme_id=?',(enz_id,)).fetchone():
     db.execute('''INSERT INTO enzyme
       (enzyme_id,enzyme_name,organism,sequence_identity_status,sequence_candidate_present,
        sequence_candidate_accession,sequence_candidate_grade,formal_reference_admitted,
        formal_reference_accession,formal_reference_grade,exact_construct_verified_on_formal_reference,
        public_event_count,core_event_count,source_identity_version)
       VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
       (enz_id,route['enzyme'],species,'P450RDB_REPORTED_NOT_PRIMARY_VERIFIED','N','','NONE','N','','','N',0,0,'v1.0_P1_EXTERNAL_CORRESPONDENCE'))
    grade=None if verdict=='VERIFIED' else 'C'
    review_state='P1_SOURCE_PENDING_G6' if grade is None else 'P1_EVIDENCE_QUALIFIED_EXTERNAL_ASSOCIATION'
    disposition='NOT_ASSESSED' if grade is None else 'LITERATURE_ASSOCIATION'
    db.execute('''INSERT INTO event
      (event_id,enzyme_id,reported_enzyme,source_organism,substrate_name,product_name,reaction_type,
       assay_system,release_collection,frozen_tier,frozen_evidence_status,evidence_tier,
       experimental_support_g6,claim_support_g2,reported_substrate_status,reported_product_status,
       substrate_smiles,product_smiles,structure_released,chemical_status_frozen,structure_release_rule,
       frozen_product_structure_status,claim_count,source_event_version,is_public_candidate)
      VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
      (eid,enz_id,route['enzyme'],species,route['substrate'],route['product'],None,None,'EXTENDED',
       None,None,'P1_PRIMARY_AND_P450RDB_EXTERNAL','false','false','REPORTED','REPORTED',
       None,None,'N',None,'NOT_INDEPENDENTLY_VERIFIED',None,0,'v1.0_P1_EXTERNAL_CORRESPONDENCE',1))
    db.execute('UPDATE enzyme SET public_event_count=public_event_count+1 WHERE enzyme_id=?',(enz_id,))
    db.execute('''INSERT INTO event_assessment
      (event_id,evidence_grade,review_state,positive_disposition,dispute,current_decision_ids,updated_utc)
      VALUES (?,?,?,?,?,?,?)''',(eid,grade,review_state,disposition,'N','',now))
    db.execute('''INSERT INTO source_taxonomy
      (event_id,original_label,taxid,species_taxid,accepted_name,plant_status,resolution_method,provenance)
      VALUES (?,?,?,?,?,?,?,?)''',
      (eid,external['source_species'],'',None,species,'PLANT',
       'P450RDB_EXTERNAL_SPECIES_REQUIRES_PRIMARY_CONFIRMATION',external['source_id']))
    paper_id='EXTERNAL:P1:'+eid
    db.execute('''INSERT INTO paper(paper_id,pmid,doi,title,body_status,si_status,reading_status)
      VALUES (?,?,?,?,?,?,?)''',(paper_id,route['pmid'],'','P1 source context and P450RDB '+external['source_id'],
       'P1_ORIGINAL_PDF_AND_EXTERNAL_DB','NOT_SYSTEMATICALLY_LOCATED','AI_SOURCE_REVIEWED'))
    db.execute('INSERT INTO paper_event(paper_id,event_id) VALUES (?,?)',(paper_id,eid))
    decision=dict(event_id=eid,source_row=external['source_id'],grade=grade,route_sha256=route_sha)
    db.execute('''INSERT INTO review_decision
      (event_id,paper_id,evidence_grade,review_state,enzyme_identity,source_species,substrate_support,
       product_support,experiment_support,assay_system,locator,finding,boundary,reason_code,
       body_asset_sha256,si_scope,graph_status,construct_status,dispute,reviewer,human_signoff,
       created_utc,supersedes,decision_sha256)
      VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
      (eid,paper_id,grade,review_state,'P1_AI_REVIEWED','P450RDB_EXTERNAL_REPORTED',
       'P1_REPORTED','P1_REPORTED','PENDING_G6' if grade is None else 'NOT_PRIMARY_CLOSED',
       'NOT_INDEPENDENTLY_VERIFIED',review['locator'],review['basis'],
       'External source species is provisional; no human row signature or Verified Core admission.',
       'P1_EXTERNAL_CORRESPONDENCE',route['quote_pdf_sha256'] or summary['p450rdb_csv_sha256'],
       'NOT_SYSTEMATICALLY_REVIEWED','NOT_VERIFIED','NOT_VERIFIED','N',
       'CODEX_AI_ASSISTED_P1_SOURCE_IMPORT','NOT_RECORDED',now,None,hashv(decision)))
    decision_id=db.execute('SELECT last_insert_rowid()').fetchone()[0]
    db.execute('UPDATE event_assessment SET current_decision_ids=? WHERE event_id=?',(str(decision_id),eid))
    db.execute('INSERT INTO p1_new_event_link VALUES (?,?,?,?,?)',
      (eid,external['source_id'],'P450RDB_EXTERNAL_SAME_PMID_ENZYME_DIRECTED_PAIR',route_sha,now))
    counts['new_events']+=1
   # Exact source excerpt is a formal Claim only after literal local-PDF replay.
   if route['source_excerpt_status']!='NO_REPLAYABLE_EXCERPT':
    claim='PCYP_P1_SRC_'+hashlib.sha256((eid+'|'+route['source_excerpt_sha256']).encode()).hexdigest()[:16]
    if not db.execute('SELECT 1 FROM evidence_claim WHERE claim_id=?',(claim,)).fetchone():
     role={'VERIFIED':'PRIMARY_DIRECT_CANDIDATE_PENDING_G6','PARTIAL':'PRIMARY_PARTIAL_CONTEXT',
           'SECONDARY':'PRIMARY_SECONDARY_CONTEXT','NEGATIVE':'PRIMARY_NEGATIVE_RESULT',
           'MISATTRIBUTED':'PRIMARY_MISATTRIBUTION','UNRESOLVED':'PRIMARY_UNRESOLVED_CONTEXT'}[verdict]
     db.execute('''INSERT INTO evidence_claim
       (claim_id,event_id,pmid,doi,title,evidence_type,claim_role,legacy_table,legacy_row_id,
        reported_enzyme,reported_substrate,reported_product,v02_span_source,v02_source_location,v02_repair_status)
       VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
       (claim,eid,route['pmid'],'','P1 original source excerpt','ORIGINAL_PDF_EXACT_QUOTE',role,
        'P1_1907',route['candidate_id'],route['enzyme'],route['substrate'],route['product'],
        route['source_excerpt'],f"PDF p.{route['source_excerpt_pages'][0]}; SHA256 {route['quote_pdf_sha256']}; {review['locator']}",
        verdict+'; '+review['limitation']))
     db.execute('INSERT INTO p1_formal_claim_binding VALUES (?,?,?,?,?,?,?)',
       (claim,eid,route_sha,'ORIGINAL_PDF',None,route['source_excerpt_sha256'],now))
     counts['original_claims']+=1
   # Only unique exact plant matches with matching species, or a newly sourced Event, corroborate.
   external_eligible=external and (status=='UNIQUE_EXACT_PLANT_AND_SPECIES_MATCH' or
                                    db.execute('SELECT 1 FROM p1_new_event_link WHERE event_id=?',(eid,)).fetchone())
   if external_eligible:
    source_number=int(external['source_id'].split(':')[1])
    original_external=external_rows[source_number-1]
    raw_json=canon(original_external)
    raw_sha=hashlib.sha256(json.dumps(original_external,ensure_ascii=False,sort_keys=True).encode()).hexdigest()
    if raw_sha!=external['source_row_sha256']:
     raise RuntimeError(f'P450RDB external row hash mismatch: {external["source_id"]}')
    stored=db.execute('SELECT raw_row_sha256,source_csv_sha256 FROM p1_external_source_snapshot WHERE source_row_id=?',(external['source_id'],)).fetchone()
    if stored and stored!=(raw_sha,summary['p450rdb_csv_sha256']):
     raise RuntimeError(f'P450RDB external snapshot changed: {external["source_id"]}')
    if not stored:
     db.execute('INSERT INTO p1_external_source_snapshot VALUES (?,?,?,?,?)',
       (external['source_id'],summary['p450rdb_csv_sha256'],raw_sha,raw_json,now))
    claim='PCYP_P1_EXT_'+hashlib.sha256((eid+'|'+external['source_id']).encode()).hexdigest()[:16]
    if not db.execute('SELECT 1 FROM evidence_claim WHERE claim_id=?',(claim,)).fetchone():
     role='EXTERNAL_DB_CONFLICTED_LISTING' if verdict in {'NEGATIVE','MISATTRIBUTED'} else 'EXTERNAL_DB_CORROBORATION_NOT_DIRECT_PROOF'
     db.execute('''INSERT INTO evidence_claim
       (claim_id,event_id,pmid,doi,title,evidence_type,claim_role,legacy_table,legacy_row_id,
        reported_enzyme,reported_substrate,reported_product,v02_span_source,v02_source_location,v02_repair_status)
       VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',
       (claim,eid,route['pmid'],'','P450RDB external reaction listing',
        'EXTERNAL_DATABASE_EXACT_PMID_ENZYME_DIRECTED_PAIR',role,'P450RDB',external['source_id'],
        route['enzyme'],route['substrate'],route['product'],'P450RDB_EXTERNAL_DATABASE_ROW',
        f"{external['source_id']}; CSV SHA256 {summary['p450rdb_csv_sha256']}; {external['match_basis']}",
        'External database corroboration only; primary experiment not inferred from this listing.'))
     db.execute('INSERT INTO p1_formal_claim_binding VALUES (?,?,?,?,?,?,?)',
       (claim,eid,route_sha,'EXTERNAL_P450RDB',external['source_id'],None,now))
     counts['external_claims']+=1
  db.execute('''UPDATE event SET claim_count=(SELECT COUNT(*) FROM evidence_claim c WHERE c.event_id=event.event_id)
                WHERE source_event_version='v1.0_P1_EXTERNAL_CORRESPONDENCE' ''')
  for t,s in frozen.items():verify_old(db,t,s)
  if filtered_digest(db,'event',"COALESCE(source_event_version,'')!='v1.0_P1_EXTERNAL_CORRESPONDENCE'")!=old_events:
   raise RuntimeError('Frozen prior Event rows changed')
  if filtered_digest(db,'enzyme',"COALESCE(source_identity_version,'')!='v1.0_P1_EXTERNAL_CORRESPONDENCE'")!=old_enzymes:
   raise RuntimeError('Frozen prior Enzyme rows changed')
  if db.execute('PRAGMA foreign_key_check').fetchone():raise RuntimeError('Foreign key violation')
  db.commit();integrity=db.execute('PRAGMA integrity_check').fetchone()[0]
  if integrity!='ok':raise RuntimeError(integrity)
 except Exception:
  db.rollback();raise
 finally:db.close()
 after=file_sha(path);pointer['sha256']=after;pointer['last_operation']='P1_SOURCE_AND_EXTERNAL_EVIDENCE_FORMAL_SYNC'
 tmp=CURRENT.with_suffix('.json.tmp');tmp.write_text(json.dumps(pointer,ensure_ascii=False,indent=2)+'\n');os.replace(tmp,CURRENT)
 receipt=dict(counts,route_file_sha256=summary['routes_sha256'],db_before_sha256=before,
              db_after_sha256=after,frozen_old_rows_unchanged=True,foreign_key_violations=0,
              integrity_check=integrity,utc=now)
 tmp=RECEIPT.with_suffix('.json.tmp');tmp.write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n');os.replace(tmp,RECEIPT)
 print(json.dumps(receipt,ensure_ascii=False))

if __name__=='__main__':main()
