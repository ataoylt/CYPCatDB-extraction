"""Single authoritative v1.0 curation database. Never write into v0.9 or old bundles."""
from pathlib import Path
import sqlite3,json,csv,hashlib,datetime,collections
ROOT=Path(__file__).resolve().parents[2]; HOME=ROOT/'data/curation/publication_v1';DB=HOME/'PCYPCatDB_v1.0_working.sqlite';BASE=ROOT/'outputs/publication_validation_v09_20261101';SRC=BASE/'raw/PCYPCatDB_publication_v0.9.sqlite'
# Resolve the sole active work database through the persistent identity pointer.
if (HOME/'current.json').exists():
 pointer=json.loads((HOME/'current.json').read_text());DB=ROOT/pointer['database']

def digest(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def connect():
 c=sqlite3.connect(DB);c.row_factory=sqlite3.Row;c.execute('pragma foreign_keys=ON');return c
def initialize():
 HOME.mkdir(parents=True,exist_ok=True)
 if DB.exists():
  check=connect();row=check.execute("select value from curation_metadata where key='source_v09_sha256'").fetchone();assert row and row[0]==digest(SRC),'Existing work database source differs; refusing to reset';check.close();return
 src=sqlite3.connect(SRC.resolve().as_uri()+'?mode=ro',uri=True);c=sqlite3.connect(DB);src.backup(c);src.close();c.row_factory=sqlite3.Row
 c.executescript('''
 CREATE TABLE curation_metadata(key TEXT PRIMARY KEY,value TEXT NOT NULL);
 ALTER TABLE event ADD COLUMN is_public_candidate INTEGER NOT NULL DEFAULT 1;
 CREATE TABLE historical_event(event_id TEXT PRIMARY KEY,enzyme_id TEXT,reported_enzyme TEXT,source_organism TEXT,substrate_name TEXT,product_name TEXT,legacy_tier TEXT,pmids TEXT,disposition TEXT NOT NULL,source_file TEXT NOT NULL,source_sha256 TEXT NOT NULL);
 CREATE VIEW all_event AS SELECT event_id,enzyme_id,reported_enzyme,source_organism,substrate_name,product_name,frozen_tier AS legacy_tier,1 AS public_candidate FROM event UNION ALL SELECT event_id,enzyme_id,reported_enzyme,source_organism,substrate_name,product_name,legacy_tier,0 FROM historical_event;
 CREATE TABLE paper(paper_id TEXT PRIMARY KEY,pmid TEXT,doi TEXT,title TEXT,body_status TEXT NOT NULL DEFAULT 'NOT_LOCATED',si_status TEXT NOT NULL DEFAULT 'NOT_SYSTEMATICALLY_LOCATED',reading_status TEXT NOT NULL DEFAULT 'PENDING');
 CREATE TABLE paper_event(paper_id TEXT NOT NULL REFERENCES paper,event_id TEXT NOT NULL,PRIMARY KEY(paper_id,event_id));
 CREATE TABLE document_asset(asset_id INTEGER PRIMARY KEY,paper_id TEXT NOT NULL REFERENCES paper,kind TEXT NOT NULL,path TEXT NOT NULL,sha256 TEXT,pages INTEGER,identity_status TEXT NOT NULL,UNIQUE(paper_id,path));
 CREATE TABLE prior_review(prior_id INTEGER PRIMARY KEY,event_id TEXT NOT NULL,paper_id TEXT,origin TEXT NOT NULL,proposed_grade TEXT,prior_scope TEXT NOT NULL,payload_json TEXT NOT NULL,source_sha256 TEXT NOT NULL,UNIQUE(event_id,paper_id,origin));
 CREATE TABLE review_decision(decision_id INTEGER PRIMARY KEY,event_id TEXT NOT NULL,paper_id TEXT NOT NULL REFERENCES paper,evidence_grade TEXT CHECK(evidence_grade IN ('A','B','C','D') OR evidence_grade IS NULL),review_state TEXT NOT NULL,enzyme_identity TEXT NOT NULL,source_species TEXT NOT NULL,substrate_support TEXT NOT NULL,product_support TEXT NOT NULL,experiment_support TEXT NOT NULL,assay_system TEXT NOT NULL,locator TEXT NOT NULL,finding TEXT NOT NULL,boundary TEXT NOT NULL,reason_code TEXT,body_asset_sha256 TEXT NOT NULL,si_scope TEXT NOT NULL,graph_status TEXT NOT NULL DEFAULT 'NOT_VERIFIED',construct_status TEXT NOT NULL DEFAULT 'NOT_VERIFIED',dispute TEXT NOT NULL DEFAULT 'N',reviewer TEXT NOT NULL,human_signoff TEXT NOT NULL DEFAULT 'NOT_RECORDED',created_utc TEXT NOT NULL,supersedes INTEGER REFERENCES review_decision,decision_sha256 TEXT UNIQUE NOT NULL);
 CREATE TABLE event_assessment(event_id TEXT PRIMARY KEY,evidence_grade TEXT,review_state TEXT NOT NULL,positive_disposition TEXT NOT NULL,dispute TEXT NOT NULL DEFAULT 'N',current_decision_ids TEXT,updated_utc TEXT NOT NULL);
 CREATE TABLE source_taxonomy(event_id TEXT PRIMARY KEY,original_label TEXT,taxid TEXT,species_taxid TEXT,accepted_name TEXT,plant_status TEXT,resolution_method TEXT,provenance TEXT);
 CREATE TABLE paper_reading(reading_id INTEGER PRIMARY KEY,paper_id TEXT NOT NULL REFERENCES paper,body_pages_read TEXT NOT NULL,si_materials_read TEXT NOT NULL,figure_pages_viewed TEXT NOT NULL,coverage TEXT NOT NULL,note TEXT NOT NULL,reviewer TEXT NOT NULL,created_utc TEXT NOT NULL);
 CREATE VIEW verified_core AS SELECT e.*,a.evidence_grade,a.review_state,a.dispute FROM event e JOIN event_assessment a USING(event_id) JOIN source_taxonomy t USING(event_id) WHERE a.evidence_grade='A' AND a.positive_disposition='VERIFIED_CORE' AND a.dispute='N' AND t.plant_status='PLANT';
 CREATE VIEW functional_support AS SELECT e.*,a.evidence_grade,a.review_state FROM event e JOIN event_assessment a USING(event_id) WHERE a.evidence_grade='B' AND a.positive_disposition='FUNCTIONAL_SUPPORT';
 CREATE VIEW literature_association AS SELECT e.*,a.evidence_grade,a.review_state FROM event e JOIN event_assessment a USING(event_id) WHERE a.evidence_grade='C' AND a.positive_disposition='LITERATURE_ASSOCIATION';
 CREATE VIEW excluded_history AS SELECT event_id,'D' AS evidence_grade,'PREEXISTING_EXCLUSION' AS reason FROM historical_event UNION ALL SELECT a.event_id,a.evidence_grade,'SOURCE_ADJUDICATED_D' FROM event_assessment a JOIN event e USING(event_id) WHERE a.evidence_grade='D';
 CREATE VIEW public_verified_chemistry AS SELECT e.event_id,NULL AS verified_substrate_smiles,NULL AS verified_product_smiles,'No frozen molecular graph is exposed as independently verified without a separate graph decision' AS scope FROM verified_core e;
 CREATE VIEW paper_queue AS SELECT p.*,count(DISTINCT pe.event_id) AS event_count,sum(CASE WHEN a.review_state IN ('PENDING','PRIOR_REVIEW_REQUIRES_REASSESSMENT') THEN 1 ELSE 0 END) AS pending_events FROM paper p JOIN paper_event pe USING(paper_id) JOIN event_assessment a USING(event_id) GROUP BY p.paper_id;
 ''')
 old={r['event_id']:r for r in csv.DictReader((ROOT/'outputs/pcyp_predictor_server_20261031/data/raw/event_evidence_mapping2475.tsv').open(),delimiter='\t')};current={r[0] for r in c.execute('select event_id from event')};extra=set(old)-current;assert len(extra)==3
 source=ROOT/'outputs/pcyp_predictor_server_20261031/data/raw/event_evidence_mapping2475.tsv';h=digest(source)
 for eid in sorted(extra):
  r=old[eid];c.execute('insert into historical_event values(?,?,?,?,?,?,?,?,?,?,?)',(eid,r['enzyme_id'],r['enzyme'],r['source_organism'],r['substrate'],r['product'],r['frozen_release_tier'],r['frozen_event_pmids'],'EXCLUDED_HISTORY_PENDING_SOURCE_RECONFIRMATION',str(source.relative_to(ROOT)),h))
 now=datetime.datetime.now(datetime.timezone.utc).isoformat()
 for r in c.execute('select * from all_event').fetchall():c.execute('insert into event_assessment values(?,?,?,?,?,?,?)',(r['event_id'],'D' if not r['public_candidate'] else None,'HISTORICAL_EXCLUSION' if not r['public_candidate'] else 'PENDING','EXCLUDED_HISTORY' if not r['public_candidate'] else 'NOT_ASSESSED','N','',now))
 for r in c.execute('select * from evidence_claim').fetchall():
  pm=(r['pmid'] or '').strip();doi=(r['doi'] or '').strip().lower();pid='PMID:'+pm if pm else 'DOI:'+doi if doi else None
  if not pid:continue
  c.execute('insert or ignore into paper(paper_id,pmid,doi,title) values(?,?,?,?)',(pid,pm,doi,r['title']));c.execute('insert or ignore into paper_event values(?,?)',(pid,r['event_id']))
 for r in c.execute('select * from historical_event').fetchall():
  for pm in r['pmids'].split(';'):
   if pm:c.execute('insert or ignore into paper(paper_id,pmid) values(?,?)',('PMID:'+pm,pm));c.execute('insert or ignore into paper_event values(?,?)',('PMID:'+pm,r['event_id']))
 # Legacy taxonomy plus 4 explicitly sourced recoveries; never approximate-match unknown species names.
 for r in csv.DictReader((BASE/'data/event_taxonomy_updated.tsv').open(),delimiter='\t'):
  c.execute('insert into source_taxonomy values(?,?,?,?,?,?,?,?)',(r['event_id'],r['original_organism'],r['ncbi_taxid'],r['species_taxid'],r['accepted_name'],r['plant_status'],r['resolution_method'],'v0.9 fixed taxonomy snapshot; PMID31371503 event-specific recovery when indicated'))
 # Earlier AI judgments are migration inputs, not v1.0 acceptance decisions.
 path=BASE/'continuation/data/review_decisions.jsonl';h=digest(path)
 for line in path.read_text().splitlines():
  r=json.loads(line);g={'DIRECT_VERIFIED':'A','CONTEXT_SUPPORTED':'B','CONTRADICTED':'D','UNRESOLVED':None}[r['verdict']]
  c.execute('insert into prior_review(event_id,paper_id,origin,proposed_grade,prior_scope,payload_json,source_sha256) values(?,?,?,?,?,?,?)',(r['event_id'],'PMID:'+r['pmid'],'CORE_CONTINUATION_AI_REVIEW',g,'NAMED_CONVERSION_ONLY_NOT_V1_ACCEPTANCE',line,h));c.execute("update event_assessment set review_state='PRIOR_REVIEW_REQUIRES_REASSESSMENT' where event_id=?",(r['event_id'],))
 c.executemany('insert into curation_metadata values(?,?)',[('scope','2472 public candidates + 3 excluded historical Events; old tiers do not determine new grade'),('source_v09_sha256',digest(SRC)),('status','WORKING_NOT_FINAL_SUBMISSION_RELEASE'),('grading','A direct catalysis; B in vivo/pathway function; C literature association; D contradicted/error; NULL genuinely pending or unresolved'),('ai_boundary','Prior reviews are proposals; new source decisions may be AI-assisted; scientific disputes require human signoff; no human reviewer is invented')]);c.commit();c.close()
 (HOME/'current.json').write_text(json.dumps(dict(database=str(DB.relative_to(ROOT)),status='WORKING_NOT_FINAL_SUBMISSION_RELEASE',legacy_source_sha256=digest(SRC),scope=2475),indent=2))
def inventory():
 import pymupdf
 index=json.loads((BASE/'continuation/raw/local_pdf_index.json').read_text());c=connect()
 for p in c.execute('select * from paper').fetchall():
  paths=index.get(p['pmid'],[]);good=False
  for name in sorted(paths,key=lambda s:('annotation_evidence/papers' not in s,len(s))):
   path=ROOT/name
   if not path.exists():continue
   try:
    with path.open('rb') as f:magic=f.read(8)
    if not magic.startswith(b'%PDF'):continue
    doc=pymupdf.open(path);pages=len(doc);doc.close()
    if not pages:continue
    c.execute('insert or ignore into document_asset(paper_id,kind,path,sha256,pages,identity_status) values(?,?,?,?,?,?)',(p['paper_id'],'MAIN_PDF',str(path.relative_to(ROOT)),digest(path),pages,'FILENAME_LINK_ONLY_CONTENT_IDENTITY_PENDING'));good=True;break
   except Exception:continue
  c.execute('update paper set body_status=? where paper_id=?',('LOCAL_PDF_AVAILABLE' if good else 'NOT_LOCATED',p['paper_id']))
 c.commit();c.close()
def record(paper,eids,grade,axes,assay,locator,finding,boundary,si_scope,reason='',dispute='N',graph='NOT_VERIFIED',construct='NOT_VERIFIED'):
 assert grade in ('A','B','C','D',None)
 assert len(axes)==5
 if grade=='A':assert all(x=='SUPPORTED' for x in axes),('A requires all 5 scientific axes supported',axes)
 c=connect();pid=paper if ':' in paper else 'PMID:'+paper;p=c.execute('select * from paper where paper_id=?',(pid,)).fetchone();assert p
 asset=c.execute("select * from document_asset where paper_id=? and kind='MAIN_PDF'",(pid,)).fetchone();assert asset,'Primary body required for source decision'
 linked={r[0] for r in c.execute('select event_id from paper_event where paper_id=?',(pid,))}
 for eid in eids:
  assert eid in linked,(pid,eid)
  payload=dict(event_id=eid,paper_id=pid,evidence_grade=grade,review_state='AI_SOURCE_REVIEWED' if grade else 'SOURCE_REVIEWED_UNRESOLVED',enzyme_identity=axes[0],source_species=axes[1],substrate_support=axes[2],product_support=axes[3],experiment_support=axes[4],assay_system=assay,locator=locator,finding=finding,boundary=boundary,reason_code=reason,body_asset_sha256=asset['sha256'],si_scope=si_scope,graph_status=graph,construct_status=construct,dispute=dispute,reviewer='CODEX_AI_ASSISTED_SOURCE_REVIEW_NOT_HUMAN_SIGNATURE')
  h=hashlib.sha256(json.dumps(payload,ensure_ascii=False,sort_keys=True).encode()).hexdigest()
  if c.execute('select 1 from review_decision where decision_sha256=?',(h,)).fetchone():continue
  prev=c.execute('select decision_id from review_decision where event_id=? and paper_id=? order by decision_id desc limit 1',(eid,pid)).fetchone();payload.update(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),supersedes=prev[0] if prev else None,decision_sha256=h)
  c.execute('insert into review_decision('+','.join(payload)+') values('+','.join('?' for _ in payload)+')',list(payload.values()))
 c.execute("update document_asset set identity_status='SOURCE_CONTENT_READ_FOR_LINKED_EVENT_DECISIONS' where paper_id=? and kind='MAIN_PDF' and sha256=?",(pid,asset['sha256']))
 c.commit();aggregate(c);c.commit();c.close()
def aggregate(c):
 for e in c.execute('select event_id from event').fetchall():
  rows=c.execute('select * from review_decision d where event_id=? and decision_id=(select max(z.decision_id) from review_decision z where z.event_id=d.event_id and z.paper_id=d.paper_id)',(e[0],)).fetchall()
  if not rows:continue
  gs={r['evidence_grade'] for r in rows};conflict='A' in gs and 'D' in gs;dispute=conflict or any(r['dispute']=='Y' for r in rows)
  g=None if dispute else next((k for k in ('D','A','B','C') if k in gs),None)
  state='HUMAN_ADJUDICATION_REQUIRED' if dispute else 'AI_SOURCE_REVIEWED' if g else 'SOURCE_REVIEWED_UNRESOLVED'
  disposition='EXCLUDED_HISTORY' if g=='D' else 'HOLD_FOR_HUMAN' if dispute else {'A':'VERIFIED_CORE','B':'FUNCTIONAL_SUPPORT','C':'LITERATURE_ASSOCIATION',None:'UNRESOLVED'}[g]
  previous=c.execute('select * from event_assessment where event_id=?',(e[0],)).fetchone()
  after=dict(previous);after.update(evidence_grade=g,review_state=state,positive_disposition=disposition,dispute='Y' if dispute else 'N',current_decision_ids=';'.join(str(r['decision_id']) for r in rows))
  if all(after[k]==previous[k] for k in after):continue
  after['updated_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat()
  c.execute('CREATE TABLE IF NOT EXISTS assessment_transition(transition_id INTEGER PRIMARY KEY,event_id TEXT NOT NULL,before_json TEXT NOT NULL,after_json TEXT NOT NULL,before_sha256 TEXT NOT NULL,after_sha256 TEXT NOT NULL,source_decision_ids TEXT NOT NULL,created_utc TEXT NOT NULL)')
  before_json=json.dumps(dict(previous),ensure_ascii=False,sort_keys=True);after_json=json.dumps(after,ensure_ascii=False,sort_keys=True)
  c.execute('insert into assessment_transition(event_id,before_json,after_json,before_sha256,after_sha256,source_decision_ids,created_utc) values(?,?,?,?,?,?,?)',(e[0],before_json,after_json,hashlib.sha256(before_json.encode()).hexdigest(),hashlib.sha256(after_json.encode()).hexdigest(),after['current_decision_ids'],after['updated_utc']))
  c.execute('update event_assessment set evidence_grade=?,review_state=?,positive_disposition=?,dispute=?,current_decision_ids=?,updated_utc=? where event_id=?',(g,state,disposition,after['dispute'],after['current_decision_ids'],after['updated_utc'],e[0]))
def reading(pm,pages,si,figures,note):
 c=connect();pid=pm if ':' in pm else 'PMID:'+pm
 c.execute('insert into paper_reading(paper_id,body_pages_read,si_materials_read,figure_pages_viewed,coverage,note,reviewer,created_utc) values(?,?,?,?,?,?,?,?)',(pid,pages,si,figures,'EVENT_RELEVANT_SOURCE_PASS_NOT_BLANKET_FULL_ACCEPTANCE',note,'CODEX_AI_ASSISTED',datetime.datetime.now(datetime.timezone.utc).isoformat()));c.execute("update paper set reading_status='EVENT_RELEVANT_SOURCE_PASS' where paper_id=?",(pid,));c.commit();c.close()
def status():
 c=connect();s=dict(database=str(DB),public_candidates=c.execute('select count(*) from event').fetchone()[0],historical_events=c.execute('select count(*) from historical_event').fetchone()[0],original_public_literature_identifiers=866,literature_identifiers_including_discovered_primaries=c.execute('select count(distinct pe.paper_id) from paper_event pe join event e using(event_id)').fetchone()[0],local_pdfs_public=c.execute("select count(distinct p.paper_id) from paper p join paper_event pe using(paper_id) join event e using(event_id) where p.body_status='LOCAL_PDF_AVAILABLE'").fetchone()[0],reviewed_current_events=c.execute('select count(distinct event_id) from review_decision').fetchone()[0],grade_counts={str(r[0]):r[1] for r in c.execute('select evidence_grade,count(*) from event_assessment join event using(event_id) group by 1')},verified_plant_core=c.execute('select count(*) from verified_core').fetchone()[0],historical_exclusions=c.execute('select count(*) from excluded_history').fetchone()[0],source_decisions=c.execute('select count(*) from review_decision').fetchone()[0],prior_reviews_not_automatically_accepted=c.execute('select count(*) from prior_review').fetchone()[0]);print(json.dumps(s,ensure_ascii=False,indent=2));c.close();return s
if __name__=='__main__':
 import sys
 cmd=sys.argv[1] if len(sys.argv)>1 else 'status'
 if cmd=='init':initialize();inventory()
 status()
