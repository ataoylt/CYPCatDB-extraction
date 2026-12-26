from pathlib import Path
import sqlite3,json,hashlib,datetime,collections,openpyxl
ROOT=Path(__file__).resolve().parents[2];folder=ROOT/'data/curation/publication_v1';db=ROOT/json.loads((folder/'current.json').read_text())['database'];source=Path('/Users/yangliantao/Downloads/PCYPCatDB_888全量数据整理工作簿_20261103.xlsx')
with source.open('rb') as f:source_sha=hashlib.file_digest(f,'sha256').hexdigest()
w=openpyxl.load_workbook(source,read_only=True,data_only=True);it=w['人工ID映射'].values;headers=next(it);rows=[dict(zip(headers,r)) for r in it]
c=sqlite3.connect(db);c.row_factory=sqlite3.Row
protected={t:[tuple(r) for r in c.execute('select * from '+t)] for t in ['event','evidence_claim','enzyme','formal_reference_sequence','genome_event_link','review_decision']}
c.executescript('''CREATE TABLE IF NOT EXISTS human_fact_review(review_id TEXT PRIMARY KEY,workbook_row INTEGER,source_path TEXT,source_sha256 TEXT,document_key TEXT,original_fact_id TEXT,mapped_fact_id TEXT,verdict TEXT,issue TEXT,mapping_status TEXT,reviewer TEXT,authorization TEXT,raw_row_json TEXT);CREATE TABLE IF NOT EXISTS scientific_change_history(change_id INTEGER PRIMARY KEY,review_id TEXT REFERENCES human_fact_review,table_name TEXT,record_id TEXT,field_name TEXT,before_value TEXT,after_value TEXT,evidence_basis TEXT,source_sha256 TEXT,before_sha256 TEXT,after_sha256 TEXT,applied_utc TEXT);CREATE VIEW IF NOT EXISTS active_fact_candidates AS SELECT * FROM ai_fact_candidate WHERE scientific_review_status NOT IN ('HUMAN_MARKED_DUPLICATE_EXCLUDED');CREATE VIEW IF NOT EXISTS human_accepted_facts AS SELECT * FROM ai_fact_candidate WHERE scientific_review_status='HUMAN_ACCEPTED_FACT';''')
counts=collections.Counter();now=datetime.datetime.now(datetime.timezone.utc).isoformat()
for n,r in enumerate(rows,2):
 raw=json.dumps(r,ensure_ascii=False,sort_keys=True,default=str);rid=hashlib.sha256((source_sha+':'+str(n)+':'+raw).encode()).hexdigest()
 if c.execute('select 1 from human_fact_review where review_id=?',(rid,)).fetchone():counts['already_applied']+=1;continue
 prefix=str(r.get('fact_id') or '');doc=r['document_key'];matches=c.execute('select * from ai_fact_candidate where document_key=? and fact_id like ?',(doc,prefix+'%')).fetchall();matched=matches[0] if len(matches)==1 else None
 mapping='UNIQUE_DOCUMENT_AND_PREFIX_MATCH' if matched else 'UNRESOLVED_NO_FORCED_LINK';verdict=r['verdict'];eid=matched['fact_id'] if matched else None
 c.execute('insert into human_fact_review values(?,?,?,?,?,?,?,?,?,?,?,?,?)',(rid,n,str(source),source_sha,doc,prefix,eid,verdict,str(r.get('issue') or ''),mapping,'啊涛','User authorized applying the supplied individual review workbook; does not imply blanket Event/Claim admission',raw));counts['reviews_imported']+=1
 if not matched:counts['unmatched_preserved']+=1;continue
 counts['mapped']+=1
 state='HUMAN_ACCEPTED_FACT' if verdict=='OK' else 'HUMAN_MARKED_DUPLICATE_EXCLUDED' if verdict=='DUPLICATE' else 'HUMAN_'+verdict+'_REVISION_REQUIRED'
 old=matched['scientific_review_status'];c.execute('update ai_fact_candidate set scientific_review_status=? where fact_id=?',(state,eid))
 c.execute('insert into scientific_change_history(review_id,table_name,record_id,field_name,before_value,after_value,evidence_basis,source_sha256,before_sha256,after_sha256,applied_utc) values(?,?,?,?,?,?,?,?,?,?,?)',(rid,'ai_fact_candidate',eid,'scientific_review_status',old,state,str(r.get('issue') or verdict),source_sha,hashlib.sha256(str(old).encode()).hexdigest(),hashlib.sha256(state.encode()).hexdigest(),now));counts[state]+=1
for t,rs in protected.items():assert rs==[tuple(r) for r in c.execute('select * from '+t)],t
assert c.execute("select count(*) from ai_fact_candidate where formal_admission!='N'").fetchone()[0]==0
c.commit();assert c.execute('pragma integrity_check').fetchone()[0]=='ok';assert not c.execute('pragma foreign_key_check').fetchall();c.close()
with db.open('rb') as f:dbsha=hashlib.file_digest(f,'sha256').hexdigest()
pointer=json.loads((folder/'current.json').read_text());pointer['sha256']=dbsha;pointer['last_operation']='APPLIED_INDIVIDUAL_HUMAN324_FACT_REVIEW';(folder/'current.json').write_text(json.dumps(pointer,ensure_ascii=False,indent=2))
result=dict(database=str(db),counts=dict(counts),protected_tables_unchanged=True,new_formal_events=0,new_formal_claims=0,database_sha256=dbsha,source_workbook_sha256=source_sha,interpretation='OK accepts the fact, not automatically direct catalytic/G6 admission; actual duplicate exclusions and source-linked review changes applied in-place.')
(folder/'HUMAN324_APPLICATION.json').write_text(json.dumps(result,ensure_ascii=False,indent=2));print(json.dumps(result,ensure_ascii=False,indent=2))
