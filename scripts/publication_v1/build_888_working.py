from pathlib import Path
import sqlite3,zipfile,csv,io,json,hashlib,datetime,os
ROOT=Path(__file__).resolve().parents[2];folder=ROOT/'data/curation/publication_v1';src=folder/'PCYPCatDB_v1.0_working.sqlite';dest=folder/'PCYPCatDB_v1.0_working_20261103.sqlite';tmp=dest.with_suffix('.building.sqlite')
assert not dest.exists(),'Refusing to overwrite an existing result'
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
original=sqlite3.connect(src.resolve().as_uri()+'?mode=ro',uri=True);c=sqlite3.connect(tmp);original.backup(c)
c.execute('pragma foreign_keys=ON');c.executescript('''CREATE TABLE import888_source(source_id INTEGER PRIMARY KEY,path TEXT NOT NULL,sha256 TEXT NOT NULL,member TEXT,member_sha256 TEXT,role TEXT NOT NULL);CREATE TABLE import888_receipt(key TEXT PRIMARY KEY,value TEXT NOT NULL);CREATE TABLE human_report_acceptance(acceptance_id INTEGER PRIMARY KEY,reviewer TEXT,signed_date TEXT,scope_json TEXT NOT NULL,statement TEXT NOT NULL,source_id INTEGER REFERENCES import888_source);''')
counts={};zpath=ROOT/'outputs/PCYPCatDB_888_draft_extraction_complete_20261103.zip';z=zipfile.ZipFile(zpath);zh=sha(zpath)
def ingest(table,stream,sourceid):
 reader=csv.DictReader(stream,delimiter='\t');fs=reader.fieldnames;assert fs and len(set(fs))==len(fs)
 q=lambda s:'"'+s.replace('"','""')+'"'
 c.execute('CREATE TABLE '+q(table)+'(import_row INTEGER PRIMARY KEY,import_source_id INTEGER NOT NULL REFERENCES import888_source,'+','.join(q(f)+' TEXT' for f in fs)+')')
 sql='INSERT INTO '+q(table)+'(import_source_id,'+','.join(map(q,fs))+') VALUES('+','.join('?' for _ in range(len(fs)+1))+')';n=0;batch=[]
 for r in reader:
  assert None not in r,'Malformed TSV row';batch.append([sourceid]+[r[f] for f in fs]);n+=1
  if len(batch)==1000:c.executemany(sql,batch);batch=[]
 if batch:c.executemany(sql,batch)
 counts[table]=n
for table,member in [('ai_fact_candidate','EXPERIMENT_FACTS_AI_INTERPRETATIONS_NOT_ADMITTED.tsv'),('original_field_evidence','ORIGINAL_VERBATIM_FIELD_EVIDENCE.tsv'),('extraction_paper_index','PER_PAPER_COST_AND_YIELD.tsv')]:
 h=hashlib.sha256()
 with z.open(member) as f:
  while b:=f.read(1024*1024):h.update(b)
 sid=c.execute('insert into import888_source(path,sha256,member,member_sha256,role) values(?,?,?,?,?)',(str(zpath),zh,member,h.hexdigest(),'AI_DRAFT_OR_SOURCE_EVIDENCE_NOT_FORMAL_ADMISSION')).lastrowid
 with z.open(member) as f:ingest(table,io.TextIOWrapper(f,encoding='utf-8-sig'),sid)
base=Path('/Users/yangliantao/WorkBuddy/2026-11-02-12-12-31')
for table,name in [('ai_audit_issue','PCYPCatDB_888_全量问题事实清单_v2_20261103.tsv'),('ai_audit_paper_result','PCYPCatDB_888_全量审核_每篇结果_v2_20261103.tsv')]:
 p=base/name;sid=c.execute('insert into import888_source(path,sha256,role) values(?,?,?)',(str(p),sha(p),'AI_RULE_AUDIT_NOT_CONFIRMED_SCIENTIFIC_ERROR')).lastrowid
 with p.open(encoding='utf-8-sig',newline='') as f:ingest(table,f,sid)
p=base/'PCYPCatDB_888_全量审核报告_v2_20261103.md';sid=c.execute('insert into import888_source(path,sha256,role) values(?,?,?)',(str(p),sha(p),'AI_REPORT_RECOGNIZED_AT_REPORT_LEVEL')).lastrowid
c.execute('create table ai_audit_report(source_id INTEGER REFERENCES import888_source,report_text TEXT)');c.execute('insert into ai_audit_report values(?,?)',(sid,p.read_text()))
sign=ROOT/'data/curation/human_signoffs/20261103_888_review_overall';scope=json.loads((sign/'SIGNOFF_SCOPE.json').read_text());c.execute('insert into human_report_acceptance(reviewer,signed_date,scope_json,statement,source_id) values(?,?,?,?,?)',('啊涛','2026-11-03',json.dumps(scope,ensure_ascii=False),(sign/'人工审核认可声明.md').read_text(),sid))
c.executescript('''CREATE UNIQUE INDEX fact888_id ON ai_fact_candidate(fact_id);CREATE INDEX evidence888_fact ON original_field_evidence(fact_id);CREATE INDEX issue888_fact ON ai_audit_issue(fact_id);CREATE VIEW candidate888_admission_gate AS SELECT fact_id,document_key,kind,machine_status,'N' AS formal_admission,'HOLD_PENDING_ORIGINAL_SCIENTIFIC_GATES' AS admission_disposition FROM ai_fact_candidate;''')
assert counts['ai_fact_candidate']==35919 and counts['original_field_evidence']==180341 and counts['ai_audit_paper_result']==888
assert c.execute("select count(*) from ai_fact_candidate where coalesce(formal_admission,'')!='N'").fetchone()[0]==0
assert c.execute('select count(*) from original_field_evidence e where not exists(select 1 from ai_fact_candidate f where f.fact_id=e.fact_id)').fetchone()[0]==0
protected=['event','evidence_claim','enzyme','formal_reference_sequence','genome_event_link','review_decision'];checks={}
for t in protected:
 a=original.execute('select * from '+t).fetchall();b=c.execute('select * from '+t).fetchall();assert a==b,t
 h=hashlib.sha256(json.dumps(a,ensure_ascii=False,separators=(',',':')).encode()).hexdigest();checks[t]={'rows':len(a),'before_after_sha256':h,'unchanged':True}
receipt=dict(status='CANDIDATE_AND_AUDIT_LAYERS_IMPORTED_NOT_FORMAL_ADMISSION',created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),source_database_sha256=sha(src),counts=counts,protected_tables=checks,new_formal_events=0,new_formal_claims=0,human_report_acceptances=1,human_individual_reviews_imported=0,note='324 individual reviews not imported: their source and mappings have not been independently established. Report-level acceptance is not expanded into individual admission.')
for k,v in receipt.items():c.execute('insert into import888_receipt values(?,?)',(k,json.dumps(v,ensure_ascii=False)))
c.commit();assert c.execute('pragma integrity_check').fetchone()[0]=='ok';assert not c.execute('pragma foreign_key_check').fetchall();c.close();original.close();os.replace(tmp,dest)
receipt.update(database=str(dest),database_sha256=sha(dest),bytes=dest.stat().st_size,integrity_check='ok',foreign_key_violations=0)
(folder/'IMPORT888_20261103.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2));(folder/'current.json').write_text(json.dumps(dict(database=str(dest.relative_to(ROOT)),status=receipt['status'],previous_database=str(src.relative_to(ROOT)),sha256=receipt['database_sha256']),ensure_ascii=False,indent=2))
print(json.dumps(receipt,ensure_ascii=False,indent=2))
