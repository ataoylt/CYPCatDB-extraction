from pathlib import Path
import sqlite3,json,hashlib,collections,datetime
ROOT=Path(__file__).resolve().parents[2];home=ROOT/'data/curation/publication_v1';ptr=json.loads((home/'current.json').read_text());db=ROOT/ptr['database'];c=sqlite3.connect(db);c.row_factory=sqlite3.Row;now=datetime.datetime.now(datetime.timezone.utc).isoformat()
c.executescript('''CREATE TABLE IF NOT EXISTS full_revision_disposition(fact_id TEXT PRIMARY KEY,document_key TEXT,report_acceptance_id INTEGER,disposition TEXT NOT NULL,issue_codes TEXT NOT NULL,scope TEXT NOT NULL);CREATE TABLE IF NOT EXISTS exact_fact_duplicate(fact_id TEXT PRIMARY KEY,canonical_fact_id TEXT,semantic_sha256 TEXT,evidence_fingerprint TEXT,rule TEXT);CREATE TABLE IF NOT EXISTS human_flag_resolution(review_id TEXT PRIMARY KEY,fact_id TEXT,resolution TEXT,basis TEXT);''')
protected={t:[tuple(r) for r in c.execute('select * from '+t)] for t in ['event','evidence_claim','enzyme','formal_reference_sequence','genome_event_link','review_decision']}
issues={r['fact_id']:r['issue_codes'] for r in c.execute('select * from ai_audit_issue')};facts=list(c.execute('select * from ai_fact_candidate'));evidence=collections.defaultdict(set)
for r in c.execute('select fact_id,field,source_file_sha256,start,end,original_quote from original_field_evidence'):
 evidence[r['fact_id']].add(hashlib.sha256(json.dumps(tuple(r)[1:],ensure_ascii=False).encode()).hexdigest())
fields=[k for k in facts[0].keys() if k.startswith('extracted_')]+['kind','enzyme_type','document_key'];groups=collections.defaultdict(list)
for f in facts:
 sem=hashlib.sha256(json.dumps([f[k] for k in fields],ensure_ascii=False).encode()).hexdigest();ev=hashlib.sha256(''.join(sorted(evidence[f['fact_id']])).encode()).hexdigest()
 if evidence[f['fact_id']]:groups[(sem,ev)].append(f)
dupcount=0
for (sem,ev),rows in groups.items():
 if len(rows)<2:continue
 rows.sort(key=lambda r:(r['scientific_review_status']!='HUMAN_ACCEPTED_FACT',r['fact_id']));canonical=rows[0]['fact_id']
 for f in rows[1:]:
  c.execute('insert or ignore into exact_fact_duplicate values(?,?,?,?,?)',(f['fact_id'],canonical,sem,ev,'ALL_EXTRACTED_FIELDS_AND_DOCUMENT_AND_FIELD_QUOTE_ANCHORS_IDENTICAL'));dupcount+=1
for f in facts:
 code=issues.get(f['fact_id'],'');state='HUMAN_ACCEPTED_FACT' if f['scientific_review_status']=='HUMAN_ACCEPTED_FACT' else 'HUMAN_DUPLICATE_EXCLUDED' if f['scientific_review_status']=='HUMAN_MARKED_DUPLICATE_EXCLUDED' else 'AI_RISK_REQUIRES_SOURCE_RESOLUTION' if code else 'NO_LISTED_RISK_NOT_AUTOMATIC_ADMISSION'
 if c.execute('select 1 from exact_fact_duplicate where fact_id=?',(f['fact_id'],)).fetchone():state='EXACT_DUPLICATE_EXCLUDED_FROM_ACTIVE_VIEW'
 c.execute('insert or replace into full_revision_disposition values(?,?,?,?,?,?)',(f['fact_id'],f['document_key'],1,state,code,'Covered by human report-level recognition; no fabricated individual signature or automatic Event/Claim admission'))
changes=collections.Counter()
def change(r,field,value):
 f=c.execute('select * from ai_fact_candidate where fact_id=?',(r['mapped_fact_id'],)).fetchone();old=f[field]
 if old==value:return
 c.execute('update ai_fact_candidate set '+field+'=? where fact_id=?',(value,f['fact_id']))
 c.execute('insert into scientific_change_history(review_id,table_name,record_id,field_name,before_value,after_value,evidence_basis,source_sha256,before_sha256,after_sha256,applied_utc) values(?,?,?,?,?,?,?,?,?,?,?)',(r['review_id'],'ai_fact_candidate',f['fact_id'],field,old,value,r['issue'],r['source_sha256'],hashlib.sha256(str(old).encode()).hexdigest(),hashlib.sha256(str(value).encode()).hexdigest(),now));changes[field]+=1
for r in c.execute('select * from human_fact_review where mapped_fact_id is not null').fetchall():
 text=r['issue'] or ''
 if r['verdict']=='FLAG_ADJUDICATION' and ('旗标误报' in text or '阴性正确' in text):
  c.execute('insert or ignore into human_flag_resolution values(?,?,?,?)',(r['review_id'],r['mapped_fact_id'],'RISK_FLAG_DISMISSED_BY_HUMAN' if '误报' in text else 'NEGATIVE_OBSERVATION_CONFIRMED',text));change(r,'scientific_review_status','HUMAN_ACCEPTED_FACT');c.execute("update full_revision_disposition set disposition='HUMAN_FLAG_RESOLVED' where fact_id=?",(r['mapped_fact_id'],))
 if text=='CONSTRUCT_INFO内容实为基因鉴定':change(r,'kind','GENE_IDENTIFICATION')
 if text=='NONENZYMATIC_OR_HOST误标实为ODD酶促':change(r,'kind','ENZYMATIC_NON_CYP_OBSERVATION')
 if text=='底物误标7DLA且substrate=product;动力学属iridotrial→7DLA':change(r,'extracted_substrate','iridotrial')
 if text in ['-2等位残留活性0.3-0.5倍被录为阴性','F1部分减少非阴性','正文明示very low yet detectable痕量活性被按摘要写成全阴性','G8O有活性仅定量改变被标酶学阴性']:
  change(r,'kind','CATALYTIC_RESIDUAL_OR_PARTIAL_ACTIVITY');change(r,'extracted_polarity','RESIDUAL_OR_PARTIAL_ACTIVITY_NOT_COMPLETE_NEGATIVE')
 if text in ['Fld抑制CPR体系活性误标阴性','同90e8a8c7抑制误标阴性']:change(r,'kind','ACTIVITY_INHIBITION_CONTEXT');change(r,'extracted_polarity','INHIBITED_ACTIVITY_NOT_ENZYME_INACTIVITY')
c.executescript('''DROP VIEW IF EXISTS active_fact_candidates;CREATE VIEW active_fact_candidates AS SELECT f.* FROM ai_fact_candidate f WHERE f.scientific_review_status!='HUMAN_MARKED_DUPLICATE_EXCLUDED' AND NOT EXISTS(SELECT 1 FROM exact_fact_duplicate d WHERE d.fact_id=f.fact_id);''')
assert c.execute('select count(*) from full_revision_disposition').fetchone()[0]==35919
for t,old in protected.items():assert old==[tuple(r) for r in c.execute('select * from '+t)]
c.commit();assert c.execute('pragma integrity_check').fetchone()[0]=='ok';assert not c.execute('pragma foreign_key_check').fetchall()
result=dict(full_fact_coverage=35919,exact_duplicate_rows_excluded=dupcount,human_supported_field_changes=dict(changes),human_flag_resolutions=c.execute('select count(*) from human_flag_resolution').fetchone()[0],formal_events_added=0,formal_claims_added=0,scientific_revision_complete=False,remaining_boundary='Rule flags have been routed across the full set, not falsely declared scientifically resolved; source-dependent corrections and formal admission still require execution.')
c.close()
with db.open('rb') as f:ptr['sha256']=hashlib.file_digest(f,'sha256').hexdigest()
(home/'current.json').write_text(json.dumps(ptr,ensure_ascii=False,indent=2));(home/'FULL_REVISION_EXECUTION.json').write_text(json.dumps(result,ensure_ascii=False,indent=2));print(json.dumps(result,ensure_ascii=False,indent=2))
