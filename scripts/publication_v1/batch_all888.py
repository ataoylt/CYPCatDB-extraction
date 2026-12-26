"""All-row provenance replay and admission preflight. Not a substitute for scientific source adjudication."""
from pathlib import Path
import sqlite3,json,hashlib,collections,datetime,re,os
ROOT=Path(__file__).resolve().parents[2];home=ROOT/'data/curation/publication_v1';pointer=json.loads((home/'current.json').read_text());db=ROOT/pointer['database'];c=sqlite3.connect(db);c.row_factory=sqlite3.Row
c.executescript('''CREATE TABLE IF NOT EXISTS batch888_evidence_check(evidence_row INTEGER PRIMARY KEY,fact_id TEXT,source_file_check TEXT,quote_replay TEXT,primary_file_check TEXT);CREATE TABLE IF NOT EXISTS batch888_fact_gate(fact_id TEXT PRIMARY KEY,document_key TEXT,source_evidence_count INTEGER,source_replay_pass INTEGER,human_fact_accepted INTEGER,disposition TEXT,missing_conditions_json TEXT);CREATE TABLE IF NOT EXISTS accepted_observation(fact_id TEXT PRIMARY KEY,document_key TEXT,kind TEXT,approval_basis TEXT,source_evidence_rows_json TEXT,scope TEXT);CREATE TABLE IF NOT EXISTS batch888_run(run_id TEXT PRIMARY KEY,started_utc TEXT,completed_utc TEXT,result_json TEXT);''')
start=datetime.datetime.now(datetime.timezone.utc).isoformat();run='ALL888_'+start;hashes={};textcache={};stats=collections.Counter();evstats=collections.defaultdict(lambda:[0,0,[]]);fail=[]
def filecheck(name,expected):
 if not name:return 'UNSPECIFIED'
 if name not in hashes:
  p=Path(name)
  if not p.is_file():hashes[name]=None
  else:
   with p.open('rb') as f:hashes[name]=hashlib.file_digest(f,'sha256').hexdigest()
 return 'MATCH' if expected and hashes[name]==expected else 'MISSING' if hashes[name] is None else 'HASH_MISMATCH_OR_UNSPECIFIED'
query='select import_row,fact_id,source_path,source_file_sha256,start,end,original_quote,primary_original_file_path,primary_original_file_sha256 from original_field_evidence order by source_path,import_row';batch=[];last=None;txt=None
for r in c.execute(query):
 path=r['source_path'];sc=filecheck(path,r['source_file_sha256']);pc=filecheck(r['primary_original_file_path'],r['primary_original_file_sha256'])
 if path!=last:
  last=path
  try:txt=Path(path).read_text(encoding='utf-8')
  except (OSError,UnicodeError):txt=None
 try:qr='MATCH' if txt is not None and txt[int(r['start']):int(r['end'])]==r['original_quote'] else 'NO_MATCH'
 except (ValueError,TypeError):qr='INVALID_OFFSET'
 ok=sc=='MATCH' and qr=='MATCH' and pc=='MATCH';es=evstats[r['fact_id']];es[0]+=1;es[1]+=int(ok);es[2].append(r['import_row']);stats['evidence_total']+=1;stats['fully_verified_evidence_rows']+=int(ok);stats['quote_replay_matches']+=qr=='MATCH'
 if not ok and len(fail)<20:fail.append(dict(evidence_row=r['import_row'],source_check=sc,quote_replay=qr,primary_check=pc))
 batch.append((r['import_row'],r['fact_id'],sc,qr,pc))
 if len(batch)>=2000:c.executemany('insert or replace into batch888_evidence_check values(?,?,?,?,?)',batch);batch=[]
if batch:c.executemany('insert or replace into batch888_evidence_check values(?,?,?,?,?)',batch)
accepted={r[0] for r in c.execute("select fact_id from ai_fact_candidate where scientific_review_status='HUMAN_ACCEPTED_FACT'")};dups={r[0] for r in c.execute("select mapped_fact_id from human_fact_review where verdict='DUPLICATE' and mapped_fact_id is not null union select fact_id from exact_fact_duplicate")};facts=c.execute('select * from ai_fact_candidate').fetchall()
for f in facts:
 es=evstats[f['fact_id']];allok=es[0]>0 and es[0]==es[1];missing=[]
 if not allok:missing.append('ORIGINAL_SOURCE_OR_QUOTE_VERIFICATION_NOT_COMPLETE')
 if f['kind']=='CATALYTIC_POSITIVE':
  for field,label in [('extracted_enzyme','SPECIFIC_ENZYME'),('extracted_substrate','IDENTIFIED_SUBSTRATE'),('extracted_product','IDENTIFIED_PRODUCT'),('extracted_construct','ASSAY_CONSTRUCT'),('extracted_source_taxon','NATIVE_SOURCE_TAXON'),('extracted_linkage','SAME_EXPERIMENT_LINKAGE')]:
   if not (f[field] or '').strip():missing.append(label+'_NOT_SPECIFIED_IN_CANDIDATE')
  missing.append('EVENT_LEVEL_SOURCE_SCIENTIFIC_GATE_NOT_YET_ADJUDICATED')
 disposition='DUPLICATE_EXCLUDED' if f['fact_id'] in dups else 'ACCEPTED_OBSERVATION_NOT_CATALYTIC_ADMISSION' if f['fact_id'] in accepted and allok else 'HOLD_SPECIFIC_SCIENTIFIC_OR_PROVENANCE_GAPS'
 c.execute('insert or replace into batch888_fact_gate values(?,?,?,?,?,?,?)',(f['fact_id'],f['document_key'],es[0],int(allok),int(f['fact_id'] in accepted),disposition,json.dumps(missing)))
 if disposition=='ACCEPTED_OBSERVATION_NOT_CATALYTIC_ADMISSION':c.execute('insert or ignore into accepted_observation values(?,?,?,?,?,?)',(f['fact_id'],f['document_key'],f['kind'],'Workbook individual acceptance or explicit human dismissal of a risk flag; provenance replay verified',json.dumps(es[2]),'Observed/extracted fact accepted; does not independently assert an identified enzyme-substrate-product catalytic Event or complete construct/structure'))
 stats[disposition]+=1
stats['facts_total']=len(facts);stats['papers_in_index']=c.execute('select count(*) from ai_audit_paper_result').fetchone()[0];stats['source_files_checked']=len(hashes);stats['formal_events']=c.execute('select count(*) from event').fetchone()[0];stats['formal_claims']=c.execute('select count(*) from evidence_claim').fetchone()[0]
assert stats['facts_total']==35919 and stats['evidence_total']==180341 and stats['papers_in_index']==888
result=dict(run_id=run,counts=dict(stats),scientific_revision_complete=False,formal_admission_complete=False,new_formal_events=0,new_formal_claims=0,failed_evidence_examples=fail,scope='Full-row provenance and gate preflight completed. This is not a claim that all original papers/SI have been scientifically reread or all reported risks resolved.')
c.execute('insert into batch888_run values(?,?,?,?)',(run,start,datetime.datetime.now(datetime.timezone.utc).isoformat(),json.dumps(result,ensure_ascii=False)));c.commit();assert c.execute('pragma integrity_check').fetchone()[0]=='ok';assert not c.execute('pragma foreign_key_check').fetchall();c.close()
with db.open('rb') as f:pointer['sha256']=hashlib.file_digest(f,'sha256').hexdigest()
(home/'current.json').write_text(json.dumps(pointer,ensure_ascii=False,indent=2));(home/'ALL888_BATCH_RESULT.json').write_text(json.dumps(result,ensure_ascii=False,indent=2))
report=f'''# 888篇全量批处理结果\n\n唯一工作库：{db.name}\n\n已批量检查888篇索引、35,919条事实、180,341条字段证据。引文位置回放匹配{stats['quote_replay_matches']}条，同时正文哈希、原始文件哈希及引文回放通过{stats['fully_verified_evidence_rows']}条。\n\n人工认可且来源检查通过的科学观察：{stats['ACCEPTED_OBSERVATION_NOT_CATALYTIC_ADMISSION']}条；已由人工指出的重复排除：{stats['DUPLICATE_EXCLUDED']}条。全部事实有独立准入检查结果，缺口逐条存入batch888_fact_gate。\n\n正式Event仍为{stats['formal_events']}、Claim仍为{stats['formal_claims']}，本批未新增。原始事实和180,341条证据未删除；人工意见与AI标记分别保留。\n\n**科学修订和正式准入尚未全部完成。** 本批完成的是全量来源回放与准入前检查，不能替代逐实验的成员、构建体、产物身份和反应归属判断。不能将报告级认可或规则检验通过等同于全部反应科学通过。\n'''
(home/'888全量批处理结果.md').write_text(report);print(json.dumps(result,ensure_ascii=False,indent=2))
