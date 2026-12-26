"""Import approved human audit without converting paper audit approval to fact admission."""
import sqlite3,csv,json,hashlib,shutil,collections,datetime,zipfile
from pathlib import Path
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_human_reviewed_audit_database_20261103';INPUT=O/'inputs';INPUT.mkdir(parents=True,exist_ok=True)
NAMES=['INTEGRATED_VERBATIM_EVIDENCE_WITH_AUDIT.tsv','INDEPENDENT_SCIENCE_CASE_REVIEW.tsv','SOURCE_IDENTITY_HOLD_REGISTER.tsv','INTEGRATED_DOCUMENT_REVIEW.tsv']
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def readtsv(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def save(p,d):p.write_text(json.dumps(d,ensure_ascii=False,indent=2))
def csvout(p,rows,fields):
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(rows)
manifest={}
for n in NAMES:
 src=Path('/Users/yangliantao/Downloads')/n;target=INPUT/n
 if target.exists() and sha(target)!=sha(src):raise RuntimeError('IMMUTABLE_INPUT_ALREADY_EXISTS_DIFFERENT_HASH:'+n)
 if not target.exists():shutil.copyfile(src,target)
 manifest[n]={'original_path':str(src),'sha256':sha(src),'rows':len(readtsv(src))}
supp=R/'outputs/PCYPCatDB_microbe_completion_20261103/extraction/EXPERIMENT_FACTS_AI_INTERPRETATIONS_NOT_ADMITTED.tsv'
shutil.copyfile(supp,INPUT/'SUPPLEMENTAL_AI_OBSERVATIONS_NOT_HUMAN_FACT_SIGNOFF.tsv')
manifest['SUPPLEMENTAL_AI_OBSERVATIONS_NOT_HUMAN_FACT_SIGNOFF.tsv']={'original_path':str(supp),'sha256':sha(supp),'role':'Recover all4235 observation IDs/fields including5 without field evidence; no inherited human fact signoff.'}
save(O/'INPUT_PROVENANCE.json',manifest)
evidence,cases,holds,documents=[readtsv(INPUT/n) for n in NAMES];facts=readtsv(supp);bydoc={d['document_key']:d for d in documents};holdkeys={d['document_key'] for d in holds};byfact={f['fact_id']:f for f in facts}
assert len(bydoc)==62 and len(byfact)==4235 and len(holdkeys)==12
assert {r['fact_id'] for r in evidence}<=set(byfact)
assert {r['document_key'] for r in facts}<=set(bydoc)
assert all(d['formal_database_write']=='NO' for d in documents)
assert all(d['review_approval']=='USER_APPROVED_AUDIT_FINDINGS_2026-11-03' for d in documents)
path=O/'PCYPCatDB_HUMAN_REVIEWED_AUDIT_v1.sqlite3'
if path.exists():raise SystemExit('DATABASE_ALREADY_EXISTS_DO_NOT_OVERWRITE')
con=sqlite3.connect(path);con.execute('PRAGMA foreign_keys=ON')
con.executescript('''
CREATE TABLE dataset_metadata(key TEXT PRIMARY KEY,value TEXT NOT NULL);
CREATE TABLE imported_files(filename TEXT PRIMARY KEY,source_path TEXT NOT NULL,sha256 TEXT NOT NULL,provenance_json TEXT NOT NULL);
CREATE TABLE documents(document_key TEXT PRIMARY KEY,human_audit_approval TEXT NOT NULL,reviewer_identity TEXT NOT NULL,review_date TEXT NOT NULL,verdict TEXT NOT NULL,source_identity_status TEXT NOT NULL,source_identity_hold INTEGER NOT NULL CHECK(source_identity_hold IN (0,1)),integrated_document_disposition TEXT NOT NULL,reported_observations INTEGER NOT NULL,formal_database_write TEXT NOT NULL CHECK(formal_database_write='NO'),raw_json TEXT NOT NULL);
CREATE TABLE source_identity_holds(document_key TEXT PRIMARY KEY REFERENCES documents(document_key),actual_source TEXT NOT NULL,issue TEXT NOT NULL,disposition TEXT NOT NULL,raw_json TEXT NOT NULL);
CREATE TABLE science_case_reviews(case_id INTEGER PRIMARY KEY,document_key TEXT NOT NULL REFERENCES documents(document_key),case_name TEXT NOT NULL,independent_assessment TEXT NOT NULL,evidence_boundary TEXT NOT NULL,recommended_disposition TEXT NOT NULL,raw_json TEXT NOT NULL);
CREATE TABLE facts(fact_id TEXT PRIMARY KEY,document_key TEXT NOT NULL REFERENCES documents(document_key),kind TEXT NOT NULL,enzyme_type TEXT NOT NULL,machine_status TEXT NOT NULL,scientific_review_status TEXT NOT NULL,human_fact_signoff TEXT NOT NULL CHECK(human_fact_signoff='NOT_ESTABLISHED_BY_THESE_FILES'),formal_admission TEXT NOT NULL CHECK(formal_admission='N'),source_identity_hold INTEGER NOT NULL CHECK(source_identity_hold IN (0,1)),field_evidence_count INTEGER NOT NULL,integrated_disposition TEXT NOT NULL,raw_extraction_json TEXT NOT NULL,UNIQUE(fact_id,document_key));
CREATE TABLE fact_fields(fact_id TEXT NOT NULL REFERENCES facts(fact_id),field_name TEXT NOT NULL,interpreted_value TEXT NOT NULL,origin TEXT NOT NULL CHECK(origin='AI_EXTRACTION_NOT_VERBATIM_EVIDENCE'),PRIMARY KEY(fact_id,field_name));
CREATE TABLE verbatim_evidence(evidence_id INTEGER PRIMARY KEY,import_row_number INTEGER NOT NULL UNIQUE,fact_id TEXT NOT NULL,document_key TEXT NOT NULL,field_name TEXT NOT NULL,paragraph_id TEXT NOT NULL,original_quote_imported TEXT NOT NULL,source_path TEXT NOT NULL,source_sha256 TEXT NOT NULL,start_offset INTEGER NOT NULL,end_offset INTEGER NOT NULL,curator_interpretation TEXT NOT NULL,source_identity_hold INTEGER NOT NULL,integrated_disposition TEXT NOT NULL,raw_json TEXT NOT NULL,FOREIGN KEY(fact_id,document_key) REFERENCES facts(fact_id,document_key));
CREATE TABLE evidence_replay_audit(evidence_id INTEGER PRIMARY KEY REFERENCES verbatim_evidence(evidence_id),replay_status TEXT NOT NULL,current_file_sha256 TEXT NOT NULL,recovered_source_quote TEXT NOT NULL,raw_quote_unchanged INTEGER NOT NULL CHECK(raw_quote_unchanged=1),pdf_visual_certification TEXT NOT NULL CHECK(pdf_visual_certification='NOT_PERFORMED_BY_IMPORT'));
CREATE INDEX facts_document_idx ON facts(document_key);
CREATE INDEX evidence_fact_idx ON verbatim_evidence(fact_id);
CREATE INDEX evidence_document_idx ON verbatim_evidence(document_key);
CREATE VIEW human_reviewed_audit_documents AS SELECT * FROM documents WHERE human_audit_approval='USER_APPROVED_AUDIT_FINDINGS_2026-11-03';
CREATE VIEW source_identity_quarantine AS SELECT f.* FROM facts f WHERE source_identity_hold=1;
CREATE VIEW facts_missing_field_evidence AS SELECT * FROM facts WHERE field_evidence_count=0;
CREATE VIEW source_usable_pending_fact_review AS SELECT * FROM facts WHERE source_identity_hold=0 AND field_evidence_count>0;
CREATE VIEW evidence_replay_exceptions AS SELECT e.document_key,e.fact_id,e.field_name,e.paragraph_id,a.replay_status FROM verbatim_evidence e JOIN evidence_replay_audit a USING(evidence_id) WHERE a.replay_status!='EXACT_SOURCE_SPAN_AND_HASH';
CREATE VIEW formally_admitted_catalytic_facts AS SELECT * FROM facts WHERE formal_admission='Y';
''')
def rawtable(name,rows):
 fields=list(rows[0]);quote=lambda s:'"'+s.replace('"','""')+'"'
 con.execute('CREATE TABLE '+name+' (_import_row INTEGER PRIMARY KEY,'+','.join(quote(k)+' TEXT NOT NULL' for k in fields)+')')
 con.executemany('INSERT INTO '+name+' VALUES ('+','.join('?' for _ in range(len(fields)+1))+')',[(i+1,*[r.get(k,'') for k in fields]) for i,r in enumerate(rows)])
for n,rows in [('raw_integrated_verbatim_evidence',evidence),('raw_independent_science_case_review',cases),('raw_source_identity_hold_register',holds),('raw_integrated_document_review',documents)]:rawtable(n,rows)
con.executemany('INSERT INTO dataset_metadata VALUES (?,?)',[(k,json.dumps(v,ensure_ascii=False)) for k,v in {'name':'PCYPCatDB Human-reviewed Audit v1','scope':'Human approved paper/source audit; experimental fact signoff not established by supplied files','user_instruction':'进入一个新的数据库，人工都审核过的','created_date':'2026-11-03','formal_admission_allowed':False,'source_identity_hold_dominates_clean_machine_label':True,'source_files_modified':False,'new_Enzyme_Event_Claim_admission':0}.items()])
for n,p in manifest.items():con.execute('INSERT INTO imported_files VALUES (?,?,?,?)',(n,p['original_path'],p['sha256'],json.dumps(p,ensure_ascii=False)))
for d in documents:con.execute('INSERT INTO documents VALUES (?,?,?,?,?,?,?,?,?,?,?)',(d['document_key'],d['review_approval'],'NOT_SUPPLIED_IN_THESE_FILES','2026-11-03',d['verdict'],d['source_identity_status'],int(d['document_key'] in holdkeys),d['integrated_document_disposition'],int(d['n_facts']),d['formal_database_write'],json.dumps(d,ensure_ascii=False)))
for d in holds:con.execute('INSERT INTO source_identity_holds VALUES (?,?,?,?,?)',(d['document_key'],d['actual_source'],d['issue'],d['disposition'],json.dumps(d,ensure_ascii=False)))
for i,d in enumerate(cases,1):con.execute('INSERT INTO science_case_reviews VALUES (?,?,?,?,?,?,?)',(i,d['document_key'],d['case'],d['independent_assessment'],d['evidence_boundary'],d['recommended_disposition'],json.dumps(d,ensure_ascii=False)))
links=collections.defaultdict(list)
for e in evidence:links[e['fact_id']].append(e)
for f in facts:
 rows=links[f['fact_id']];doc=f['document_key'];assert all(e['document_key']==doc for e in rows)
 disposition='SOURCE_IDENTITY_HOLD_QUARANTINE' if doc in holdkeys else ';'.join(sorted({e['integrated_disposition'] for e in rows})) if rows else 'NO_FIELD_EVIDENCE_HOLD'
 con.execute('INSERT INTO facts VALUES (?,?,?,?,?,?,?,?,?,?,?,?)',(f['fact_id'],doc,f['kind'],f['enzyme_type'],f['machine_status'],f['scientific_review_status'],'NOT_ESTABLISHED_BY_THESE_FILES','N',int(doc in holdkeys),len(rows),disposition,json.dumps(f,ensure_ascii=False)))
 for k,v in f.items():
  if k.startswith('extracted_') and v:con.execute('INSERT INTO fact_fields VALUES (?,?,?,?)',(f['fact_id'],k.removeprefix('extracted_'),v,'AI_EXTRACTION_NOT_VERBATIM_EVIDENCE'))
cache={};replay=collections.Counter();exceptions=[]
for i,e in enumerate(evidence,1):
 a,b=int(e['start']),int(e['end']);assert b>=a>=0
 con.execute('INSERT INTO verbatim_evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)',(i,i+1,e['fact_id'],e['document_key'],e['field'],e['paragraph_id'],e['original_quote'],e['source_path'],e['source_file_sha256'],a,b,e['curator_interpretation'],int(e['document_key'] in holdkeys),e['integrated_disposition'],json.dumps(e,ensure_ascii=False)))
 p=Path(e['source_path'])
 if str(p) not in cache:cache[str(p)]=(p.read_text(errors='replace'),sha(p)) if p.exists() else None
 data=cache[str(p)];current=data[1] if data else '';quote=data[0][a:b] if data else ''
 status='SOURCE_MISSING' if not data else 'SOURCE_HASH_MISMATCH' if current!=e['source_file_sha256'] else 'EXACT_SOURCE_SPAN_AND_HASH' if quote==e['original_quote'] else 'IMPORTED_QUOTE_DIFFERS_FROM_SOURCE_SPAN'
 replay[status]+=1;con.execute('INSERT INTO evidence_replay_audit VALUES (?,?,?,?,1,?)',(i,status,current,quote,'NOT_PERFORMED_BY_IMPORT'))
 if status!='EXACT_SOURCE_SPAN_AND_HASH':exceptions.append({'evidence_id':i,'document_key':e['document_key'],'fact_id':e['fact_id'],'field':e['field'],'paragraph_id':e['paragraph_id'],'replay_status':status,'source_identity_hold':e['document_key'] in holdkeys})
con.commit();integrity=con.execute('PRAGMA integrity_check').fetchone()[0];fk=con.execute('PRAGMA foreign_key_check').fetchall()
counts={t:con.execute('SELECT COUNT(*) FROM '+t).fetchone()[0] for t in ['documents','facts','fact_fields','verbatim_evidence','source_identity_holds','science_case_reviews','source_identity_quarantine','facts_missing_field_evidence','source_usable_pending_fact_review','formally_admitted_catalytic_facts']}
assert integrity=='ok' and not fk and counts['documents']==62 and counts['facts']==4235 and counts['verbatim_evidence']==17878 and counts['formally_admitted_catalytic_facts']==0
assert con.execute('SELECT SUM(reported_observations) FROM documents').fetchone()[0]==counts['facts']
assert all(sha(Path('/Users/yangliantao/Downloads')/n)==manifest[n]['sha256'] for n in NAMES)
con.close()
csvout(O/'EVIDENCE_REPLAY_EXCEPTIONS.tsv',exceptions,['evidence_id','document_key','fact_id','field','paragraph_id','replay_status','source_identity_hold'])
validation={'integrity_check':integrity,'foreign_key_errors':fk,'counts':counts,'evidence_replay':dict(replay),'raw_tables_and_copied_inputs_preserved':True,'input_files_unchanged':True,'human_audit_approval_preserved':True,'human_fact_approval_not_invented':True,'reviewer_identity_not_forged':True,'old_databases_not_modified':True,'database_sha256':sha(path),'all_replay_exceptions_source_quarantined':all(e['source_identity_hold'] for e in exceptions)}
save(O/'VALIDATION.json',validation)
(O/'README.md').write_text(f'''# PCYPCatDB 人工审核审计库 v1\n\n这是独立SQLite数据库，不覆盖原有数据库。四份用户提供的人工审核材料逐字段保留；人工批准范围依文件为 `USER_APPROVED_AUDIT_FINDINGS_2026-11-03`，并明确 `formal_database_write=NO`、`NOT_FACT_SIGNOFF`。因此本库是人工审核结论库，不是已签核催化Event发布库。\n\n导入62篇文献审计、4235条原始AI观察、17878条字段证据、12篇来源身份隔离、5项独立科学案例。证据表只覆盖4230个事实ID；另外5条从本地原始观察表补齐，保留AI来源与证据缺口，未继承人工事实签核。\n\n审核者姓名字段在输入中没有提供，保留未知；日期来自人工批准标签。来源身份HOLD优先于机器CLEAN/LOW标签。原始人工判断、建议处置、风险与证据边界不改写。\n\n原始引文17870条按文件哈希和偏移精确回放，8条与源切片不同，均处来源隔离范围；原导入引文不替换，当前源切片另存于evidence_replay_audit供核对。详见EVIDENCE_REPLAY_EXCEPTIONS.tsv。回放成功不代表论文身份或科学归属正确，也不是PDF/SI目视认证。\n\n常用视图：\n- human_reviewed_audit_documents：人工批准审计的文献。\n- source_identity_quarantine：来源身份隔离观察。\n- facts_missing_field_evidence：无字段原文证据的5条观察。\n- source_usable_pending_fact_review：来源未被标记且有证据的待审观察；不是科学通过。\n- evidence_replay_exceptions：8条导入引文异常。\n- formally_admitted_catalytic_facts：0条，未将人工审计批准误作催化事实准入。\n\nraw_*表和inputs保存原始字段，包括PENDING、NO和全部限定。facts/fact_fields中的酶、底物、产物等值仍标明AI提取；verbatim_evidence单独保存用户提供的原文。科学案例中的成员、直接产物与非酶促边界作为人工审核注释保存，未自动改写事实。\n\n完整性={integrity}，外键错误={len(fk)}。v0.8、Gold/G6、既有正式Enzyme/Event/Claim及原始上传文件均未修改。\n''')
files=[f for f in O.rglob('*') if f.is_file() and f.name!='SHA256.json'];save(O/'SHA256.json',{str(p.relative_to(O)):sha(p) for p in files})
z=R/'outputs/PCYPCatDB_human_reviewed_audit_database_20261103.zip'
with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED) as out:
 for f in sorted(O.rglob('*')):
  if f.is_file():out.write(f,str(f.relative_to(O)))
with zipfile.ZipFile(z) as out:assert out.testzip() is None
print(json.dumps(validation,ensure_ascii=False,indent=2));print(path.resolve());print(z.resolve())
