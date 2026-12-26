"""Final source identity, safe name deduplication and delivery for independent event DB."""
from pathlib import Path
import json,sqlite3,csv,re,hashlib,collections,subprocess,sys,time,fcntl,zipfile,unicodedata,xml.etree.ElementTree as ET
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_formal_event_conversion_20261103';C=R/'outputs/PCYPCatDB_microbe_completion_20261103';DB=O/'PCYPCatDB_evidence_qualified_events_v1.sqlite3';BASE=Path('/Users/yangliantao/Desktop/程序设计报告/audit/submission_freeze_v0.8_pcymene_candidate/events_submission.tsv')
def read(p):return json.loads(p.read_text())
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def norm(s):return re.sub(r'\s+',' ',unicodedata.normalize('NFKC',s).casefold()).strip()
def words(s):return re.sub(r'[^a-z0-9]+',' ',norm(s)).split()
def compound(s):
 s=re.sub(r'\s*\((?:compound\s*)?\d+[a-z]?\)\s*$','',s,flags=re.I)
 pair=re.fullmatch(r'(.+?)\s*\(([^()]*)\)\s*',s)
 if pair:
  a,b=pair.groups();abbr=lambda t:bool(re.fullmatch(r'[A-Z][A-Z0-9-]{1,9}',t.strip()))
  if abbr(a) and len(b)>len(a)+5:s=b
  elif abbr(b) and len(a)>len(b)+5:s=a
 return norm(s)
def enzyme(s):
 if re.search(r'P450[- ]?4\b',s,re.I) and re.search(r'\bCYP503\b',s,re.I) and not re.search(r'mutant|variant|fusion|truncat',s,re.I):return 'cyp503:p450-4:WT'
 cyps=set(re.findall(r'\bCYP\d+[a-z]+\d*\b',s,re.I));mut=sorted(set(re.findall(r'\b[ACDEFGHIKLMNPQRSTVWY]\d+[ACDEFGHIKLMNPQRSTVWY]\b',s)))
 if len(cyps)==1 and not re.search(r'fusion|chimera|truncat|N.?term|RhFRED',s,re.I) and not(re.search(r'variant|mutant',s,re.I) and not mut):return norm(next(iter(cyps)))+(':'+','.join(mut) if mut else ':WT')
 return norm(s)
def organism(s):return norm(re.sub(r'\s*\([^)]*(?:CYP|P450)[^)]*\)\s*',' ',s,flags=re.I))
def export(c,name,path):
 cur=c.execute('SELECT * FROM '+name);rows=cur.fetchall()
 with path.open('w',newline='') as f:w=csv.writer(f,delimiter='\t');w.writerow([x[0] for x in cur.description]);w.writerows(rows)
def source_identity(key):
 slug=hashlib.sha256(key.encode()).hexdigest()[:20];f=C/'paper_results'/f'{slug}.json'
 if DB.exists():
  lookup=sqlite3.connect(DB)
  if lookup.execute("SELECT name FROM sqlite_master WHERE name='source_versions'").fetchone():
   v=lookup.execute('SELECT recovery_paper_result_path FROM source_versions WHERE versioned_document_key=?',(key,)).fetchone()
   if v:f=Path(v[0])
  lookup.close()
 x=read(f);p=Path(x['material']['original_path']);d=x['paper'];expected_doi=d.get('doi','').casefold().strip();expected_title=d.get('title','');result={'document_key':key,'original_path':str(p),'sha256':sha(p),'status':'HOLD_NOT_INDEPENDENTLY_IDENTITY_CLOSED','expected_doi':expected_doi,'expected_title':expected_title,'visual_science_verification':False}
 if p.suffix.lower()=='.xml':
  tree=ET.parse(p).getroot();front=tree.find('.//front');front=front if front is not None else tree
  ids={n.attrib.get('pub-id-type'):''.join(n.itertext()).strip() for n in front.findall('.//article-id')};title=' '.join(' '.join(t.itertext()) for t in front.findall('.//article-title'))
  pmid=ids.get('pmid','');doi=ids.get('doi','').casefold()
  if (d.get('pmid') and pmid==d['pmid']) or(expected_doi and doi==expected_doi):result.update(status='EXACT_PRIMARY_XML_IDENTIFIER',observed_ids=ids)
  elif expected_title and len(set(words(expected_title))&set(words(title)))/max(1,len(set(words(expected_title))))>=.93:result.update(status='PRIMARY_XML_TITLE_MATCH',observed_title=title)
 elif p.suffix.lower()=='.pdf':
  proc=subprocess.run([sys.executable,str(R/'scripts/microbe_pdf_header.py'),str(p)],capture_output=True,text=True,timeout=30)
  if proc.returncode:raise ValueError('PRIMARY_PDF_UNREADABLE')
  head=json.loads(proc.stdout)['head'][:7000];clean=' '.join(words(head));title=' '.join(words(expected_title));title_words=set(words(expected_title));overlap=len(title_words&set(words(head)))/max(1,len(title_words));hit=bool(expected_doi and re.sub(r'\s+','',expected_doi) in re.sub(r'\s+','',head.casefold()))
  if len(title)>20 and title in clean[:5000]:result.update(status='PRIMARY_PDF_FRONT_TITLE_MATCH',doi_seen_in_front=hit)
  elif hit and len(title_words)>=5 and overlap>=.90:result.update(status='PRIMARY_PDF_FRONT_DOI_AND_TITLE_MATCH',title_word_coverage=overlap)
  else:result.update(observed_front_doi_match=hit,title_word_coverage=overlap)
 else:result['reason']='Non-PDF/non-XML source requires primary source identity review, not just name cooccurrence.'
 return result

def main():
 if '--wait' in sys.argv:
  while True:
   busy=False
   for lockpath in [O/'RUN.lock',O/'hold_resolution_20261103/RUN.lock']:
    if not lockpath.parent.exists():continue
    f=lockpath.open('a+')
    try:fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:busy=True
    f.close()
   if not busy:break
   time.sleep(15)
 lock=(O/'FINALIZE.lock').open('a+')
 try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:return
 c=sqlite3.connect(DB);c.row_factory=sqlite3.Row;c.execute('PRAGMA foreign_keys=ON')
 left=c.execute("SELECT COUNT(*) FROM conversion_tasks WHERE state IN ('PENDING','RETRY_REQUIRED')").fetchone()[0]
 if c.execute("SELECT name FROM sqlite_master WHERE name='science_hold_resolution_tasks'").fetchone():left+=c.execute("SELECT COUNT(*) FROM science_hold_resolution_tasks WHERE state IN ('PENDING','RETRY_REQUIRED')").fetchone()[0]
 if left:print('NOT_FINAL',left);return
 c.executescript('''CREATE TABLE IF NOT EXISTS final_source_identity_audit(document_key TEXT PRIMARY KEY REFERENCES documents(document_key),status TEXT NOT NULL,details_json TEXT NOT NULL);CREATE TABLE IF NOT EXISTS withheld_conversion_history(record_id INTEGER PRIMARY KEY,event_id TEXT NOT NULL,claim_id TEXT NOT NULL,fact_id TEXT NOT NULL,reason TEXT NOT NULL,event_json TEXT NOT NULL,claim_json TEXT NOT NULL);CREATE TABLE IF NOT EXISTS event_equivalence_aliases(old_event_id TEXT PRIMARY KEY,canonical_event_id TEXT NOT NULL REFERENCES catalytic_events(event_id),reason TEXT NOT NULL,original_event_json TEXT NOT NULL);''')
 # Reject self-contradictory model outputs even if both semantic passes agreed.
 for ev in list(c.execute('SELECT * FROM catalytic_events')):
  reason=''
  if re.search(r'(?i)not (?:further|fully) specified|organism .*not .*specified|source .*unknown|unspecified',ev['native_source']):reason='NATIVE_SOURCE_NOT_CLOSED_DESPITE_MODEL_CHECKS'
  elif re.search(r'(?i)hydroxylated (?:nosiheptide|derivative)|unidentified|unknown product|putative product',ev['direct_product']):reason='DIRECT_PRODUCT_REGIOCHEMICAL_IDENTITY_NOT_CLOSED'
  if reason:
   for claim in list(c.execute('SELECT * FROM catalytic_claims WHERE event_id=?',(ev['event_id'],))):
    c.execute('INSERT INTO withheld_conversion_history(event_id,claim_id,fact_id,reason,event_json,claim_json) VALUES (?,?,?,?,?,?)',(ev['event_id'],claim['claim_id'],claim['fact_id'],reason,json.dumps(dict(ev),ensure_ascii=False),json.dumps(dict(claim),ensure_ascii=False)))
    c.execute('DELETE FROM catalytic_claim_evidence WHERE claim_id=?',(claim['claim_id'],));c.execute('DELETE FROM catalytic_claims WHERE claim_id=?',(claim['claim_id'],));c.execute("UPDATE conversion_tasks SET state='HOLD',reason=? WHERE fact_id=?",(reason,claim['fact_id']))
   c.execute('DELETE FROM structural_novelty_review WHERE event_id=?',(ev['event_id'],));c.execute('DELETE FROM catalytic_events WHERE event_id=?',(ev['event_id'],))
 c.executescript('CREATE TABLE IF NOT EXISTS event_scope_audit(event_id TEXT PRIMARY KEY REFERENCES catalytic_events(event_id),original_ai_scope TEXT NOT NULL,current_scope TEXT NOT NULL,reason TEXT NOT NULL);')
 for ev in list(c.execute('SELECT * FROM catalytic_events')):
  corrected=ev['scope_branch'];reason='AI provisional scope retained; not proof of native biosynthetic function.'
  if re.search(r'CYP(?:125|142)',ev['enzyme'],re.I):corrected='CATABOLISM';reason='Cholesterol side-chain oxidative catabolic reactions; not natural-product biosynthetic expansion.'
  elif re.search(r'CYP152K6',ev['enzyme'],re.I):corrected='OTHER_OR_UNRESOLVED';reason='Fatty-acid oxidation assay does not by itself establish natural-product biosynthetic role.'
  c.execute('INSERT OR IGNORE INTO event_scope_audit VALUES (?,?,?,?)',(ev['event_id'],ev['scope_branch'],corrected,reason));c.execute('UPDATE catalytic_events SET scope_branch=? WHERE event_id=?',(corrected,ev['event_id']))
 keys=[x[0] for x in c.execute('SELECT DISTINCT document_key FROM catalytic_claims')]
 for key in keys:
  try:result=source_identity(key)
  except Exception as e:result={'document_key':key,'status':'HOLD_SOURCE_IDENTITY_READ_ERROR','error':type(e).__name__+':'+str(e)[:130]}
  c.execute('INSERT OR REPLACE INTO final_source_identity_audit VALUES (?,?,?)',(key,result['status'],json.dumps(result,ensure_ascii=False)))
  if result['status'].startswith('HOLD_'):
   for row in list(c.execute('SELECT * FROM catalytic_claims WHERE document_key=?',(key,))):
    ev=dict(c.execute('SELECT * FROM catalytic_events WHERE event_id=?',(row['event_id'],)).fetchone());c.execute('INSERT INTO withheld_conversion_history(event_id,claim_id,fact_id,reason,event_json,claim_json) VALUES (?,?,?,?,?,?)',(row['event_id'],row['claim_id'],row['fact_id'],'FINAL_PRIMARY_SOURCE_IDENTITY_NOT_CLOSED',json.dumps(ev,ensure_ascii=False),json.dumps(dict(row),ensure_ascii=False)))
    c.execute('DELETE FROM catalytic_claim_evidence WHERE claim_id=?',(row['claim_id'],));c.execute('DELETE FROM catalytic_claims WHERE claim_id=?',(row['claim_id'],));c.execute("UPDATE conversion_tasks SET state='HOLD',reason='FINAL_PRIMARY_SOURCE_IDENTITY_NOT_CLOSED' WHERE fact_id=?",(row['fact_id'],))
   orphan=[r[0] for r in c.execute('SELECT event_id FROM catalytic_events WHERE event_id NOT IN (SELECT event_id FROM catalytic_claims)')]
   for eid in orphan:c.execute('DELETE FROM structural_novelty_review WHERE event_id=?',(eid,));c.execute('DELETE FROM catalytic_events WHERE event_id=?',(eid,))
 c.commit()
 # Normalize only explicit chemical numbering and specific CYP identifiers+exact mutation sets.
 groups=collections.defaultdict(list)
 for r in c.execute('SELECT * FROM catalytic_events ORDER BY event_id'):groups[(enzyme(r['enzyme']),organism(r['native_source']),compound(r['substrate']),compound(r['direct_product']))].append(dict(r))
 for key,events in groups.items():
  target=events[0]['event_id'];all_limits=[]
  for ev in events:all_limits+=read_json(ev['limitations_json'])
  c.execute('UPDATE catalytic_events SET limitations_json=? WHERE event_id=?',(json.dumps(list(dict.fromkeys(all_limits)),ensure_ascii=False),target))
  for ev in events[1:]:
   old=ev['event_id'];c.execute('INSERT OR IGNORE INTO event_equivalence_aliases VALUES (?,?,?,?)',(old,target,'Same explicit CYP member+same exact amino-acid mutations/native taxon/named compounds after removing numbered-label suffix; raw claims preserved.',json.dumps(ev,ensure_ascii=False)))
   c.execute('UPDATE catalytic_claims SET event_id=? WHERE event_id=?',(target,old));c.execute('DELETE FROM structural_novelty_review WHERE event_id=?',(old,));c.execute('DELETE FROM event_scope_audit WHERE event_id=?',(old,));c.execute('DELETE FROM catalytic_events WHERE event_id=?',(old,))
 # Name-based comparison does not establish graph-equivalence or novelty.
 old=list(csv.DictReader(BASE.open(),delimiter='\t'));old_sha=sha(BASE)
 for ev in c.execute('SELECT * FROM catalytic_events').fetchall():
  hits=[r['event_id'] for r in old if (enzyme(r['enzyme']),organism(r['source_organism']),compound(r['substrate']),compound(r['product']))==(enzyme(ev['enzyme']),organism(ev['native_source']),compound(ev['substrate']),compound(ev['direct_product']))]
  c.execute('INSERT OR REPLACE INTO structural_novelty_review VALUES (?,?,?,?)',(ev['event_id'],'EXISTING_V08_NAMED_PAIR_CANDIDATE' if hits else 'NO_EXACT_NAMED_MATCH_GRAPH_NOVELTY_UNRESOLVED',';'.join(hits),'No graph-certified novelty claimed; named matches need chemical/construct identity confirmation.'))
 # Recheck all formal claim evidence, foreign keys and negative/source-HOLD exclusion.
 source={};replay_errors=[]
 for e in c.execute('SELECT DISTINCT e.* FROM catalytic_claim_evidence x JOIN verbatim_evidence e USING(evidence_id)'):
  p=Path(e['source_path']);key=str(p)
  if key not in source:source[key]=(p.read_text(errors='replace'),sha(p))
  raw,h=source[key]
  if h!=e['source_sha256'] or raw[e['start_offset']:e['end_offset']]!=e['original_quote_imported']:replay_errors.append(e['evidence_id'])
 bad=c.execute("SELECT COUNT(*) FROM catalytic_claims q JOIN facts f USING(fact_id) WHERE f.source_identity_hold=1 OR f.kind='CATALYTIC_NEGATIVE'").fetchone()[0]
 missingroles=c.execute('SELECT COUNT(*) FROM (SELECT q.claim_id,count(distinct e.evidence_role) n FROM catalytic_claims q LEFT JOIN catalytic_claim_evidence e USING(claim_id) GROUP BY q.claim_id HAVING n<5)').fetchone()[0]
 c.commit();integrity=c.execute('PRAGMA integrity_check').fetchone()[0];fk=c.execute('PRAGMA foreign_key_check').fetchall();assert integrity=='ok' and not fk and not bad and not missingroles and not replay_errors
 c.execute('INSERT OR REPLACE INTO dataset_metadata VALUES (?,?)',('formal_dataset_name',json.dumps('PCYPCatDB evidence-qualified catalytic events, limited Silver, independent release',ensure_ascii=False)))
 c.execute('INSERT OR REPLACE INTO dataset_metadata VALUES (?,?)',('formal_review_origin',json.dumps('User-authorized AI-assisted source review; inherited human audit is not individual fact signoff.',ensure_ascii=False)))
 c.executescript('CREATE VIEW IF NOT EXISTS admitted_catalytic_events AS SELECT * FROM catalytic_events;CREATE VIEW IF NOT EXISTS admitted_catalytic_claims AS SELECT * FROM catalytic_claims;')
 statecounts=dict(c.execute('SELECT state,count(*) FROM conversion_tasks GROUP BY state').fetchall());n=c.execute('SELECT COUNT(*) FROM catalytic_events').fetchone()[0];nc=c.execute('SELECT COUNT(*) FROM catalytic_claims').fetchone()[0]
 validation={'all_observations_dispositioned':sum(statecounts.values())==c.execute('SELECT COUNT(*) FROM facts').fetchone()[0],'all_observation_count':c.execute('SELECT COUNT(*) FROM facts').fetchone()[0],'original_observation_count':4235,'task_states':statecounts,'formal_events_in_new_independent_db':n,'formal_claims':nc,'integrity_check':integrity,'foreign_key_errors':fk,'forbidden_quarantined_or_negative_claims':bad,'claims_missing_five_evidence_roles':missingroles,'formal_quote_replay_errors':replay_errors,'event_aliases':c.execute('SELECT COUNT(*) FROM event_equivalence_aliases').fetchone()[0],'withheld_final_identity_records':c.execute('SELECT COUNT(*) FROM withheld_conversion_history').fetchone()[0],'primary_identity_statuses':dict(c.execute('SELECT status,count(*) FROM final_source_identity_audit GROUP BY status').fetchall()),'v08_snapshot_readonly_sha256':old_sha,'new_v08_event_count':0,'Gold_admission':0,'chemical_graph_novelty_verified':False,'individual_human_fact_signoff_inferred':False}
 put(O/'FINAL_VALIDATION.json',validation)
 for table,name in [('conversion_tasks','MASTER_EVENT_CONVERSION_DECISIONS.tsv'),('catalytic_events','FORMAL_EVENTS_LIMITED_SILVER.tsv'),('catalytic_claims','FORMAL_CLAIMS_LIMITED_SILVER.tsv'),('catalytic_claim_evidence','FORMAL_CLAIM_EVIDENCE_LINKS.tsv'),('structural_novelty_review','V08_NAMED_MATCH_NOT_CHEMICAL_NOVELTY.tsv'),('final_source_identity_audit','PRIMARY_SOURCE_IDENTITY_AUDIT.tsv'),('event_equivalence_aliases','EVENT_EQUIVALENCE_ALIASES.tsv'),('event_scope_audit','EVENT_SCOPE_AUDIT.tsv')]:export(c,table,O/name)
 
 if c.execute("SELECT name FROM sqlite_master WHERE name='science_hold_resolution_tasks'").fetchone():
  export(c,'source_fact_lineage_crosswalk',O/'SOURCE_FACT_ID_CROSSWALK_1894.tsv');export(c,'science_hold_resolution_tasks',O/'SCIENCE_HOLD_RESOLUTION_475.tsv');export(c,'supplementary_field_bindings',O/'SUPPLEMENTAL_FIELD_BINDINGS.tsv')
 if c.execute("SELECT name FROM sqlite_master WHERE name='source_versions'").fetchone():
  export(c,'source_versions',O/'SOURCE_VERSIONS.tsv');export(c,'recovered_fact_lineage',O/'RECOVERED_FACT_LINEAGE.tsv')
 c.close()
 usage_paths=[O/'API_USAGE.jsonl',O/'source_recovery/extraction/API_USAGE.jsonl']
 us=[json.loads(x)['usage'] for up in usage_paths if up.exists() for x in up.read_text().splitlines() if x.strip()];h=sum(u.get('prompt_cache_hit_tokens',0) for u in us);m=sum(u.get('prompt_cache_miss_tokens',u.get('prompt_tokens',0)-u.get('prompt_cache_hit_tokens',0)) for u in us);out=sum(u.get('completion_tokens',0) for u in us);cost={'tokens':sum(u.get('total_tokens',0) for u in us),'CNY_estimate_interval':[(h*.02+m+out*4)/1e6,(h*.04+m*2+out*8)/1e6],'price_source':'https://api-docs.deepseek.com/zh-cn/quick_start/pricing/','price_snapshot_date':'2026-11-02','invoice_authoritative':True};put(O/'COST_ESTIMATE.json',cost)
 (O/'README.md').write_text(f'''# PCYPCatDB 新独立催化事件库\n\n用户于2026-11-03授权正式转换。全部{sum(statecounts.values())}条观察已处置（原4235条及追加的独立来源版本），正式限定Silver事件{n}条、Claim {nc}条。这里的正式状态属于新独立数据库，不代表原v0.8已新增，也不证明均是化学去重后的新功能。\n\n原人工审核是论文/来源审计批准，原始PENDING/NO与HOLD永久保留在继承表。本次追加AI辅助原文审查、第二次语义质疑、成员/天然来源/实际底物/直接命名产物/同一实验证据和主文身份校验。明确记录用户应用授权，不冒称每条事实曾被独立人工签核。\n\n事件等级SILVER_LIMITED；实验构建体精确验证=N，完整化学图验证=N，非Gold。范围分支经保守复核：胆固醇侧链CYP125/142属于降解，CYP152K6的天然生物合成归属保留未知，不冒充天然产物核心集。每条限定和原文Evidence链接可回溯，AI解释与原文分开。已知错误来源、阴性、背景、组合终点及未定结构不强行转阳性。\n\n仅清理明确数字化合物标签与相同CYP成员/精确突变集合的名称重复，原Claim保留。v0.8对照只表示名称匹配线索，不是分子图等价或创新性证明。\n\n文件：新SQLite；FORMAL_EVENTS_LIMITED_SILVER.tsv；FORMAL_CLAIMS_LIMITED_SILVER.tsv；原文链接；4235条总决定表；主文身份与等价映射；校验、费用及SHA256。旧人工审计库、v0.8和Gold/G6不改动。\n''')
 extras=[]
 for src in [O/'SOURCE_VERSION_INTEGRATION.json',O/'source_recovery/PROGRESS.json',O/'source_recovery/UNAVAILABLE_CORRECT_PRIMARY_DOI.tsv',O/'source_recovery/UNAVAILABLE_CORRECT_PRIMARY_DOI.txt',O/'source_recovery/supplements/SI_FETCH_REGISTER.json',O/'MATERIAL_RECOVERY_STATUS.json',O/'FOLLOWUP_STOP_CONDITIONS.json',O/'FORMAL_SOURCE_SELECTION_QC.json',O/'source_recovery/SELECTION_REPAIR_PROVENANCE.json',O/'hold_resolution_20261103/PHASE_RESULT.json',O/'hold_resolution_20261103/new_materials/CURRENT_ASSAY_SELECTION_REPAIR.json']:
  if src.exists():
   dest=O/('SOURCE_RECOVERY_'+src.name) if src.parent.name=='source_recovery' else src
   if dest!=src:dest.write_bytes(src.read_bytes())
   extras.append(dest)
 files=list(dict.fromkeys([DB,*O.glob('*.tsv'),O/'README.md',O/'FINAL_VALIDATION.json',O/'COST_ESTIMATE.json']+extras));put(O/'SHA256.json',{str(f.relative_to(O)):sha(f) for f in files})
 z=R/'outputs/PCYPCatDB_formal_event_conversion_delivery_20261103.zip'
 with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED) as outzip:
  for f in files+[O/'SHA256.json']:outzip.write(f,str(f.relative_to(O)))
 with zipfile.ZipFile(z) as zz:assert zz.testzip() is None
 put(O/'RUN_STATE.json',{'state':'COMPLETE_DELIVERED_WITH_EXPLICIT_HOLD_AND_LIMITS','delivery_zip':str(z),'updated_at_unix':time.time()});print(json.dumps(validation,ensure_ascii=False));print(z)
def read_json(s):return json.loads(s)
if __name__=='__main__':main()
