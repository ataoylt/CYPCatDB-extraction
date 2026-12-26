"""Source lineage crosswalk + full scientific-HOLD targeted evidence rebinding.
No overwriting signed audit or unquarantining wrong-source facts.
"""
from pathlib import Path
import json,sqlite3,hashlib,collections,re,fcntl,time,concurrent.futures,importlib.util,unicodedata
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_formal_event_conversion_20261103';W=O/'hold_resolution_20261103';DB=O/'PCYPCatDB_evidence_qualified_events_v1.sqlite3';CORPUS=R/'outputs/PCYPCatDB_microbe_completion_20261103'
def mod(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
m=mod('conversion',R/'scripts/convert_reviewed_events.py');v=mod('finalizer',R/'scripts/finalize_reviewed_events.py')
def read(p):return json.loads(p.read_text())
def put(p,x):m.put(p,x)
def canon(s):return re.sub(r'\s+',' ',unicodedata.normalize('NFKC',s).casefold()).strip()
def fields(c,fid):return {r['field_name']:r['interpreted_value'] for r in c.execute('SELECT * FROM fact_fields WHERE fact_id=?',(fid,))}
def sig(c,fid,kind):
 d=fields(c,fid)
 if not all(d.get(k) for k in ['enzyme','substrate','product']):return None
 return (kind,*[canon(d.get(k,'')) for k in ['enzyme','substrate','product','construct','polarity']])
def initialize(c):
 c.executescript('''CREATE TABLE IF NOT EXISTS source_fact_lineage_crosswalk(old_fact_id TEXT PRIMARY KEY REFERENCES facts(fact_id),old_document_key TEXT NOT NULL,recovered_document_versions_json TEXT NOT NULL,candidate_new_fact_ids_json TEXT NOT NULL,mapping_status TEXT NOT NULL,reason TEXT NOT NULL,old_quarantine_retained INTEGER NOT NULL CHECK(old_quarantine_retained=1));CREATE TABLE IF NOT EXISTS science_hold_resolution_tasks(fact_id TEXT PRIMARY KEY REFERENCES facts(fact_id),priority INTEGER NOT NULL,gap_categories_json TEXT NOT NULL,initial_reason TEXT NOT NULL,state TEXT NOT NULL,attempts INTEGER NOT NULL DEFAULT 0,result_json TEXT);CREATE TABLE IF NOT EXISTS supplementary_field_bindings(binding_id INTEGER PRIMARY KEY,fact_id TEXT NOT NULL REFERENCES facts(fact_id),field_role TEXT NOT NULL,evidence_id INTEGER NOT NULL REFERENCES verbatim_evidence(evidence_id),interpretation TEXT NOT NULL,review_basis TEXT NOT NULL,original_human_audit_unchanged INTEGER NOT NULL CHECK(original_human_audit_unchanged=1),UNIQUE(fact_id,field_role,evidence_id));''')
 scope=W/'INITIAL_SCOPE_LOCKED.json'
 if scope.exists():return read(scope)
 versions=collections.defaultdict(list)
 for r in c.execute('SELECT * FROM source_versions'):versions[r['base_document_key']].append(r['versioned_document_key'])
 newbyversion=collections.defaultdict(list)
 for r in c.execute('SELECT f.* FROM facts f JOIN recovered_fact_lineage l USING(fact_id)'):newbyversion[r['document_key']].append(dict(r))
 old=list(c.execute('SELECT * FROM facts WHERE source_identity_hold=1'));assert len(old)==1894
 for f in old:
  vs=versions.get(f['document_key'],[]);s=sig(c,f['fact_id'],f['kind']);matches=[]
  if s:
   for vk in vs:
    matches += [n['fact_id'] for n in newbyversion[vk] if s==sig(c,n['fact_id'],n['kind'])]
  status='NO_CORRECT_PRIMARY_VERSION_AVAILABLE' if not vs else 'EXACT_FIELD_TUPLE_CANDIDATE_NOT_SOURCE_EQUIVALENCE' if matches else 'CORRECT_PRIMARY_RECOVERED_NO_EXPERIMENT_EQUIVALENCE'
  reason='Wrong old source remains invalid. Same PMID or title is paper lineage, not proof that old observation describes the same experiment. A candidate tuple is not a signed equivalence.'
  c.execute('INSERT OR IGNORE INTO source_fact_lineage_crosswalk VALUES (?,?,?,?,?,?,1)',(f['fact_id'],f['document_key'],json.dumps(vs),json.dumps(matches),status,reason))
 science=list(c.execute("SELECT f.*,t.reason,t.review_json,t.peer_json FROM facts f JOIN conversion_tasks t USING(fact_id) WHERE t.state='HOLD' AND t.route='SOURCE_SEMANTIC_REVIEW' AND f.source_identity_hold=0"));assert len(science)==475
 priority=[]
 for f in science:
  r=json.loads(f['review_json'] or '{}');p=json.loads(f['peer_json'] or '{}');pr=1 if r.get('decision')=='SUPPORTED_LIMITED_SILVER' and p.get('decision')=='CONFIRM_LIMITED_SILVER' else 2
  if pr==1:priority.append(f['fact_id'])
  why=f['reason'];tags=[]
  for tag,terms in [('SOURCE_IDENTITY',['SOURCE_IDENTITY','PRIMARY_SOURCE']),('NATIVE_SOURCE_OR_MEMBER',['native_source','enzyme','NATIVE_SOURCE','MEMBER']),('DIRECT_PRODUCT_IDENTITY',['product','PRODUCT','CHEMICAL']),('SUBSTRATE_IDENTITY',['substrate','SUBSTRATE']),('SAME_EXPERIMENT_OR_POLARITY',['SECOND_REVIEW','FIRST_REVIEW','SCIENCE_CHECK','linkage'])]:
   if any(t in why for t in terms):tags.append(tag)
  if not tags:tags=['TARGETED_PRIMARY_REVIEW']
  c.execute('INSERT OR IGNORE INTO science_hold_resolution_tasks VALUES (?,?,?,?,?,0,NULL)',(f['fact_id'],pr,json.dumps(tags),why,'PENDING'))
 assert len(priority)==98
 c.commit();result={'old_source_isolation_rows':1894,'scientific_HOLD_rows':475,'priority_second_confirmed':98,'no_field_evidence_other_HOLD':5,'priority_fact_ids':priority,'source_crosswalk_counts':dict(c.execute('SELECT mapping_status,count(*) FROM source_fact_lineage_crosswalk GROUP BY mapping_status').fetchall()),'scope_is_pinned_not_reselected_on_resume':True};put(scope,result);return result

def offline(key):
 slug=hashlib.sha256(key.encode()).hexdigest()[:20];p=O/'versioned_offline'/f'{slug}.json'
 if not p.exists():p=CORPUS/'offline'/f'{slug}.json'
 return read(p)
def expanded_payload(c,fs):
 p=m.payload(c,fs);x=offline(fs[0]['document_key']);ps=x['paragraphs'];by={r['id']:r for r in ps};known={r['id'] for r in p['paragraphs']};extra=[];tokens=set()
 for f in fs:
  d=fields(c,f['fact_id']);r=json.loads(f.get('review_json') or '{}')
  for s in [d.get('enzyme',''),d.get('source_taxon',''),r.get('native_source','')]:
   tokens|={t.casefold() for t in re.findall(r'CYP\d+[A-Za-z]*\d*|\b[A-Z][a-z]{4,}\s+[a-z][a-z-]{3,}\b',s)}
 scored=[]
 for para in ps:
  if para['id'] in known or para['section']=='REFERENCES' or para['material_type']!='PRIMARY_BODY':continue
  text=para['text'].casefold();hits=sum(t in text for t in tokens);role=para['role'];score=hits*4+(2 if role=='METHOD_CONTEXT' else 0)+(1 if role=='ENTITY_CONTEXT' else 0)
  if hits and score>0:scored.append((score,para))
 total=0
 for score,para in sorted(scored,key=lambda a:-a[0]):
  if total+len(para['text'])>8000:continue
  if m.api_module.digest(Path(para['source_path']).read_bytes())!=para['source_sha256']:raise ValueError('ADDITIONAL_CONTEXT_SOURCE_CHANGED')
  p['paragraphs'].append({'id':para['id'],'text':para['text']});extra.append(para['id']);total+=len(para['text'])
  if len(extra)>=6:break
 p['evidence_repair_basis']={'new_context_paragraph_ids':extra,'note':'New binding to existing original paragraphs, not new human fact signoff. Paper classification and complete experiment identity remain separate.'}
 return p,x

def work(fs,api):
 c=m.connect();p,x=expanded_payload(c,fs);c.close();key=hashlib.sha256(json.dumps([f['fact_id'] for f in fs]).encode()).hexdigest()[:20]
 try:
  r=api.call('hold_source_rebinding',m.PROMPT+' Prior HOLD may be a missing field binding. Use extra original context only when it explicitly links the native source/member/assay. Do not accept a species merely mentioned elsewhere or a different experiment. Numbered products/uncertain direct-product chemistry stay HOLD. Return every fact_id.',p)
  rows=r.get('reviews',[]);counts=collections.Counter(a.get('fact_id') for a in rows if isinstance(a,dict));reviews={a['fact_id']:a for a in rows if isinstance(a,dict) and counts[a.get('fact_id')]==1}
  passed=[r for fid,r in reviews.items() if fid in {f['fact_id'] for f in fs} and not m.local_gate(r,p)];peers={}
  if passed:
   rr=api.call('hold_binding_adversarial',m.VERIFY+' Explicitly check new field-to-paragraph associations; matching a literal species string is not proof it is this enzyme native source. Compare to human case limits.',dict(p,proposed_events=passed))
   rows=rr.get('reviews',[]);counts=collections.Counter(a.get('fact_id') for a in rows if isinstance(a,dict));peers={a['fact_id']:a for a in rows if isinstance(a,dict) and counts[a.get('fact_id')]==1}
  put(W/'review_groups'/f'{key}.json',{'fact_ids':[f['fact_id'] for f in fs],'reviews':reviews,'peers':peers,'extra_context':p['evidence_repair_basis']});return fs,reviews,peers,p,x,None
 except Exception as e:return fs,{}, {},p,x,type(e).__name__+':'+str(e)[:160]

def bind(c,f,r,p,x):
 by={a['id']:a for a in x['paragraphs']};changes=[]
 for role,ids in r['evidence_ids'].items():
  if role not in ['enzyme','native_source','substrate','product','linkage']:continue
  value=r.get('native_source' if role=='native_source' else role,'same experimental linkage')
  for pid in ids:
   exists=c.execute("SELECT e.evidence_id FROM verbatim_evidence e JOIN evidence_replay_audit a USING(evidence_id) WHERE e.fact_id=? AND e.paragraph_id=? AND a.replay_status='EXACT_SOURCE_SPAN_AND_HASH'",(f['fact_id'],pid)).fetchone()
   if exists:continue
   para=by.get(pid)
   if not para:raise ValueError('BINDING_ID_NOT_IN_SOURCE')
   source=Path(para['source_path']);raw=source.read_text(errors='replace');quote=raw[para['start']:para['end']]
   if quote!=para['text'] or m.api_module.digest(source.read_bytes())!=para['source_sha256']:raise ValueError('BINDING_SOURCE_REPLAY_FAILED')
   rowno=c.execute('SELECT COALESCE(MAX(import_row_number),0)+1 FROM verbatim_evidence').fetchone()[0];field='source_taxon' if role=='native_source' else role
   provenance={'origin':'ADDITIONAL_ORIGINAL_CONTEXT_BINDING_AI_REVIEWED_USER_AUTHORIZED','field':field,'interpretation':value,'paragraph':para,'human_fact_signoff_inherited':False}
   cur=c.execute('INSERT INTO verbatim_evidence(import_row_number,fact_id,document_key,field_name,paragraph_id,original_quote_imported,source_path,source_sha256,start_offset,end_offset,curator_interpretation,source_identity_hold,integrated_disposition,raw_json) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)',(rowno,f['fact_id'],f['document_key'],field,pid,quote,str(source),para['source_sha256'],para['start'],para['end'],value,0,'SUPPLEMENTAL_CONTEXT_BINDING_NOT_HUMAN_SIGNOFF',json.dumps(provenance,ensure_ascii=False)))
   eid=cur.lastrowid;c.execute('INSERT INTO evidence_replay_audit VALUES (?,?,?,?,1,?)',(eid,'EXACT_SOURCE_SPAN_AND_HASH',para['source_sha256'],quote,'NOT_PERFORMED_BY_IMPORT'));c.execute('INSERT INTO supplementary_field_bindings(fact_id,field_role,evidence_id,interpretation,review_basis,original_human_audit_unchanged) VALUES (?,?,?,?,?,1)',(f['fact_id'],role,eid,value,'Two explicit semantic checks plus original file offset/hash replay'));changes.append(eid)
 return changes

def report(c):
 for table,name in [('source_fact_lineage_crosswalk','SOURCE_FACT_ID_CROSSWALK_1894.tsv'),('science_hold_resolution_tasks','SCIENCE_HOLD_RESOLUTION_475.tsv'),('supplementary_field_bindings','SUPPLEMENTAL_FIELD_BINDINGS.tsv')]:
  q=c.execute('SELECT * FROM '+table);m.api_module.tsv(W/name,[dict(r) for r in q],fields=[k[0] for k in q.description])
 result={'scope':read(W/'INITIAL_SCOPE_LOCKED.json'),'resolution_states':dict(c.execute('SELECT state,count(*) FROM science_hold_resolution_tasks GROUP BY state').fetchall()),'priority98_states':dict(c.execute('SELECT state,count(*) FROM science_hold_resolution_tasks WHERE priority=1 GROUP BY state').fetchall()),'formal_events_current':c.execute('SELECT COUNT(*) FROM catalytic_events').fetchone()[0],'formal_claims_current':c.execute('SELECT COUNT(*) FROM catalytic_claims').fetchone()[0],'additional_source_bindings':c.execute('SELECT COUNT(*) FROM supplementary_field_bindings').fetchone()[0],'original_isolation_rows_remaining':c.execute('SELECT COUNT(*) FROM facts WHERE source_identity_hold=1').fetchone()[0],'updated_at_unix':time.time()};put(W/'PROGRESS.json',result);return result

def main():
 W.mkdir(exist_ok=True);lock=(W/'RUN.lock').open('a+')
 try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:print('ALREADY_RUNNING');return
 c=m.connect();initialize(c);api=m.API();m.api_module.OUT=O;bydoc=collections.defaultdict(list);identity={}
 pending=c.execute("SELECT f.*,t.review_json,t.peer_json,h.priority,h.initial_reason FROM science_hold_resolution_tasks h JOIN facts f USING(fact_id) JOIN conversion_tasks t USING(fact_id) WHERE h.state IN ('PENDING','RETRY_REQUIRED') ORDER BY h.priority,f.document_key,f.fact_id").fetchall()
 for row in pending:
  f=dict(row);reason=f['initial_reason']
  if reason in ['FINAL_PRIMARY_SOURCE_IDENTITY_NOT_CLOSED','NATIVE_SOURCE_NOT_CLOSED_DESPITE_MODEL_CHECKS','DIRECT_PRODUCT_REGIOCHEMICAL_IDENTITY_NOT_CLOSED']:
   c.execute("UPDATE science_hold_resolution_tasks SET state='HOLD_DECISIVE_SOURCE_OR_CHEMISTRY_REQUIRED',result_json=? WHERE fact_id=?",(json.dumps({'reason':reason,'same_paper_or_model_confirmation_not_enough':True}),f['fact_id']));continue
  key=f['document_key']
  if key not in identity:
   try:identity[key]=v.source_identity(key)
   except Exception as e:identity[key]={'status':'HOLD_SOURCE_IDENTITY_READ_ERROR','error':str(e)[:120]}
  if identity[key]['status'].startswith('HOLD_'):
   c.execute("UPDATE science_hold_resolution_tasks SET state='HOLD_PRIMARY_SOURCE_IDENTITY',result_json=? WHERE fact_id=?",(json.dumps(identity[key],ensure_ascii=False),f['fact_id']));continue
  bydoc[(f['priority'],key)].append(f)
 c.commit();groups=[a[i:i+4] for a in bydoc.values() for i in range(0,len(a),4)];report(c);api=m.API()
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
  active={};it=iter(groups)
  while True:
   while len(active)<3 and not(O/'RESOURCE_PAUSE.json').exists():
    try:g=next(it)
    except StopIteration:break
    active[pool.submit(work,g,api)]=g
   if not active:break
   done,_=concurrent.futures.wait(active,return_when=concurrent.futures.FIRST_COMPLETED)
   for job in done:
    active.pop(job);fs,reviews,peers,p,x,error=job.result()
    for f in fs:
     r=reviews.get(f['fact_id']);peer=peers.get(f['fact_id'],{});added=[]
     if r and not m.local_gate(r,p) and peer.get('decision')=='CONFIRM_LIMITED_SILVER' and not peer.get('critical_issues'):
      added=bind(c,f,r,p,x)
     c.execute('UPDATE science_hold_resolution_tasks SET attempts=attempts+1,result_json=? WHERE fact_id=?',(json.dumps({'review':r,'peer':peer,'new_evidence_ids':added,'error':error},ensure_ascii=False),f['fact_id']))
    c.commit();m.apply(c,fs,reviews,peers,p,error)
    for f in fs:
     actual=c.execute('SELECT state,reason FROM conversion_tasks WHERE fact_id=?',(f['fact_id'],)).fetchone();c.execute('UPDATE science_hold_resolution_tasks SET state=? WHERE fact_id=?',('RETRY_REQUIRED' if actual['state']=='RETRY_REQUIRED' else 'FORMAL_LIMITED_SILVER_PENDING_FINAL_CHECK' if actual['state']=='FORMAL_LIMITED_SILVER' else 'HOLD_OR_SPECIFIC_REJECTION_AFTER_TARGETED_REVIEW',f['fact_id']))
    c.commit();s=report(c);print(json.dumps({k:s[k] for k in ['resolution_states','priority98_states','formal_events_current','formal_claims_current','additional_source_bindings']},ensure_ascii=False),flush=True)
 result=report(c);assert c.execute('PRAGMA integrity_check').fetchone()[0]=='ok' and not c.execute('PRAGMA foreign_key_check').fetchall();c.close();put(W/'RUN_STATE.json',{'state':'PAUSED_RESOURCE' if (O/'RESOURCE_PAUSE.json').exists() else 'TARGETED_HOLD_PASS_FINISHED_PENDING_FINAL_VALIDATION','updated_at_unix':time.time()})
if __name__=='__main__':main()
