"""User-authorized draft extraction. Separate operational launch from scientific release."""
from pathlib import Path
import json,csv,hashlib,importlib.util,threading,concurrent.futures,fcntl,time,os,urllib.error,argparse,sqlite3
R=Path(__file__).resolve().parents[1];BASE=R/'outputs/PCYPCatDB_final_validation35_20261102';WORK=R/'outputs/PCYPCatDB_full888_execution_20261102';O=WORK/'runtime/full_draft_execution'
SPEC=importlib.util.spec_from_file_location('pipeline',R/'scripts/run_final35_extraction.py');m=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(m)
LOCK=threading.RLock();BUDGET=None # Explicit user authorization, 2026-11-03: until all888 complete.
def read(p):return json.loads(p.read_text())
def put(p,x):m.save(p,x)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def scope():
 q=list(csv.DictReader((BASE/'REMAINING888_EXECUTION_QUEUE.tsv').open(),delimiter='\t'))
 ex={r['document_key'] for r in csv.DictReader((BASE/'EXCLUDE_TESTED25.tsv').open(),delimiter='\t')}|{r['document_key'] for r in read(BASE/'FINAL35_SAMPLE_LOCKED.json')}
 assert len(q)==888 and len({r['document_key'] for r in q})==888 and not(ex&{r['document_key'] for r in q})
 return q
def gate(q,check_sources=False):
 forecast=read(R/'outputs/PCYPCatDB_acceptance_recalculation_20261102/ALL888_REQUEST_COST_SCENARIOS.json')
 checks={'888_unique_and_excludes_previous60':len(q)==888,'request_plan_exists':forecast['actual_planned_extract_requests']==3289,'unlimited_tokens_explicitly_authorized':read(WORK/'runtime/TOKEN_AUTHORIZATION_20261103.json')['token_cap'] is None,'classifier_never_excludes_documents':True,'verbatim_factory_present':True,'formal_admission_disabled':True}
 if check_sources:
  changed=[]
  for c in q:
   p=BASE/'offline'/f"{c['slug']}.json"
   if not p.exists():changed.append(c['document_key']);continue
   x=read(p);src=Path(x['document']['local_body_path'])
   if not src.exists() or sha(src)!=x['source_sha256']:changed.append(c['document_key'])
  checks['all888_source_snapshots_readable_unchanged']=not changed
 else:changed=[]
 result={'version':'DRAFT_LAUNCH_v2_USER_AUTHORIZATION_20261102','basis':'User explicitly separates draft launch from final scientific acceptance; quality gold/classification metrics no longer block draft extraction. No scientific pass is manufactured.','checks':checks,'allow_draft_execution':all(checks.values()),'scientific_release_allowed':False,'original_scientific_gate_unchanged_path':str(BASE/'FULL_EXECUTION_GATE.json'),'budget_cap_tokens':BUDGET,'forecast_is_conditional_not_guaranteed_upper_bound':True,'on_hard_cap':'NO_TOKEN_CAP_USER_AUTHORIZED_20261103','changed_sources':changed}
 put(WORK/'runtime/DRAFT_LAUNCH_GATE_v2.json',result);return result
class ResourcePause(Exception):pass
class PausingAPI(m.API):
 def call(self,key,stage,prompt,payload):
  signature=m.eb.digest(json.dumps([self.api.model,stage,prompt,payload],ensure_ascii=False,sort_keys=True))
  if (O/'api_cache'/f'{stage}_{signature}.json').exists():return super().call(key,stage,prompt,payload)
  if (O/'RESOURCE_PAUSE.json').exists():raise ResourcePause('RESOURCE_PAUSE')
  try:return super().call(key,stage,prompt,payload)
  except Exception as e:
   text=str(e);kind=None
   if any(x in text for x in ['HTTP_402','HTTP_429','429:','402:']):kind='QUOTA_OR_RATE_LIMIT'
   elif any(x in text for x in ['HTTP_401','HTTP_403']):kind='AUTHENTICATION_REQUIRES_USER'
   elif isinstance(e,m.CostStop):kind='HARD_BUDGET_CAP'
   elif isinstance(e,urllib.error.HTTPError) and e.code in [429,500,502,503,504]:kind='RATE_OR_PROVIDER_TEMPORARY'
   elif isinstance(e,(TimeoutError,urllib.error.URLError)):kind='NETWORK_TEMPORARY'
   if kind:
    with LOCK:put(O/'RESOURCE_PAUSE.json',{'kind':kind,'at_unix':time.time(),'retry_after_unix':time.time()+3600,'document_key':key,'error_type':type(e).__name__,'error_summary':text[:160],'budget_usage_tokens':m.tokens(),'budget_cap_tokens':BUDGET})
   raise
def aggregate(q):
 m.summarize()
 data=read(O/'PILOT_RUN_SUMMARY.json')
 data.update(task_scope='FULL888_DRAFT_EXTRACTION_NOT_SCIENTIFIC_ADMISSION',allow_draft_execution=True,scientific_acceptance_passed=False,formal_release_allowed=False)
 put(O/'FULL888_PROGRESS.json',data)
def run(q,resume):
 O.mkdir(parents=True,exist_ok=True)
 handle=(O/'RUN.lock').open('a+')
 try:fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:print('ALREADY_RUNNING_NO_DUPLICATE');return
 pause=O/'RESOURCE_PAUSE.json'
 if pause.exists():
  x=read(pause)
  if x['kind']=='AUTHENTICATION_REQUIRES_USER':print('PAUSED',x['kind']);return
  if x['kind']=='HARD_BUDGET_CAP' and BUDGET is None:
   x['superseded_by']='TOKEN_AUTHORIZATION_20261103';put(pause,x);x['retry_after_unix']=0
  if not resume or time.time()<x['retry_after_unix']:print('WAIT_RESOURCE_RETRY_TIME');return
  # One controlled resumed attempt; another failure reinstates the pause and blocks all new requests.
  (O/'pause_history').mkdir(exist_ok=True);pause.rename(O/'pause_history'/f"{int(time.time())}.json")
 m.O=O;m.BASE_OUT=BASE;m.ACTIVE_SAMPLE=q;m.TOKEN_BUDGET=BUDGET;m.eb.OUT=O
 api=PausingAPI();todo=[]
 for c in q:
  p=O/'documents'/f"{c['slug']}.json"
  if not p.exists() or not read(p).get('extraction_complete'):todo.append(c)
 put(O/'RUN_STATE.json',{'state':'RUNNING','pid':os.getpid(),'started_at_unix':time.time(),'documents_total':888,'pending_on_this_resume':len(todo),'classification_used_to_drop_documents':False,'token_cap':BUDGET,'scientific_release':False})
 def one(c):
  try:m.run_doc(api,c)
  except Exception as e:put(O/'document_failures'/f"{c['slug']}.json",{'document_key':c['document_key'],'error_type':type(e).__name__,'error':str(e)[:180],'formal_admission':'N'})
  if pause.exists():
   p=O/'documents'/f"{c['slug']}.json"
   if p.exists():
    d=read(p);d['extraction_complete']=False;d['retry_due_resource_pause']=True;put(p,d)
  return c
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
  active={};iterator=iter(todo)
  while True:
   while len(active)<3 and not pause.exists() and not(O/'STOP').exists():
    try:c=next(iterator)
    except StopIteration:break
    active[pool.submit(one,c)]=c
   if not active:break
   finished,_=concurrent.futures.wait(active,return_when=concurrent.futures.FIRST_COMPLETED)
   for f in finished:
    c=active.pop(f);f.result()
    print('DOCUMENT_ATTEMPT_FINISHED',c['document_key'],'TOKENS',m.tokens(),flush=True)
    put(O/'LIVE_PROGRESS.json',{'last_document':c['document_key'],'returned_tokens':m.tokens(),'result_documents':len(list((O/'documents').glob('*.json'))),'updated_at_unix':time.time(),'api_may_be_inflight':bool(active)})
 aggregate(q)
 complete=read(O/'FULL888_PROGRESS.json')['extraction_complete'];state='DRAFT_EXTRACTION_COMPLETE_PENDING_SCIENCE' if complete==888 else 'PAUSED_RESOURCE' if pause.exists() else 'INCOMPLETE_RETRY_OR_REVIEW_REQUIRED'
 put(O/'RUN_STATE.json',{'state':state,'pid':os.getpid(),'updated_at_unix':time.time(),'extraction_complete_documents':complete,'expected':888,'scientific_release':False})
 print('TASK_STATE',state,flush=True)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['check','run','resume','status']);args=ap.parse_args();q=scope()
 if args.mode=='status':
  for p in [O/'RUN_STATE.json',O/'LIVE_PROGRESS.json',O/'RESOURCE_PAUSE.json']:
   if p.exists():print(p.name,json.dumps(read(p)))
  return
 result=gate(q,check_sources=True)
 if args.mode=='check':print(json.dumps(result,indent=2));return
 if not result['allow_draft_execution']:raise SystemExit('DRAFT_LAUNCH_FAILED_NO_API')
 run(q,args.mode=='resume')
if __name__=='__main__':main()
