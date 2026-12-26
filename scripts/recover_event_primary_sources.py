"""Recover correct primary sources for identity HOLD; preserve wrong-source audit snapshots."""
from pathlib import Path
import importlib.util,json,hashlib,concurrent.futures,fcntl,time,collections
R=Path(__file__).resolve().parents[1];BASE=R/'outputs/PCYPCatDB_formal_event_conversion_20261103';O=BASE/'source_recovery'
def module(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
c=module('campaign',R/'scripts/complete_microbe_corpus.py');v=module('finalizer',R/'scripts/finalize_reviewed_events.py')
def put(p,x):c.put(p,x)
def read(p):return c.read(p)
def main():
 O.mkdir(exist_ok=True);lock=(O/'RUN.lock').open('a+')
 try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:print('ALREADY_RUNNING');return
 import sqlite3
 db=sqlite3.connect(BASE/'PCYPCatDB_evidence_qualified_events_v1.sqlite3');keys={r[0] for r in db.execute('SELECT document_key FROM source_identity_holds')}|{r[0] for r in db.execute("SELECT document_key FROM final_source_identity_audit WHERE status LIKE 'HOLD_%'")};db.close()
 plan=[d for d in read(c.O/'PAPER_PLAN.json') if d['document_key'] in keys];c.O=O;c.RUN=O/'extraction';c.RUN.mkdir(exist_ok=True);dl=c.configure_download();v.C=O
 put(O/'SCOPE.json',{'document_count':len(plan),'reason':'Original paper/source identity HOLD; wrong source observations remain quarantined, new versions separate.','token_cap':None,'formal_database_write':False})
 queue=[]
 def one(d):
  f=O/'paper_results'/f"{d['slug']}.json"
  if f.exists():return read(f)
  paper,result,material=c.retrieve(d,dl,d['slug']);q=c.prepare(paper,material) if material else None;x={'paper':paper,'result':result,'material':material,'candidate':q};put(f,x)
  if material:
   identity=v.source_identity(paper['document_key']);x['strict_primary_identity']=identity
   if identity['status'].startswith('HOLD_'):x['candidate']=None;x['recovery_disposition']='IDENTITY_STILL_HOLD'
   else:x['recovery_disposition']='CORRECTED_PRIMARY_READY_FOR_NEW_VERSION_EXTRACTION'
   put(f,x)
  return x
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
  for x in pool.map(one,plan):
   if x.get('candidate') and not x.get('strict_primary_identity',{}).get('status','HOLD_').startswith('HOLD_'):queue.append(x['candidate'])
   print('SOURCE_RECOVERY',x['paper']['document_key'],x['result']['status'],x.get('recovery_disposition','UNAVAILABLE'),flush=True)
 put(O/'EXTRACTION_QUEUE.json',queue);m=c.M;m.O=O/'extraction';m.BASE_OUT=O;m.ACTIVE_SAMPLE=queue;m.TOKEN_BUDGET=None;m.eb.OUT=m.O;api=c.RecoverableAPI()
 for q in queue:m.run_doc(api,q)
 if queue:m.summarize()
 rows=[read(f) for f in (O/'paper_results').glob('*.json')];missing=[{'document_key':x['paper']['document_key'],'doi':x['paper'].get('doi',''),'patent_id':x['paper'].get('patent_id',''),'title':x['paper'].get('title',''),'reason':x['result'].get('reason',x.get('recovery_disposition','UNAVAILABLE'))} for x in rows if not x.get('candidate')]
 c.tsv(O/'UNAVAILABLE_CORRECT_PRIMARY_DOI.tsv',missing,['document_key','doi','patent_id','title','reason']);(O/'UNAVAILABLE_CORRECT_PRIMARY_DOI.txt').write_text('\n'.join(sorted({x['doi'] for x in missing if x['doi']}))+'\n')
 put(O/'PROGRESS.json',{'source_identity_tasks':len(plan),'corrected_primary_identity_closed':len(queue),'corrected_versions_with_results':len(list((m.O/'documents').glob('*.json'))),'unavailable_or_identity_still_open':len(missing),'state':'CORRECTED_SOURCE_EXTRACTION_FINISHED_PENDING_VERSIONED_INTEGRATION','original_human_audit_overwritten':False,'formal_application':False,'updated_at_unix':time.time()})
if __name__=='__main__':main()
