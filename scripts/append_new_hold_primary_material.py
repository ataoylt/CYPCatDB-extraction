"""Append new author-repository primary material without overwriting original audit."""
from pathlib import Path
import importlib.util,json,hashlib,subprocess,sys,time,fcntl
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_formal_event_conversion_20261103';REC=O/'source_recovery';N=O/'hold_resolution_20261103/new_materials'
def mod(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
c=mod('campaign',R/'scripts/complete_microbe_corpus.py');v=mod('finalizer',R/'scripts/finalize_reviewed_events.py');c.O=REC;c.RUN=REC/'extraction';v.C=REC
completed=REC/'ADDITIONAL_PRIMARY_PENDING.json'
if completed.exists() and c.read(completed).get('extraction_complete') and c.read(completed).get('processing_version')=='LINE_SECTION_V2':raise SystemExit('CURRENT_CORRECTED_SELECTION_ALREADY_COMPLETE_NO_REPEAT')
lock=(REC/'APPEND_PRIMARY_RUN.lock').open('a+')
try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
except BlockingIOError:raise SystemExit('ALREADY_RUNNING_NO_DUPLICATE')
pause=REC/'extraction/RESOURCE_PAUSE.json'
if pause.exists():
 status=c.read(pause)
 if any(code in status.get('reason','') for code in ['HTTP_401','HTTP_403']):raise SystemExit('AUTHENTICATION_REQUIRES_USER')
 if time.time()<status['retry_after_unix']:raise SystemExit('WAIT_RESOURCE_RETRY_TIME')
 pause.rename(REC/'extraction'/('pause_history_'+str(int(time.time()))+'.json'))
new=next(x for p in N.glob('*.json') if (x:=json.loads(p.read_text())).get('doi')=='10.1002/bit.26583');assert new['status'].startswith('DOWNLOADED')
slug=hashlib.sha256(b'PMID:29476632').hexdigest()[:20];pf=REC/'paper_results'/f'{slug}.json';prior=c.read(pf);paper=prior['paper']
if not prior.get('candidate'):
 hist=REC/'attempt_history'/f'{slug}_before_author_repository.json';c.put(hist,prior)
 material=c.body_file(paper,new['path']);assert material is not None
 result={'status':'RECOVERED_AUTHOR_UNIVERSITY_PRIMARY','path':new['path'],'resolved_url':new['resolved_url'],'sha256':new['sha256'],'prior_attempt_history':str(hist)}
 x={'paper':paper,'result':result,'material':material,'candidate':c.prepare(paper,material)};c.put(pf,x);identity=v.source_identity(paper['document_key']);assert not identity['status'].startswith('HOLD_'),identity;x['strict_primary_identity']=identity;x['recovery_disposition']='CORRECTED_PRIMARY_READY_FOR_NEW_VERSION_EXTRACTION';c.put(pf,x)
else:x=prior
q=x['candidate'];queue=c.read(REC/'EXTRACTION_QUEUE.json');queue=[a for a in queue if a['document_key']!=q['document_key']]+[q];c.put(REC/'EXTRACTION_QUEUE.json',queue)
m=c.M;m.O=REC/'extraction';m.BASE_OUT=REC;m.ACTIVE_SAMPLE=queue;m.TOKEN_BUDGET=None;m.eb.OUT=m.O;api=c.RecoverableAPI();m.run_doc(api,q);m.summarize()
rows=[c.read(p) for p in (REC/'paper_results').glob('*.json')];missing=[{'document_key':x['paper']['document_key'],'doi':x['paper'].get('doi',''),'patent_id':x['paper'].get('patent_id',''),'title':x['paper'].get('title',''),'reason':x['result'].get('reason',x.get('recovery_disposition','UNAVAILABLE'))} for x in rows if not x.get('candidate')]
c.tsv(REC/'UNAVAILABLE_CORRECT_PRIMARY_DOI.tsv',missing,['document_key','doi','patent_id','title','reason']);(REC/'UNAVAILABLE_CORRECT_PRIMARY_DOI.txt').write_text('\n'.join(sorted({r['doi'] for r in missing if r['doi']}))+'\n');c.put(REC/'PROGRESS.json',{'source_identity_tasks':15,'corrected_primary_identity_closed':len(queue),'corrected_versions_with_results':len(list((REC/'extraction/documents').glob('*.json'))),'unavailable_or_identity_still_open':len(missing),'state':'ADDITIONAL_AUTHOR_REPOSITORY_PRIMARY_EXTRACTED_PENDING_VERSION_INTEGRATION','updated_at_unix':time.time(),'original_human_audit_overwritten':False})
for script in ['integrate_recovered_event_versions.py','convert_reviewed_events.py','finalize_reviewed_events.py']:
 args=[sys.executable,str(R/'scripts'/script)]+(['run'] if script=='convert_reviewed_events.py' else []);subprocess.run(args,check=True)
