"""Single-process, resumable original-source review dispatcher. No rule-based science."""
import argparse,datetime,fcntl,hashlib,json,os,sqlite3,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];STATE=ROOT/'work/publication_v1_runner';STATE.mkdir(exist_ok=True)
CODEX='/Applications/ChatGPT.app/Contents/Resources/codex-cli/CodexCLI.app/Contents/MacOS/codex'
def save(name,data):
 p=STATE/name;t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(data,ensure_ascii=False,indent=2));os.replace(t,p)
def queue():
 ptr=json.loads((ROOT/'data/curation/publication_v1/current.json').read_text());c=sqlite3.connect(ROOT/ptr['database']);c.row_factory=sqlite3.Row
 items={r['document_key']:dict(r) for r in c.execute('select * from scientific_paper_queue888 where facts_without_explicit_source_decisions>0')}
 for r in c.execute('select document_key from ai_audit_paper_result p where not exists(select 1 from ai_fact_candidate f where f.document_key=p.document_key)'):
  items.setdefault(r[0],{'document_key':r[0],'zero_fact_screen':True})
 for r in c.execute('select * from paper_queue where pending_events>0'):items.setdefault(r['paper_id'],{'document_key':r['paper_id'],'legacy_event_review':True})
 c.close();return sorted(items.values(),key=lambda x:(not x['document_key'].startswith('PMID:'),x['document_key']))
def main():
 p=argparse.ArgumentParser();p.add_argument('--once',action='store_true');p.add_argument('--queue-only',action='store_true');args=p.parse_args()
 if args.queue_only:save('queue.json',queue());print(len(queue()));return
 lock=open(STATE/'runner.lock','a+')
 try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:print('Existing live runner owns lock');return
 lock.seek(0);lock.truncate();lock.write(str(os.getpid()));lock.flush()
 history_path=STATE/'attempts.json';history=json.loads(history_path.read_text()) if history_path.exists() else {}
 while not (STATE/'STOP').exists():
  candidates=queue();save('queue.json',candidates)
  if not candidates:
   save('status.json',{'state':'QUEUE_EXHAUSTED_REQUIRES_FULL_ACCEPTANCE_NOT_AUTOMATIC_COMPLETION','pid':os.getpid()});return
  task=min(candidates,key=lambda x:history.get(x['document_key'],{}).get('last_attempt',0));doc=task['document_key'];stamp=str(time.time_ns());log=STATE/(stamp+'.jsonl')
  prompt=(ROOT/'scripts/publication_v1/continuous_review_prompt.md').read_text()+'\n本轮指定论文：'+doc+'\n队列上下文：'+json.dumps(task,ensure_ascii=False)
  cmd=[CODEX,'exec','--skip-git-repo-check','--approve-for-me','--json','-C',str(ROOT),'-']
  save('status.json',{'state':'STARTING_REAL_SOURCE_REVIEW','pid':os.getpid(),'document_key':doc,'log':str(log),'updated_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()})
  try:
   with log.open('w') as out:
    env=os.environ.copy();env['PATH']=str(ROOT/'scripts/publication_v1/bin')+os.pathsep+env.get('PATH','/usr/bin:/bin')
    child=subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=out,stderr=subprocess.STDOUT,cwd=ROOT,env=env)
    save('status.json',{'state':'RUNNING_REAL_SOURCE_REVIEW','pid':os.getpid(),'child_pid':child.pid,'document_key':doc,'log':str(log)})
    child.communicate(prompt.encode(),timeout=7200);code=child.returncode
  except subprocess.TimeoutExpired:
   child.terminate();child.wait(timeout=30);code=124
  except Exception as e:
   code=-1;save('last_error.json',{'document_key':doc,'error':str(e)})
  history[doc]={'last_attempt':time.time(),'returncode':code,'log':str(log)};save('attempts.json',history)
  save('status.json',{'state':'REVIEW_PROCESS_ENDED_NOT_SCIENTIFIC_COMPLETION','pid':os.getpid(),'document_key':doc,'returncode':code,'log':str(log)})
  if args.once:return
  # An authentication/service failure must not create an unbounded fast retry loop.
  time.sleep(600 if code else 5)
if __name__=='__main__':main()
