"""Hourly resumable per-paper science review for matched user-supplied P450RDB PDFs."""
import csv,datetime as dt,fcntl,hashlib,json,os,re,subprocess
from collections import defaultdict
from pathlib import Path
import pymupdf

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'work/p450rdb_newpdf_20261118'
RUN=OUT/'runner';RUN.mkdir(parents=True,exist_ok=True)
CODEX='/Applications/ChatGPT.app/Contents/Resources/codex-cli/CodexCLI.app/Contents/MacOS/codex'
VERDICTS={'DIRECT_SUPPORTED','FUNCTIONAL_ONLY','SECONDARY_ONLY','NEGATIVE','MISATTRIBUTED','UNRESOLVED'}
REQUIRED={'source_id','document_key','pmid','doi','enzyme','substrates','products','scientific_verdict','scientific_basis','verbatim_pdf_excerpt','pdf_page','figure_or_table','method_and_controls','product_identity_basis','specific_gap','recommended_correction','pdf_sha256','reviewer_type','human_verdict','formal_admission'}
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write_json(p,x):
 t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n');os.replace(t,p)
def norm(s):return re.sub(r'\s+',' ',s).strip().casefold()
def jobs():
 m=json.load(open(OUT/'PDF_MATCH_MANIFEST.json'))['files'];rows=[json.loads(s) for s in open(OUT/'P450RDB_NEWPDF_SOURCE_EVIDENCE_CANDIDATES.jsonl')]
 extension_manifest=OUT/'FULL_SOURCE_EXTENSION_MANIFEST.json'
 extension_rows=OUT/'FULL_SOURCE_EXTENSION_EVIDENCE_CANDIDATES.jsonl'
 if extension_manifest.exists() and extension_rows.exists():
  m+=json.load(open(extension_manifest))['papers']
  rows += [json.loads(s) for s in open(extension_rows)]
 second=ROOT/'work/p450rdb_zip2_20261119'
 if (second/'PDF_MATCH_MANIFEST.json').exists() and (second/'SOURCE_EVIDENCE_CANDIDATES.jsonl').exists():
  m+=json.load(open(second/'PDF_MATCH_MANIFEST.json'))['files']
  rows += [json.loads(s) for s in open(second/'SOURCE_EVIDENCE_CANDIDATES.jsonl')]
 by=defaultdict(list)
 for r in rows:by[r['document_key']].append(r)
 result=[(next(iter(x['matched_missing_keys'])),x,by[next(iter(x['matched_missing_keys']))]) for x in m if x['match_status']=='UNIQUE']
 assert len({key for key,_,_ in result})==len(result), 'duplicate paper keys'
 assert all(rows for _,_,rows in result), 'paper without source rows'
 return result
def slug(key):return hashlib.sha256(key.encode()).hexdigest()[:16]
def output(key):return OUT/f'P450RDB_REVIEW_{slug(key)}.jsonl'
def sync_formal_source_layer():
 """Bring completed PDF extractions into the unique v1.0 source/Claim layer."""
 for script in ('p450rdb_sync_source_layer.py','p450rdb_formalize_zip_plant.py',
                'p450rdb_bridge_original_claims.py','p450rdb_reconcile_zip_routes.py'):
  run=subprocess.run([os.sys.executable,str(ROOT/'scripts'/script)],cwd=ROOT,capture_output=True,text=True)
  with (RUN/'source_sync.log').open('a') as log:
   log.write(json.dumps({'script':script,'returncode':run.returncode,'stdout':run.stdout[-3000:],'stderr':run.stderr[-3000:],'utc':dt.datetime.now(dt.timezone.utc).isoformat()},ensure_ascii=False)+'\n')
  if run.returncode:
   return False
 return True
def valid(key,m,rows,p):
 if not p.exists():return False,'missing output'
 try:
  data=[json.loads(s) for s in p.read_text().splitlines() if s.strip()]
  if len(data)!=len(rows) or {x['source_id'] for x in data}!={x['source_id'] for x in rows}:return False,'source ID/count mismatch'
  pdf=Path(m['pdf_path']);h=sha(pdf);d=pymupdf.open(pdf)
  for x in data:
   if not REQUIRED.issubset(x):return False,'missing field'
   if x['document_key']!=key or x['scientific_verdict'] not in VERDICTS or x['pdf_sha256']!=h:return False,'identity/verdict/hash'
   if x['human_verdict']!='' or x['formal_admission']!='N' or x['reviewer_type']!='AI_SOURCE_REVIEW':return False,'approval boundary'
   if not x['scientific_basis'].strip():return False,'missing basis'
   q=x['verbatim_pdf_excerpt'];page=x['pdf_page']
   if q:
    if not isinstance(page,int) or page<1 or page>len(d):return False,'invalid page'
    if norm(q) not in norm(d[page-1].get_text()):return False,'quote not replayed'
   elif x['scientific_verdict']!='UNRESOLVED':return False,'no quote for positive judgment'
  d.close();return True,'ok'
 except Exception as e:return False,repr(e)
def main():
 lock=(RUN/'runner.lock').open('a+')
 try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:print('live runner owns lock');return
 alljobs=jobs();done={k for k,m,r in alljobs if valid(k,m,r,output(k))[0]}
 attempts_path=RUN/'attempts.json';attempts=json.loads(attempts_path.read_text()) if attempts_path.exists() else {}
 for key,m,rows in sorted(alljobs,key=lambda x:(-len(x[2]),x[0])):
  if key in done or (RUN/'STOP').exists():continue
  src=RUN/f'input_{slug(key)}.json';write_json(src,{'document_key':key,'pdf_path':m['pdf_path'],'pdf_sha256':m['sha256'],'rows':rows})
  log=RUN/f'log_{slug(key)}_{attempts.get(key,{}).get("n",0)+1}.jsonl';dest=output(key)
  prompt=(ROOT/'scripts/p450rdb_newpdf_review_prompt.md').read_text()+f'\nInput: {src}\nOutput: {dest}\nExpected source IDs: {len(rows)}\n'
  write_json(RUN/'status.json',{'state':'RUNNING_PAPER','document_key':key,'source_rows':len(rows),'pid':os.getpid(),'log':str(log),'started_utc':dt.datetime.now(dt.timezone.utc).isoformat()})
  try:
   with log.open('w') as f:
    p=subprocess.Popen([CODEX,'exec','--skip-git-repo-check','--approve-for-me','--json','-C',str(ROOT),'-'],stdin=subprocess.PIPE,stdout=f,stderr=subprocess.STDOUT,cwd=ROOT)
    try:p.communicate(prompt.encode(),timeout=7200)
    except subprocess.TimeoutExpired:p.terminate();p.wait(timeout=30)
   ok,why=valid(key,m,rows,dest)
   tail=log.read_text(errors='replace')[-8000:]
   if ok:code='OK'
   elif 'usage limit' in tail or 'purchase more credits' in tail:code='QUOTA_LIMIT'
   elif 'request timed out' in tail or 'workspace routing discovery failed' in tail:code='SERVICE_UNAVAILABLE'
   else:code='INVALID_OUTPUT'
  except Exception as e:code='PROCESS_ERROR';why=repr(e)
  attempts[key]={'n':attempts.get(key,{}).get('n',0)+1,'result':code,'reason':why,'log':str(log),'utc':dt.datetime.now(dt.timezone.utc).isoformat()}
  write_json(attempts_path,attempts)
  done={k for k,mm,rr in alljobs if valid(k,mm,rr,output(k))[0]}
  write_json(RUN/'checkpoint.json',{'matched_papers':len(alljobs),'reviewed_papers':len(done),'reviewed_source_rows':sum(len(rr) for k,mm,rr in alljobs if k in done),'pending_source_rows':sum(len(rr) for k,mm,rr in alljobs if k not in done),'last_result':attempts[key]})
  if code in {'QUOTA_LIMIT','SERVICE_UNAVAILABLE'}:break
 synced=sync_formal_source_layer()
 state='ALL_MATCHED_PAPERS_REVIEWED_HUMAN_REVIEW_PENDING' if len(done)==len(alljobs) else ('WAITING_FOR_QUOTA_OR_SERVICE' if attempts and list(attempts.values())[-1]['result'] in {'QUOTA_LIMIT','SERVICE_UNAVAILABLE'} else 'RUN_ENDED_WITH_PENDING')
 if not synced:state='SOURCE_LAYER_SYNC_RETRY_REQUIRED'
 write_json(RUN/'status.json',{'state':state,'matched_papers':len(alljobs),'reviewed_papers':len(done),'pending_papers':len(alljobs)-len(done),'updated_utc':dt.datetime.now(dt.timezone.utc).isoformat()})
 print(state)
if __name__=='__main__':main()
