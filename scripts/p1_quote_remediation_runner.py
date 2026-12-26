"""Resumable literal-PDF-excerpt repair for P1 rows left in working layer.

Runs only after the ordinary P1 review is complete, and writes separate repair
JSONL files.  The route builder consumes only validated literal excerpts.
"""
from __future__ import annotations
import argparse, csv, fcntl, hashlib, json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import pymupdf

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'work/P1_evidence_review_20261118'
RUN=OUT/'remediation_runner'
QUEUE=OUT/'P1_NO_REPLAYABLE_EXCERPT_REMEDIATION_QUEUE.tsv'
CODEX=Path('/Applications/ChatGPT.app/Contents/Resources/codex-cli/CodexCLI.app/Contents/MacOS/codex')

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def atomic(p,o):
 t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(o,ensure_ascii=False,indent=2)+'\n');os.replace(t,p)
def norm(s):return re.sub(r'\s+',' ',str(s or '')).strip().casefold()
def load():
 with QUEUE.open(encoding='utf-8-sig',newline='') as f: rows=list(csv.DictReader(f,delimiter='\t'))
 by={}
 for r in rows:by.setdefault(r['pmid'],[]).append(r)
 return by
def dest(pm):return OUT/f'P1_REMEDIATION_PMID{pm}_PDF_EXCERPTS.jsonl'
def validate(pm,rows,path):
 if not path.is_file():return False,'missing output'
 try:
  data=[json.loads(x) for x in path.read_text().splitlines() if x.strip()]
  if {x['event_id'] for x in data}!={x['event_id'] for x in rows} or len(data)!=len(rows):return False,'event set mismatch'
  pdf=ROOT/'output/pdfs'/f'{pm}.pdf'; want=sha(pdf)
  with pymupdf.open(pdf) as d:
   for x in data:
    if x.get('pmid')!=pm or x.get('pdf_sha256')!=want:return False,'identity or PDF hash mismatch'
    st=x.get('remediation_status')
    if st not in {'EXACT_PDF_EXCERPT','NO_LITERAL_PDF_EXCERPT'}:return False,'invalid status'
    ex=x.get('original_pdf_excerpt','');pg=x.get('original_pdf_page')
    if st=='EXACT_PDF_EXCERPT':
     if not ex or not isinstance(pg,int) or pg<1 or pg>len(d) or norm(ex) not in norm(d[pg-1].get_text()):return False,'excerpt not replayed'
    elif ex or pg not in (None,'') or not str(x.get('gap','')).strip():return False,'unexplained missing excerpt'
  return True,'ok'
 except Exception as e:return False,repr(e)
def run_one(pm,rows,n):
 pdf=ROOT/'output/pdfs'/f'{pm}.pdf';inp=RUN/f'input_PMID{pm}.json'
 atomic(inp,{'pmid':pm,'pdf':str(pdf),'pdf_sha256':sha(pdf),'events':rows})
 prompt=(ROOT/'scripts/p1_quote_remediation_prompt.md').read_text()+f'\nInput JSON: {inp}\nOriginal PDF: {pdf}\nOutput JSONL: {dest(pm)}\n'
 log=RUN/f'PMID{pm}_attempt{n}.jsonl';cmd=[str(CODEX),'exec','--skip-git-repo-check','--approve-for-me','--json','-C',str(ROOT),'-']
 with log.open('w') as f:
  p=subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=f,stderr=subprocess.STDOUT,cwd=ROOT)
  try:p.communicate(prompt.encode(),timeout=7200)
  except subprocess.TimeoutExpired:p.terminate();return {'code':'TIMEOUT','log':str(log)}
 ok,why=validate(pm,rows,dest(pm));return {'code':'OK' if ok else 'INVALID_OUTPUT','validation':why,'log':str(log),'returncode':p.returncode}
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=5);ap.add_argument('--once',action='store_true');args=ap.parse_args()
 RUN.mkdir(parents=True,exist_ok=True);by=load();lock=(RUN/'runner.lock').open('a+')
 try:fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:print('Another remediation runner holds lock');return
 # Prioritize records that can most directly acquire an original-PDF Claim.
 # A PMID can contain multiple verdicts; use its strongest outstanding priority.
 priority={'VERIFIED':0,'PARTIAL':1,'NEGATIVE':2,'MISATTRIBUTED':2,'UNRESOLVED':3,'SECONDARY':4}
 todo=[(p,r) for p,r in by.items() if not validate(p,r,dest(p))[0]]
 todo.sort(key=lambda item:(min(priority.get(x['verdict'],9) for x in item[1]),-len(item[1]),item[0]))
 attempts=json.loads((RUN/'attempts.json').read_text()) if (RUN/'attempts.json').exists() else {}
 for start in range(0,len(todo),max(1,min(args.workers,3))):
  batch=todo[start:start+max(1,min(args.workers,5))]
  with ThreadPoolExecutor(max_workers=len(batch)) as ex:
   fs={ex.submit(run_one,p,r,attempts.get(p,0)+1):p for p,r in batch}
   for f in as_completed(fs):
    p=fs[f];attempts[p]=attempts.get(p,0)+1; print(p,f.result())
  atomic(RUN/'attempts.json',attempts)
  done=sum(validate(p,r,dest(p))[0] for p,r in by.items())
  atomic(RUN/'checkpoint.json',{'total_pmids':len(by),'completed_pmids':done,'remaining_pmids':len(by)-done,'total_events':sum(map(len,by.values())),'updated_utc':__import__('datetime').datetime.now(__import__('datetime').timezone.utc).isoformat()})
  if args.once:break
 if all(validate(p,r,dest(p))[0] for p,r in by.items()):
  for s in ('p1_prepare_formal_routes.py','p1_sync_formal_routes.py'):subprocess.run([sys.executable,str(ROOT/'scripts'/s)],cwd=ROOT,check=True)
if __name__=='__main__':main()
