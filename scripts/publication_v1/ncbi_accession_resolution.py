#!/usr/bin/env python3
"""Resolve legacy NCBI/GenBank protein accessions without inventing reactions."""
from __future__ import annotations
import csv, fcntl, hashlib, json, os, re, shutil, sqlite3, subprocess, xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]; CURRENT=ROOT/'data/curation/publication_v1/current.json'
STATE=ROOT/'work/ncbi_accession_resolution'; OUT=ROOT/'outputs/ncbi_accession_resolution_20261130'
URL='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
def sha(p):
 h=hashlib.sha256();
 with p.open('rb') as f:
  for x in iter(lambda:f.read(1<<20),b''):h.update(x)
 return h.hexdigest()
def wid(prefix,*v):return prefix+hashlib.sha256('|'.join(v).encode()).hexdigest()[:24]
def write(p,x):
 p.parent.mkdir(parents=True,exist_ok=True);t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n');os.replace(t,p)
def main():
 STATE.mkdir(parents=True,exist_ok=True);OUT.mkdir(parents=True,exist_ok=True)
 with (STATE/'RUN.lock').open('a+') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);lock.seek(0);lock.truncate();lock.write(str(os.getpid()));lock.flush()
  started=datetime.now(timezone.utc).isoformat();write(STATE/'PROGRESS.json',{'state':'RUNNING','started_utc':started})
  ptr=json.loads(CURRENT.read_text());dbp=ROOT/ptr['database']; before=sha(dbp)
  if before!=ptr['sha256']:raise RuntimeError('active hash mismatch')
  db=sqlite3.connect(dbp,timeout=30);db.row_factory=sqlite3.Row;db.execute('pragma foreign_keys=on')
  try:
   db.execute('begin immediate');db.execute('''CREATE TABLE IF NOT EXISTS ncbi_accession_resolution_result (
    result_id TEXT PRIMARY KEY,batch_id TEXT,event_id TEXT NOT NULL REFERENCES event(event_id),submitted_accession TEXT NOT NULL,
    resolved_accession TEXT,title TEXT,organism TEXT,taxid TEXT,status TEXT NOT NULL,response_sha256 TEXT,created_utc TEXT NOT NULL,UNIQUE(batch_id,event_id))''')
   gaps=list(db.execute("""WITH o AS (SELECT DISTINCT event_id FROM evidence_claim WHERE evidence_type='ORIGINAL_PDF_EXACT_QUOTE' OR evidence_type IN ('In vitro','In vivo')),x AS(SELECT DISTINCT event_id FROM evidence_claim WHERE evidence_type LIKE 'EXTERNAL_DATABASE%') SELECT e.event_id,coalesce(nullif(en.formal_reference_accession,''),nullif(en.sequence_candidate_accession,'')) accession FROM event e JOIN enzyme en ON e.enzyme_id=en.enzyme_id LEFT JOIN o ON o.event_id=e.event_id LEFT JOIN x ON x.event_id=e.event_id WHERE o.event_id IS NULL AND x.event_id IS NULL"""))
   # These were explicitly identified by the prior UniProt pass as non-UniProt accessions.
   pat=re.compile(r'^[A-Z]{3}\d+(?:\.\d+)?$|^[A-Z]{1,2}\d+(?:\.\d+)?$')
   eligible=sorted({r['accession'] for r in gaps if r['accession'] and not re.fullmatch(r'[A-Z0-9]{6}(?:-\d+)?|[A-Z0-9]{10}(?:-\d+)?',r['accession'])})
   batch=wid('NCBI_',before,started[:10]); records={}
   for i in range(0,len(eligible),100):
    chunk=eligible[i:i+100];cmd=['curl','-L','--fail-with-body','--silent','--show-error','--get',URL,'--data-urlencode','db=protein','--data-urlencode','id='+','.join(chunk),'--data-urlencode','rettype=gp','--data-urlencode','retmode=xml','--data-urlencode','tool=PCYPCatDB']
    raw=subprocess.run(cmd,check=True,capture_output=True,timeout=90).stdout;response_sha=hashlib.sha256(raw).hexdigest()
    root=ET.fromstring(raw)
    for seq in root.findall('.//GBSeq'):
     acc=seq.findtext('GBSeq_accession-version') or seq.findtext('GBSeq_primary-accession') or ''
     base=acc.split('.')[0];records[acc]=records[base]=(acc,seq.findtext('GBSeq_definition') or '',seq.findtext('GBSeq_organism') or '',seq.findtext('GBSeq_taxonomy') or '',response_sha)
   rows=[];now=datetime.now(timezone.utc).isoformat()
   for e in gaps:
    a=e['accession'];rec=records.get(a) or records.get((a or '').split('.')[0])
    if not a:continue
    if rec:resolved,title,org,tax,rs=rec;status='NCBI_PROTEIN_RESOLVED_NOT_REACTION_PROOF'
    else:resolved=title=org=tax='';rs='';status='NCBI_PROTEIN_NOT_RESOLVED'
    db.execute('INSERT OR REPLACE INTO ncbi_accession_resolution_result (result_id,batch_id,event_id,submitted_accession,resolved_accession,title,organism,taxid,status,response_sha256,created_utc) VALUES (?,?,?,?,?,?,?,?,?,?,?)',(wid('NCBIRES_',batch,e['event_id']),batch,e['event_id'],a,resolved,title,org,tax,status,rs,now))
    rows.append({'event_id':e['event_id'],'submitted_accession':a,'resolved_accession':resolved,'title':title,'organism':org,'status':status})
   integrity=db.execute('pragma integrity_check').fetchone()[0];fk=list(db.execute('pragma foreign_key_check'))
   if integrity!='ok' or fk:raise RuntimeError('validation failed')
   db.commit()
  except Exception:db.rollback();raise
  finally:db.close()
  after=sha(dbp);ptr['previous_sha256']=before;ptr['sha256']=after;ptr['last_operation']='NCBI_PROTEIN_ACCESSION_RESOLUTION_20261130';ptr['updated_utc']=datetime.now(timezone.utc).isoformat();write(CURRENT,ptr)
  with (OUT/'NCBI_ACCESSION_RESOLUTION.tsv').open('w',encoding='utf-8',newline='') as f:
   w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
  summary={'batch_id':batch,'gap_events':len(gaps),'eligible_non_uniprot_accessions':len(eligible),'rows':len(rows),'status_counts':dict(__import__('collections').Counter(r['status'] for r in rows)),'db_before_sha256':before,'db_after_sha256':after,'integrity_check':'ok','foreign_key_violations':0}
  write(OUT/'SUMMARY.json',summary);write(STATE/'PROGRESS.json',{'state':'COMPLETED',**summary});print(json.dumps(summary,ensure_ascii=False))
if __name__=='__main__':
 try:main()
 except Exception as e:write(STATE/'PROGRESS.json',{'state':'FAILED','error':str(e)});raise
