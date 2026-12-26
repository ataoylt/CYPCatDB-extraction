"""Source decision writer: exact contiguous spans, idempotent audited field corrections."""
from pathlib import Path
import sqlite3,json,hashlib,datetime,re
from contextlib import contextmanager
import os
ROOT=Path(__file__).resolve().parents[2];HOME=ROOT/'data/curation/publication_v1'
class Store:
 def __init__(self):
  self.ptr=json.loads((HOME/'current.json').read_text());self.db=ROOT/self.ptr['database'];self.c=sqlite3.connect(self.db);self.c.row_factory=sqlite3.Row;self.c.execute('pragma foreign_keys=on');self.count=0;self._current_paper=None
 def checkpoint(self,operation='PAPER_TRANSACTION_COMMITTED'):
  self.c.commit()
  self.ptr['sha256']=hashlib.sha256(self.db.read_bytes()).hexdigest()
  self.ptr['last_operation']=operation
  target=HOME/'current.json';temp=target.with_name('current.json.tmp')
  temp.write_text(json.dumps(self.ptr,ensure_ascii=False,indent=2));os.replace(temp,target)
 @contextmanager
 def paper(self,pm):
  """One paper transaction. Callers must catch failures outside this context.

  Existing scripts keep their prior all-or-nothing behavior until explicitly
  migrated. Never infer successful scientific completion from a commit.
  """
  if self.c.in_transaction:raise RuntimeError('Finish previous transaction before starting a paper')
  self.c.execute('BEGIN IMMEDIATE')
  try:
   yield self
   self.checkpoint('PAPER_TRANSACTION_COMMITTED_PMID_'+pm)
  except BaseException:
   self.c.rollback()
   raise
 def span(self,pm,begin,end):
  key=pm if pm.startswith(('DOI:','PMID:')) else 'PMID:'+pm
  stem=key[4:].replace('/','_') if key.startswith('DOI:') else key[5:]
  path=ROOT/'output/literature_from_pdf'/f'{stem}.md'
  if not path.exists():
   row=self.c.execute('select e.source_path from original_field_evidence e join ai_fact_candidate f using(fact_id) where f.document_key=? limit 1',(key,)).fetchone();assert row,pm;path=Path(row[0])
  text=path.read_text();pattern=lambda s:r'\s+'.join(re.escape(x) for x in s.split());a=re.search(pattern(begin),text);assert a,(pm,begin);b=re.search(pattern(end),text[a.end():]);assert b,(pm,end);start=a.start();stop=a.end()+b.end();pages=re.findall(r'## (?:第 (\d+) 页|PDF page (\d+))',text[:start]);page=next((x for x in pages[-1] if x),None) if pages else None
  return dict(source_path=str(path),source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),start=start,end=stop,original_quote=text[start:stop],page_number=page,verification='EXACT_CONTIGUOUS_SOURCE_SPAN_READ')
 def decide(self,fid,pm,changes,state,reason,anchors,grade=None):
  if self._current_paper is not None and self._current_paper!=pm:
   self.checkpoint('PAPER_TRANSACTION_COMMITTED_PMID_'+self._current_paper)
  self._current_paper=pm
  f=self.c.execute('select * from ai_fact_candidate where fact_id=?',(fid,)).fetchone();assert f and f['document_key']==(pm if pm.startswith(('DOI:','PMID:')) else 'PMID:'+pm)
  spans=[self.span(pm,*a) for a in anchors];key=hashlib.sha256(json.dumps([fid,state,grade,reason,spans,changes],ensure_ascii=False,sort_keys=True).encode()).hexdigest()
  if self.c.execute('select 1 from scientific_fact_decision where decision_sha256=?',(key,)).fetchone():return
  delta={k:dict(before=f[k],after=v) for k,v in changes.items() if f[k]!=v}
  for k,v in changes.items():
   assert k.startswith('extracted_') or k in ('kind','enzyme_type');self.c.execute('update ai_fact_candidate set '+k+'=? where fact_id=?',(v,fid))
  self.c.execute('insert into scientific_fact_decision(fact_id,disposition,evidence_grade,reason,source_spans_json,field_changes_json,reviewer,human_signoff,created_utc,decision_sha256) values(?,?,?,?,?,?,?,?,?,?)',(fid,state,grade,reason,json.dumps(spans,ensure_ascii=False),json.dumps(delta,ensure_ascii=False),'CODEX_AI_PRIMARY_SOURCE_REVIEW','NOT_INVENTED; HUMAN OPINIONS RETAINED SEPARATELY',datetime.datetime.now(datetime.timezone.utc).isoformat(),key));self.count+=1
 def finish(self):
  assert self.c.execute('pragma integrity_check').fetchone()[0]=='ok';assert not self.c.execute('pragma foreign_key_check').fetchall();self.c.commit();self.c.close();self.ptr['sha256']=hashlib.sha256(self.db.read_bytes()).hexdigest();self.ptr['last_operation']='CONTINUED_PRIMARY_SOURCE_FACT_CORRECTIONS';(HOME/'current.json').write_text(json.dumps(self.ptr,ensure_ascii=False,indent=2));print(json.dumps(dict(new_scientific_fact_decisions=self.count)))
