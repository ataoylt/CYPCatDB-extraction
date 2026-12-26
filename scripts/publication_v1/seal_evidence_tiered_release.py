#!/usr/bin/env python3
"""Seal the current PCYPCatDB evidence-tiered publication release."""
from __future__ import annotations
import hashlib,json,os,sqlite3
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
CURRENT=ROOT/'data/curation/publication_v1/current.json'
MASTER=Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_MASTER_FROZEN_20261127/PCYPCatDB_MASTER_TABLE_20261130_R6_V3_5.tsv')
OUT=ROOT/'outputs/PCYPCatDB_EVIDENCE_TIERED_FREEZE_20261201'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def write(p,x):
 t=p.with_suffix(p.suffix+'.tmp');t.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n');os.replace(t,p)
def main():
 OUT.mkdir(parents=True,exist_ok=True);ptr=json.loads(CURRENT.read_text());dbp=ROOT/ptr['database'];before=sha(dbp)
 if before!=ptr['sha256']:raise RuntimeError('pointer hash mismatch')
 db=sqlite3.connect(dbp);db.execute('pragma foreign_keys=on');now=datetime.now(timezone.utc).isoformat()
 try:
  db.execute('begin immediate')
  scope={'release':'PCYPCatDB evidence-tiered publication release','date':'2026-12-01','approved_by':'啊涛','scope':'UNRES/HOLD evidence audit reports; report-level acceptance only; no individual human verdict is fabricated.'}
  statement='啊涛确认通过 UNRESOLVED/HOLD 证据审核报告，认可当前证据分级发布边界；UNRES、HOLD、阴性和候选仍按其原状态保留。'
  db.execute('insert into human_report_acceptance(reviewer,signed_date,scope_json,statement,source_id) values(?,?,?,?,NULL)',('啊涛','2026-12-01',json.dumps(scope,ensure_ascii=False,sort_keys=True),statement))
  integrity=db.execute('pragma integrity_check').fetchone()[0];fk=list(db.execute('pragma foreign_key_check'))
  if integrity!='ok' or fk:raise RuntimeError('validation failed')
  db.commit()
 except: db.rollback();raise
 finally:db.close()
 after=sha(dbp)
 ptr['previous_sha256']=before;ptr['sha256']=after;ptr['status']='FROZEN_EVIDENCE_TIERED_PUBLICATION_RELEASE_20261201';ptr['last_operation']='EVIDENCE_TIERED_RELEASE_FREEZE_20261201';ptr['updated_utc']=now;write(CURRENT,ptr)
 files=[dbp,CURRENT,MASTER,ROOT/'outputs/unresolved_hold_evidence_audit_20261201/UNRESOLVED_HOLD_EVIDENCE_AUDIT.md',ROOT/'outputs/unresolved_hold_evidence_audit_20261201/HOLD38_SCIENTIFIC_REVIEW_REPORT.md',ROOT/'outputs/current_data_final_closure_20261130/SUMMARY.json']
 manifest=[]
 for p in files:
  if p.exists():manifest.append({'path':str(p),'sha256':sha(p),'bytes':p.stat().st_size})
 (OUT/'MANIFEST.json').write_text(json.dumps({'freeze_utc':now,'database_sha256':after,'integrity_check':'ok','foreign_key_violations':0,'files':manifest},ensure_ascii=False,indent=2)+'\n')
 (OUT/'FREEZE_STATEMENT.md').write_text('# PCYPCatDB 证据分级发布版冻结说明\n\n本冻结保留 A/B1/B2/B3/NEG/UNRES、HOLD、候选和证据缺口的原始边界；不将其宣称为全库直接实验验证。\n',encoding='utf-8')
 print(json.dumps({'sha256':after,'integrity':'ok','fk':0,'manifest_files':len(manifest)},ensure_ascii=False))
if __name__=='__main__':main()
