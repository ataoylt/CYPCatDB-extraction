#!/usr/bin/env python3
"""Correct the R6 F3H/F3'H scope classification at Event-ID level.

F3H is a 2-oxoglutarate-dependent dioxygenase and is out of scope for a
plant-CYP database.  F3'H is a P450 functional alias (normally CYP75B): it
must not be excluded merely because the short label lacks 'CYP'.  Neither
classification supplies a member-specific catalytic experiment.
"""
from __future__ import annotations
import csv,datetime as dt,json,sqlite3
from pathlib import Path
from workdb import ROOT, DB, digest

MASTER=Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_MASTER_FROZEN_20261127/PCYPCatDB_MASTER_TABLE_20261130_R6_V3_5.tsv')
INPUT=Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_R6_ROUND2_CLOSURE_20261130/tables/R6_非P450酶_记录清单.tsv')
OUT=ROOT/'outputs/r6_round4_scope_and_evidence_closure_20261130'
POINTER=ROOT/'data/curation/publication_v1/current.json'

def read(path):
    with path.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))

def main():
    pointer=json.loads(POINTER.read_text());before=digest(DB)
    if before!=pointer['sha256']:raise RuntimeError('pointer SHA mismatch')
    master=read(MASTER); items=read(INPUT); now=dt.datetime.now(dt.timezone.utc).isoformat()
    c=sqlite3.connect(DB);c.row_factory=sqlite3.Row;c.execute('pragma foreign_keys=on')
    c.execute('''create table if not exists p450_scope_assessment(
      scope_id integer primary key,event_id text not null,master_row integer not null,
      reported_enzyme text not null,scope_class text not null,scope_action text not null,
      rationale text not null,source_sha256 text not null,created_utc text not null,
      unique(event_id,master_row,scope_class))''')
    c.execute('''create view if not exists v1_p450_scope_eligible_event as
      select e.* from event e where not exists(
        select 1 from p450_scope_assessment s where s.event_id=e.event_id
          and s.scope_action='EXCLUDE_FROM_P450_PUBLIC_VIEW')''')
    # The R6 closure executor is intentionally rerunnable.  SQLite UNIQUE
    # treats NULLs as distinct, so its first two executions retained duplicate
    # row-number reconciliation notes.  This view is the authoritative,
    # non-destructive current ledger keyed with NULL-safe comparison.
    c.execute('''create view if not exists r6_round4_resolution_current as
      select r.* from r6_round4_resolution_register r where r.resolution_id=(
        select max(q.resolution_id) from r6_round4_resolution_register q
        where q.issue_group=r.issue_group and q.source_locator=r.source_locator
          and ifnull(q.event_id,'')=ifnull(r.event_id,'')
          and q.disposition_code=r.disposition_code)''')
    audit=[]
    for item in items:
        # R6's printed source_row is one based, but its original sheet counted
        # the header.  Its actual master data row is source_row - 1.
        source_row=int(item['source_row']); idx=source_row-2
        if not (0<=idx<len(master)):raise RuntimeError(f'bad R6 row {source_row}')
        row=master[idx]; eid=row['Linked_Event_IDs']
        if row['Enzyme_Raw']!=item['酶'] or row['PMID']!=item['PMID']:
            raise RuntimeError(f'R6 shift cannot reconcile source row {source_row}: {row["Enzyme_Raw"]}/{row["PMID"]}')
        if not c.execute('select 1 from event where event_id=?',(eid,)).fetchone():raise RuntimeError(f'missing event {eid}')
        if item['酶']=='F3H':
            klass='NON_P450_F3H'; action='EXCLUDE_FROM_P450_PUBLIC_VIEW'
            why='F3H is flavanone 3-hydroxylase, a Fe(II)/2-oxoglutarate-dependent dioxygenase; it is not a cytochrome P450.'
        elif item['酶']=="F3'H":
            klass='P450_ALIAS_F3_PRIME_H'; action='RETAIN_EVIDENCE_LIMITED'
            why="F3'H is flavonoid 3'-hydroxylase, a P450 functional class (CYP75B); short-name absence of CYP is not a scope exclusion."
        else:raise RuntimeError('unexpected label')
        c.execute('''insert or ignore into p450_scope_assessment(event_id,master_row,reported_enzyme,scope_class,scope_action,rationale,source_sha256,created_utc)
                     values(?,?,?,?,?,?,?,?)''',(eid,idx+1,item['酶'],klass,action,why,digest(MASTER),now))
        audit.append({'r6_reported_row':source_row,'master_row':idx+1,'event_id':eid,'pmid':row['PMID'],'reported_enzyme':item['酶'],'scope_class':klass,'scope_action':action,'rationale':why})
    c.commit();assert c.execute('pragma integrity_check').fetchone()[0]=='ok';assert not c.execute('pragma foreign_key_check').fetchall();c.close()
    after=digest(DB);POINTER.write_text(json.dumps({**pointer,'sha256':after,'previous_sha256':before,'last_operation':'R6_P450_SCOPE_AUDIT_20261130','updated_utc':now},ensure_ascii=False,indent=2)+'\n')
    with (OUT/'R6_P450_SCOPE_AUDIT.tsv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=audit[0].keys(),delimiter='\t');w.writeheader();w.writerows(audit)
    print(json.dumps({'records':len(audit),'non_p450':sum(r['scope_action'].startswith('EXCLUDE') for r in audit),'p450_alias_retained':sum(r['scope_action'].startswith('RETAIN') for r in audit),'before_sha256':before,'after_sha256':after},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
