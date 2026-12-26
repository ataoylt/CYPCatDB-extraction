#!/usr/bin/env python3
"""Restore legacy event rows and preserve post-freeze proposals append-only."""
from __future__ import annotations
import datetime as dt, hashlib, json, shutil, sqlite3
from workdb import ROOT, DB, SRC, digest

POINTER=ROOT/'data/curation/publication_v1/current.json'
OUT=ROOT/'outputs/r6_round4_scope_and_evidence_closure_20261130'

def main():
    pointer=json.loads(POINTER.read_text()); before=digest(DB)
    if before != pointer['sha256']: raise RuntimeError('active DB SHA does not match pointer')
    backup=ROOT/'data/curation/publication_v1/backups/pre_frozen_invariant_restore_20261130.sqlite'
    if not backup.exists(): shutil.copy2(DB,backup)
    c=sqlite3.connect(DB);c.row_factory=sqlite3.Row;c.execute('pragma foreign_keys=on')
    original=sqlite3.connect(SRC.resolve().as_uri()+'?mode=ro',uri=True);original.row_factory=sqlite3.Row
    fields=[r[1] for r in original.execute('pragma table_info(event)')]
    select=','.join(fields)
    diffs=[]
    for old in original.execute('select '+select+' from event'):
        current=c.execute('select '+select+' from event where event_id=?',(old['event_id'],)).fetchone()
        if tuple(old)==tuple(current): continue
        changed={f:{'frozen':old[f],'pre_restore':current[f]} for f in fields if old[f]!=current[f]}
        diffs.append((old['event_id'],changed,dict(old),dict(current)))
    c.execute('''create table if not exists frozen_event_working_proposal(
      proposal_id integer primary key,event_id text not null,field_name text not null,
      frozen_value text,proposed_value text not null,proposal_json text not null,
      source_sha256 text not null,reason_code text not null,created_utc text not null,
      unique(event_id,field_name,proposed_value,reason_code))''')
    now=dt.datetime.now(dt.timezone.utc).isoformat()
    audit=[]
    for eid, changed, old, cur in diffs:
        for field,values in changed.items():
            payload=json.dumps({'event_id':eid,'field_name':field,**values},ensure_ascii=False,sort_keys=True)
            c.execute('''insert or ignore into frozen_event_working_proposal(event_id,field_name,frozen_value,proposed_value,proposal_json,source_sha256,reason_code,created_utc)
                         values(?,?,?,?,?,?,?,?)''',(eid,field,values['frozen'],str(values['pre_restore']),payload,digest(SRC),'R6_POSTFREEZE_WORKING_PROPOSAL',now))
        c.execute('update event set '+','.join(f'{f}=?' for f in fields if f!='event_id')+' where event_id=?', [old[f] for f in fields if f!='event_id']+[eid])
        audit.append({'event_id':eid,'changed_fields':';'.join(changed),'proposal_fields':len(changed),'action':'RESTORED_FROZEN_EVENT_ROW__PRESERVED_PROPOSALS'})
    c.commit()
    assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
    assert not c.execute('pragma foreign_key_check').fetchall()
    c.close();original.close()
    after=digest(DB)
    POINTER.write_text(json.dumps({**pointer,'sha256':after,'previous_sha256':before,'last_operation':'RESTORE_FROZEN_EVENT_INVARIANTS_20261130','updated_utc':now},ensure_ascii=False,indent=2)+'\n')
    import csv
    with (OUT/'R6_FROZEN_EVENT_INVARIANT_RESTORE.tsv').open('w',encoding='utf-8',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=['event_id','changed_fields','proposal_fields','action'],delimiter='\t');w.writeheader();w.writerows(audit)
    print(json.dumps({'restored_frozen_events':len(diffs),'proposal_fields':sum(len(d[1]) for d in diffs),'before_sha256':before,'after_sha256':after,'backup':str(backup.relative_to(ROOT))},ensure_ascii=False,indent=2))
if __name__=='__main__': main()
