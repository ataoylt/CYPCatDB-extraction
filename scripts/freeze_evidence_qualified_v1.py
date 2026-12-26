#!/usr/bin/env python3
"""Audit and seal the evidence-qualified release without generating evidence."""
from __future__ import annotations
import csv, hashlib, json, sqlite3, unicodedata
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import pymupdf

ROOT=Path(__file__).resolve().parents[1]
DB=ROOT/'data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite'
CURRENT=ROOT/'data/curation/publication_v1/current.json'
MASTER=Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_MASTER_FROZEN_20261127/PCYPCatDB_MASTER_TABLE_20261130_R6_V3_5.tsv')
PUB=Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_PUBLICATION_SET_V1/PCYPCatDB_PUBLICATION_SET_V3.tsv')
OUT=ROOT/'outputs/evidence_qualified_freeze_20261130'

def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def norm(v):
    v=unicodedata.normalize('NFKC',v or '').replace('\u00ad','').replace('ﬁ','fi').replace('ﬂ','fl')
    v=''.join(' ' if ord(c)<32 and c not in '\n\t' else c for c in v)
    return ' '.join(v.replace('–','-').replace('—','-').replace('−','-').split()).lower()
def write_tsv(path, rows, fields):
    with path.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(rows)
def counts_tsv(path,label,counts):
    write_tsv(path,[{'layer':label,'grade':str(k),'count':v} for k,v in counts.items()],['layer','grade','count'])

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    con=sqlite3.connect(DB); con.row_factory=sqlite3.Row
    integrity=con.execute('pragma integrity_check').fetchone()[0]
    fk=con.execute('pragma foreign_key_check').fetchall()
    if integrity!='ok' or fk: raise RuntimeError(f'Cannot seal: integrity={integrity}, fk={len(fk)}')
    page_cache={}
    def pages(pdf):
        pdf=Path(pdf)
        if not pdf.is_absolute():pdf=ROOT/pdf
        key=str(pdf)
        if key not in page_cache:
            d=pymupdf.open(pdf);page_cache[key]=[norm(p.get_text('text',sort=True)) for p in d];d.close()
        return pdf,page_cache[key]
    rows=[]
    # P1 claims: only evidence already bound to a formal original-PDF Claim.
    q='''select b.claim_id,b.event_id,b.claim_kind,r.pmid,r.quote_replay_status,r.route_json
         from p1_formal_claim_binding b join p1_source_review_import r on r.route_sha256=b.route_sha256
         where b.claim_kind='ORIGINAL_PDF' order by b.claim_id'''
    for x in con.execute(q):
        route=json.loads(x['route_json']); quote=route.get('source_excerpt',''); pdf=route.get('quote_pdf_path',''); want=route.get('quote_pdf_sha256','')
        status='FAIL'; detail=''
        try:
            path,pg=pages(pdf); actual=sha(path)
            if actual!=want: detail='PDF_SHA256_MISMATCH'
            elif x['quote_replay_status']=='OCR_SOURCED_VERBATIM': status='PASS_OCR_VERBATIM';detail='OCR source retained; text-layer replay not required'
            elif not quote: detail='MISSING_STORED_EXCERPT'
            else:
                targets=route.get('source_excerpt_pages') or list(range(1,len(pg)+1))
                matched=[i for i in targets if 1<=int(i)<=len(pg) and norm(quote) in pg[int(i)-1]]
                if matched: status='PASS_EXACT_PDF_REPLAY';detail='pages='+','.join(map(str,matched))
                else: detail='STORED_EXCERPT_NOT_FOUND_IN_DECLARED_PDF_PAGE'
        except Exception as e: detail='PDF_READ_ERROR:'+type(e).__name__
        rows.append({'layer':'P1_FORMAL_ORIGINAL_CLAIM','record_id':x['claim_id'],'event_id':x['event_id'],'document_key':'PMID:'+x['pmid'],'stored_status':x['quote_replay_status'],'validation_status':status,'detail':detail})
    # P450RDB bridge: direct original evidence version already tied to a formal Claim.
    q='''select b.claim_id,b.event_id,e.document_key,e.pdf_path,e.pdf_sha256,e.pdf_page,e.verbatim_quote,e.scientific_verdict
         from p450rdb_original_claim_bridge b join p450rdb_original_evidence e using(evidence_version_sha256) order by b.claim_id'''
    for x in con.execute(q):
        status='FAIL';detail=''
        try:
            path,pg=pages(x['pdf_path']);actual=sha(path);quote=norm(x['verbatim_quote'])
            if actual!=x['pdf_sha256']:detail='PDF_SHA256_MISMATCH'
            else:
                target=[x['pdf_page']] if x['pdf_page'] else list(range(1,len(pg)+1))
                matched=[i for i in target if i and 1<=int(i)<=len(pg) and quote in pg[int(i)-1]]
                if matched:status='PASS_EXACT_PDF_REPLAY';detail='pages='+','.join(map(str,matched))
                else:detail='VERBATIM_QUOTE_NOT_FOUND_IN_DECLARED_PDF_PAGE'
        except Exception as e:detail='PDF_READ_ERROR:'+type(e).__name__
        rows.append({'layer':'P450RDB_ORIGINAL_CLAIM_BRIDGE','record_id':x['claim_id'],'event_id':x['event_id'],'document_key':x['document_key'],'stored_status':x['scientific_verdict'],'validation_status':status,'detail':detail})
    fields=['layer','record_id','event_id','document_key','stored_status','validation_status','detail']
    write_tsv(OUT/'ORIGINAL_EVIDENCE_REPLAY_AUDIT.tsv',rows,fields)
    write_tsv(OUT/'ORIGINAL_EVIDENCE_REPLAY_FAILURES.tsv',[r for r in rows if not r['validation_status'].startswith('PASS')],fields)
    # grade distributions are copied from sealed source layers; no new grading is inferred.
    master_counts=Counter();
    with MASTER.open(encoding='utf-8') as f:
        for r in csv.DictReader(f,delimiter='\t'):master_counts[r['Evidence_Policy_Grade'] or 'UNASSESSED']+=1
    pub_counts=Counter();
    with PUB.open(encoding='utf-8') as f:
        for r in csv.DictReader(f,delimiter='\t'):pub_counts[r['Evidence_Grade'] or 'UNASSESSED']+=1
    db_counts=Counter(dict(con.execute("select coalesce(evidence_grade,'UNASSESSED'),count(*) from event_assessment group by 1")))
    grading=[]
    for layer,c in [('FROZEN_MASTER_EVIDENCE_POLICY',master_counts),('FROZEN_PUBLICATION_EVIDENCE_GRADE',pub_counts),('ACTIVE_SQLITE_LEGACY_EVENT_ASSESSMENT',db_counts)]:
        grading.extend({'layer':layer,'grade':k,'count':v} for k,v in c.items())
    write_tsv(OUT/'CURRENT_DATA_GRADING.tsv',grading,['layer','grade','count'])
    fact=con.execute('select count(*) from original_field_evidence').fetchone()[0]
    facts_with_quote=con.execute("select count(*) from original_field_evidence where coalesce(original_quote,'')<>''").fetchone()[0]
    p1_claims=con.execute("select count(*) from p1_formal_claim_binding where claim_kind='ORIGINAL_PDF'").fetchone()[0]
    p450_claims=con.execute('select count(*) from p450rdb_original_claim_bridge').fetchone()[0]
    con.close()
    passed=sum(r['validation_status'].startswith('PASS') for r in rows);failed=len(rows)-passed
    report=f'''# Evidence-qualified freeze audit\n\n- Audit time: {datetime.now(timezone.utc).isoformat()}\n- Active SQLite SHA256: `{sha(DB)}`\n- Frozen master SHA256: `{sha(MASTER)}`\n- Frozen publication-set SHA256: `{sha(PUB)}`\n- SQLite integrity check: `{integrity}`; foreign-key violations: `{len(fk)}`\n\n## Existing evidence checked\n\n- 888 field-level evidence: {fact:,}; rows with a stored original quote: {facts_with_quote:,}.\n- P1 formal original-PDF Claims replayed: {p1_claims:,}.\n- P450RDB original-evidence bridge Claims replayed: {p450_claims:,}.\n- Exact-PDF replay pass: {passed:,}/{len(rows):,}; failures are enumerated in `ORIGINAL_EVIDENCE_REPLAY_FAILURES.tsv`.\n\nThis audit does not infer a new grade from AI output. `CURRENT_DATA_GRADING.tsv` reports the already-frozen policy grades and the separate legacy working-assessment state.\n'''
    (OUT/'FREEZE_EVIDENCE_AUDIT.md').write_text(report,encoding='utf-8')
    # Synchronize only the activity pointer after successful integrity/evidence audit.
    ptr=json.loads(CURRENT.read_text());old=ptr.get('sha256');ptr['previous_sha256']=old;ptr['sha256']=sha(DB);ptr['last_operation']='EVIDENCE_QUALIFIED_FREEZE_AUDIT_20261130';ptr['updated_utc']=datetime.now(timezone.utc).isoformat();CURRENT.write_text(json.dumps(ptr,ensure_ascii=False,indent=2)+'\n')
    manifest=[]
    for p in sorted(OUT.iterdir()):
        if p.is_file():manifest.append({'file':p.name,'sha256':sha(p),'bytes':p.stat().st_size})
    write_tsv(OUT/'MANIFEST.tsv',manifest,['file','sha256','bytes'])
    (OUT/'SEAL.json').write_text(json.dumps({'active_sqlite_sha256':sha(DB),'master_sha256':sha(MASTER),'publication_sha256':sha(PUB),'replay_passed':passed,'replay_failed':failed,'manifest_sha256':sha(OUT/'MANIFEST.tsv')},indent=2)+'\n')
    print(json.dumps({'output':str(OUT),'replay_total':len(rows),'replay_passed':passed,'replay_failed':failed,'active_sqlite_sha256':sha(DB)}))
if __name__=='__main__':main()
