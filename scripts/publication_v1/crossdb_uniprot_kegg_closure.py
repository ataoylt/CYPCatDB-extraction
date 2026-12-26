#!/usr/bin/env python3
"""Bounded UniProt/Rhea/KEGG corroboration for Events lacking source+external Claims.

External annotations remain external corroboration.  A Claim is added only if
the local Event has an exact formal sequence reference, the UniProt organism
matches, and a UniProt catalytic-activity reaction literally contains both the
stored substrate and product names.  KEGG identifiers are retained as pathway
cross-references only; they never establish a catalytic Event by themselves.
"""
from __future__ import annotations

import csv
import fcntl
import hashlib
import json
import os
import re
import shutil
import sqlite3
import subprocess
import time
import urllib.parse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
CURRENT=ROOT/'data/curation/publication_v1/current.json'
STATE=ROOT/'work/crossdb_uniprot_kegg_closure'
OUT=ROOT/'outputs/crossdb_uniprot_kegg_closure_20261130'
UNIPROT='https://rest.uniprot.org/uniprotkb/search'

def digest(p:Path)->str:
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def stable(prefix,*items): return prefix+hashlib.sha256('|'.join(items).encode()).hexdigest()[:24]
def norm(x): return re.sub(r'[^a-z0-9]','',(x or '').lower())
def species(x):
    w=re.findall(r'[A-Za-z]+',x or '')
    return ' '.join(w[:2]).lower()
def write_json(p,val):
    p.parent.mkdir(parents=True,exist_ok=True); t=p.with_suffix(p.suffix+'.tmp')
    t.write_text(json.dumps(val,ensure_ascii=False,indent=2)+'\n',encoding='utf-8');os.replace(t,p)
def fetch_json(params):
    # The desktop proxy supports curl consistently; urllib does not inherit
    # that configuration for batched requests.
    command=['curl','-L','--fail-with-body','--silent','--show-error','-H','Accept: application/json','--get',UNIPROT]
    for key,value in params.items():
        command.extend(['--data-urlencode',f'{key}={value}'])
    run=subprocess.run(command,check=True,capture_output=True,timeout=60)
    raw=run.stdout
    return json.loads(raw),UNIPROT+'?'+urllib.parse.urlencode(params),hashlib.sha256(raw).hexdigest()
def valid_accession(a): return bool(re.fullmatch(r'[A-Z0-9]{6}(?:-\d+)?|[A-Z0-9]{10}(?:-\d+)?',a or ''))
def comments_text(entry):
    out=[]
    for comment in entry.get('comments',[]):
        if comment.get('commentType')=='CATALYTIC ACTIVITY':
            reaction=comment.get('reaction',{})
            name=reaction.get('name','')
            refs=[x.get('id') for x in reaction.get('reactionCrossReferences',[]) if x.get('database')=='Rhea']
            pmids=[x.get('id') for x in reaction.get('evidences',[]) if x.get('source')=='PubMed']
            out.append((name,refs,pmids))
    return out

def main():
    STATE.mkdir(parents=True,exist_ok=True);OUT.mkdir(parents=True,exist_ok=True)
    with (STATE/'RUN.lock').open('a+') as lock:
      try: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
      except BlockingIOError: raise SystemExit('crossdb closure already running')
      lock.seek(0);lock.truncate();lock.write(str(os.getpid()));lock.flush()
      started=datetime.now(timezone.utc).isoformat();write_json(STATE/'PROGRESS.json',{'state':'RUNNING','pid':os.getpid(),'started_utc':started})
      pointer=json.loads(CURRENT.read_text()); dbp=ROOT/pointer['database']; before=digest(dbp)
      if before!=pointer['sha256']:
        # The only recoverable mismatch is an empty table left by this script
        # after a network failure before its first result was written.
        probe=sqlite3.connect(dbp)
        try:
          empty=probe.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='crossdb_uniprot_kegg_result'").fetchone() and probe.execute('SELECT COUNT(*) FROM crossdb_uniprot_kegg_result').fetchone()[0]==0
          clean=probe.execute('PRAGMA integrity_check').fetchone()[0]=='ok' and not list(probe.execute('PRAGMA foreign_key_check'))
        finally: probe.close()
        if not (empty and clean): raise RuntimeError('active database hash mismatch')
        pointer['previous_sha256']=pointer['sha256'];pointer['sha256']=before;pointer['last_operation']='RECOVERED_EMPTY_CROSSDB_DDL_20261130';pointer['updated_utc']=datetime.now(timezone.utc).isoformat();write_json(CURRENT,pointer)
      backup=STATE/'backups'/f'before_crossdb_{before[:12]}.sqlite';backup.parent.mkdir(exist_ok=True)
      if not backup.exists(): shutil.copy2(dbp,backup)
      db=sqlite3.connect(dbp,timeout=30);db.row_factory=sqlite3.Row;db.execute('pragma foreign_keys=on');db.execute('pragma busy_timeout=30000')
      now=datetime.now(timezone.utc).isoformat(); batch=stable('CROSSDB_',before,now[:10]); counts=Counter(); result_rows=[]
      try:
        db.execute('begin immediate')
        db.executescript('''
        CREATE TABLE IF NOT EXISTS crossdb_uniprot_kegg_result (
          result_id TEXT PRIMARY KEY,batch_id TEXT NOT NULL,event_id TEXT NOT NULL REFERENCES event(event_id),
          submitted_accession TEXT,resolved_accession TEXT,source_database TEXT NOT NULL,
          query_url TEXT,response_sha256 TEXT,uniprot_organism TEXT,kegg_ids_json TEXT NOT NULL,
          catalytic_reaction TEXT,rhea_ids_json TEXT NOT NULL,pubmed_ids_json TEXT NOT NULL,
          match_status TEXT NOT NULL,claim_id TEXT REFERENCES evidence_claim(claim_id),limitation TEXT NOT NULL,created_utc TEXT NOT NULL,
          UNIQUE(batch_id,event_id));
        ''')
        gaps=list(db.execute('''WITH o AS (SELECT DISTINCT event_id FROM evidence_claim WHERE evidence_type='ORIGINAL_PDF_EXACT_QUOTE' OR evidence_type IN ('In vitro','In vivo')), x AS (SELECT DISTINCT event_id FROM evidence_claim WHERE evidence_type LIKE 'EXTERNAL_DATABASE%')
          SELECT e.event_id,e.reported_enzyme,e.source_organism,e.substrate_name,e.product_name,e.enzyme_id,
          en.sequence_identity_status,en.formal_reference_admitted,en.exact_construct_verified_on_formal_reference,
          coalesce(nullif(en.formal_reference_accession,''),nullif(en.sequence_candidate_accession,'')) accession
          FROM event e JOIN enzyme en ON en.enzyme_id=e.enzyme_id LEFT JOIN o ON o.event_id=e.event_id LEFT JOIN x ON x.event_id=e.event_id
          WHERE o.event_id IS NULL AND x.event_id IS NULL ORDER BY e.event_id'''))
        accessions=sorted({r['accession'] for r in gaps if valid_accession(r['accession'])})
        entry_by_accession={}; query_log=[]
        for i in range(0,len(accessions),3):
          chunk=accessions[i:i+3]
          query=' OR '.join('accession:'+x for x in chunk)
          request={'query':query,'format':'json','fields':'accession,organism_name,gene_names,cc_catalytic_activity,xref_kegg','size':'500'}
          try:
            data,url,response_sha=fetch_json(request)
            query_log.append({'requested_accessions':chunk,'url':url,'response_sha256':response_sha,'returned':len(data.get('results',[]))})
            for entry in data.get('results',[]): entry_by_accession[entry.get('primaryAccession')]= (entry,url,response_sha)
          except subprocess.CalledProcessError:
            # Some legacy identifiers superficially resemble UniProt IDs but
            # are rejected by its query parser. Isolate them without dropping
            # the whole bounded retrieval.
            for accession in chunk:
              one={'query':'accession:'+accession,'format':'json','fields':'accession,organism_name,gene_names,cc_catalytic_activity,xref_kegg','size':'5'}
              try:
                data,url,response_sha=fetch_json(one)
                query_log.append({'requested_accessions':[accession],'url':url,'response_sha256':response_sha,'returned':len(data.get('results',[]))})
                for entry in data.get('results',[]): entry_by_accession[entry.get('primaryAccession')]= (entry,url,response_sha)
              except subprocess.CalledProcessError:
                query_log.append({'requested_accessions':[accession],'error':'UNIPROT_QUERY_REJECTED','returned':0})
          time.sleep(0.4)
        for event in gaps:
          accession=event['accession']; entry_tuple=entry_by_accession.get(accession)
          status='';claim_id=None; reaction='';rhea=[];pmids=[];url='';resp='';uni_org='';kegg=[]
          if not accession:
            status='NO_LOCAL_SEQUENCE_ACCESSION_FOR_CROSSDB_QUERY'; limitation='No local candidate or formal protein accession; no UniProt/KEGG lookup attempted.'
          elif not valid_accession(accession):
            status='NON_UNIPROT_ACCESSION_REQUIRES_NCBI_MAPPING'; limitation='Local accession is not a UniProt-form accession; no unsafe free-text mapping attempted.'
          elif not entry_tuple:
            status='UNIPROT_NO_ENTRY_FOR_ACCESSION'; limitation='UniProt did not return this accession in the bounded query.'
          else:
            entry,url,resp=entry_tuple; uni_org=entry.get('organism',{}).get('scientificName','')
            kegg=[x.get('id') for x in entry.get('uniProtKBCrossReferences',[]) if x.get('database')=='KEGG']
            reactions=comments_text(entry)
            # Literal entity test prevents synonym/ontology guesses from becoming a Claim.
            exact=[x for x in reactions if norm(event['substrate_name']) in norm(x[0]) and norm(event['product_name']) in norm(x[0])]
            if species(uni_org)!=species(event['source_organism']):
              status='UNIPROT_ORGANISM_MISMATCH'; limitation='UniProt entry organism differs from the Event source organism.'
            elif not exact:
              status='UNIPROT_NO_LITERAL_DIRECTED_REACTION_MATCH'; limitation='No UniProt catalytic-activity annotation literally contained both stored Event entities.'
            else:
              reaction,rhea,pmids=exact[0]
              exact_construct=(event['formal_reference_admitted']=='Y' and event['exact_construct_verified_on_formal_reference']=='Y')
              if exact_construct:
                claim_id=stable('PCYP_UNIPROT_EXT_',event['event_id'],accession,hashlib.sha256(reaction.encode()).hexdigest())
                db.execute('''INSERT OR IGNORE INTO evidence_claim
                (claim_id,event_id,pmid,doi,title,evidence_type,claim_role,legacy_table,legacy_row_id,reported_enzyme,reported_substrate,reported_product,v02_span_source,v02_source_location,v02_repair_status)
                VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',(claim_id,event['event_id'],pmids[0] if pmids else '', '', 'UniProt catalytic activity annotation',
                'EXTERNAL_DATABASE_UNIPROT_RHEA_EXACT_ANNOTATION','EXTERNAL_DB_CORROBORATION_NOT_DIRECT_PROOF','UniProt',accession,event['reported_enzyme'],event['substrate_name'],event['product_name'],reaction,
                f'UniProt accession {accession}; Rhea={";".join(rhea)}','External annotation corroboration only; not original-PDF direct proof.'))
                status='UNIPROT_RHEA_EXACT_ANNOTATION_CLAIM_BOUND';limitation='Exact formal construct plus literal catalytic-activity annotation; external corroboration only.'
              else:
                status='UNIPROT_RHEA_EXACT_ANNOTATION_SEQUENCE_NOT_EXACT_CONSTRUCT';limitation='Annotation matched but local sequence is not an exact experimentally verified construct; no Claim created.'
          counts[status]+=1
          db.execute('''INSERT OR REPLACE INTO crossdb_uniprot_kegg_result VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',(
            stable('UNIPROT_RESULT_',batch,event['event_id']),batch,event['event_id'],accession,accession if entry_tuple else None,'UniProt/Rhea/KEGG',url,resp,uni_org,json.dumps(kegg),reaction,json.dumps(rhea),json.dumps(pmids),status,claim_id,limitation,now))
        integrity=db.execute('pragma integrity_check').fetchone()[0]; fk=list(db.execute('pragma foreign_key_check'))
        if integrity!='ok' or fk: raise RuntimeError(f'validation failed integrity={integrity}, fk={len(fk)}')
        db.commit()
      except Exception:
        db.rollback();raise
      finally: db.close()
      after=digest(dbp);pointer['previous_sha256']=before;pointer['sha256']=after;pointer['last_operation']='CROSSDB_UNIPROT_RHEA_KEGG_CORROBORATION_20261130';pointer['updated_utc']=datetime.now(timezone.utc).isoformat();write_json(CURRENT,pointer)
      db=sqlite3.connect(dbp);db.row_factory=sqlite3.Row
      result_rows=[dict(r) for r in db.execute('select * from crossdb_uniprot_kegg_result where batch_id=? order by event_id',(batch,))];db.close()
      with (OUT/'CROSSDB_UNIPROT_RHEA_KEGG_RESULTS.tsv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=result_rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(result_rows)
      summary={'purpose':'Bounded external corroboration using UniProt catalytic activity, Rhea IDs, and KEGG cross-references; no source re-extraction.','batch_id':batch,'queried_gap_events':len(gaps),'unique_uniprot_format_accessions':len(accessions),'uniprot_requests':len(query_log),'query_log':query_log,'status_counts':dict(counts),'db_before_sha256':before,'db_after_sha256':after,'integrity_check':'ok','foreign_key_violations':0,'backup':str(backup.relative_to(ROOT))}
      write_json(OUT/'SUMMARY.json',summary);write_json(STATE/'PROGRESS.json',{'state':'COMPLETED',**summary});print(json.dumps(summary,ensure_ascii=False))
if __name__=='__main__':
    try:
        main()
    except Exception as exc:
        write_json(STATE/'PROGRESS.json',{'state':'FAILED','error_type':type(exc).__name__,'error':str(exc),'failed_utc':datetime.now(timezone.utc).isoformat()})
        raise
