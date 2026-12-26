"""Append 336 PCYP V4 Phase 2 sequences as non-formal candidate records.

This importer intentionally never updates Event, Enzyme, FormalReferenceSequence,
Gold, G6, or a human decision. It writes only a new provenance-rich candidate
table, preserving an excluded weak-ORF row in the import audit rather than
silently discarding it.
"""
from __future__ import annotations
import csv,hashlib,json,shutil,sqlite3
from datetime import datetime,timezone
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
CURRENT=ROOT/'data/curation/publication_v1/current.json'
ARCHIVE=Path('/Users/yangliantao/Library/Containers/com.tencent.xinWeChat/Data/Documents/xwechat_files/wxid_p3k3genvj7yk22_231b/temp/drag/PCYP_V4_Phase2_latest.tar.gz')
BASE=Path('/private/tmp/pcyp_v4_phase2_inspect')
OUT=ROOT/'outputs/pcyp_v4_phase2_import_20261122'
GRADE=BASE/'12_quality_validation/EVIDENCE_GRADE_337.tsv'
FASTA=BASE/'12_quality_validation/ASSAY337_BEST.faa'
SHORTLIST=BASE/'12_quality_validation/SYNTHESIS_SHORTLIST_V4.tsv'
NEW10=BASE/'12_quality_validation/NEW10_HMM_AUDIT.tsv'

def sha(path:Path)->str:
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def fasta(path:Path):
 result={}; ident=None; chunks=[]
 for line in path.read_text().splitlines():
  if line.startswith('>'):
   if ident: result[ident]=''.join(chunks)
   ident=line[1:].strip();chunks=[]
  else: chunks.append(line.strip())
 if ident: result[ident]=''.join(chunks)
 return result
def digest_table(db,table):
 h=hashlib.sha256()
 for row in db.execute(f'SELECT * FROM {table} ORDER BY rowid'):
  h.update(json.dumps(list(row),ensure_ascii=False,separators=(',',':')).encode()+b'\n')
 return h.hexdigest()
def main():
 OUT.mkdir(parents=True,exist_ok=True)
 ptr=json.loads(CURRENT.read_text());dbp=ROOT/ptr['database'];before=sha(dbp)
 if before!=ptr['sha256']:raise RuntimeError('active database pointer changed; retry after concurrent writer completes')
 grades={r['enzyme_id']:r for r in csv.DictReader(GRADE.open(),delimiter='\t')}
 seqs=fasta(FASTA); reps={r['enzyme_id']:r for r in csv.DictReader(SHORTLIST.open(),delimiter='\t')}
 new={r['enzyme_id']:r for r in csv.DictReader(NEW10.open(),delimiter='\t')}
 if len(grades)!=337 or len(seqs)!=337:raise RuntimeError('unexpected V4 source cardinality')
 package_sha=sha(ARCHIVE); sources={'archive_sha256':package_sha,'grade_tsv_sha256':sha(GRADE),'best_fasta_sha256':sha(FASTA),'shortlist_tsv_sha256':sha(SHORTLIST),'new10_audit_sha256':sha(NEW10)}
 backup=dbp.with_suffix('.before_pcyp_v4_phase2_candidates.sqlite')
 if not backup.exists():shutil.copy2(dbp,backup)
 db=sqlite3.connect(dbp);db.execute('PRAGMA foreign_keys=ON');db.execute('BEGIN IMMEDIATE')
 old_event=digest_table(db,'event');old_enzyme=digest_table(db,'enzyme');old_ref=digest_table(db,'formal_reference_sequence');now=datetime.now(timezone.utc).isoformat()
 audit=[];inserted=0
 try:
  db.execute('''CREATE TABLE IF NOT EXISTS pcyp_v4_phase2_sequence_candidate (
    candidate_sequence_id TEXT PRIMARY KEY,
    enzyme_id TEXT NOT NULL REFERENCES enzyme(enzyme_id),
    cyp_name TEXT NOT NULL,
    labeled_organism TEXT NOT NULL,
    assembly_accession TEXT NOT NULL,
    protein_accession TEXT NOT NULL,
    best_subject_id TEXT NOT NULL,
    protein_sequence TEXT NOT NULL,
    protein_sequence_sha256 TEXT NOT NULL,
    sequence_cluster_sha1 TEXT NOT NULL,
    sequence_length INTEGER NOT NULL,
    identity_pct REAL NOT NULL,
    query_coverage_pct REAL NOT NULL,
    subject_coverage_pct REAL NOT NULL,
    pf00067_evalue TEXT,
    pf00067_score REAL,
    pf00067_hmm_cov REAL,
    heme_motif TEXT,
    exxr_motif TEXT,
    ihelix_motif TEXT,
    motif_score INTEGER,
    orf_complete_proxy TEXT NOT NULL,
    identity_confirmed TEXT NOT NULL CHECK(identity_confirmed IN ('Y','N')),
    evidence_grade TEXT NOT NULL,
    shared_sequence_enzyme_count INTEGER NOT NULL,
    synthesis_representative TEXT NOT NULL CHECK(synthesis_representative IN ('Y','N','N_ALIAS')),
    is_new_v4 TEXT NOT NULL CHECK(is_new_v4 IN ('Y','N')),
    import_action TEXT NOT NULL,
    package_archive_sha256 TEXT NOT NULL,
    grade_tsv_sha256 TEXT NOT NULL,
    best_fasta_sha256 TEXT NOT NULL,
    source_note TEXT NOT NULL,
    created_utc TEXT NOT NULL,
    UNIQUE(enzyme_id, package_archive_sha256)
  )''')
  db.execute('CREATE INDEX IF NOT EXISTS pcyp_v4_phase2_sequence_candidate_enzyme_idx ON pcyp_v4_phase2_sequence_candidate(enzyme_id)')
  ids={r[0] for r in db.execute('select enzyme_id from enzyme')}
  for eid,g in sorted(grades.items()):
   seq=seqs[eid]
   if eid not in ids:raise RuntimeError(f'unknown active enzyme {eid}')
   if g['orf_complete_proxy']!='Y':
    audit.append({'enzyme_id':eid,'action':'NOT_IMPORTED_HOLD_PARTIAL_OR_WEAK_ORF','reason':'orf_complete_proxy='+g['orf_complete_proxy']});continue
   if g['evidence_grade']=='E0_EXACT_PUBLISHED': action='STAGED_E0_CANDIDATE_AWAIT_CONSTRUCT_AND_PAPER_ACCESSION_CHECK'
   elif eid in new: action='STAGED_FAMILY_HOMOLOG_QC_GRADE_CONFLICT'
   else: action='STAGED_PREDICTED_SEQUENCE_CANDIDATE'
   subject=g['best_subject_id'];parts=subject.split('|');assembly=parts[0];accession=parts[-1]
   rep=reps.get(eid,{}).get('synthesize_representative','N')
   cid='PCYPV4P2_'+eid
   values=(cid,eid,g['cyp_name'],g['labeled_organism'],assembly,accession,subject,seq,hashlib.sha256(seq.encode()).hexdigest(),g['seq_sha1'],int(g['best_length']),float(g['best_identity']),float(g['best_query_coverage']),float(g['best_subject_coverage']),g['pf00067_evalue'],float(g['pf00067_score']),float(g['pf00067_hmm_cov']),g['heme_motif'],g['exxr_motif'],g['ihelix_motif'],int(g['motif_score']),g['orf_complete_proxy'],g['identity_confirmed'],g['evidence_grade'],int(g['n_enzymes_sharing_best_seq']),rep,'Y' if eid in new else 'N',action,package_sha,sources['grade_tsv_sha256'],sources['best_fasta_sha256'],'Genome-derived Phase2 candidate; not a FormalReferenceSequence and not catalytic proof.',now)
   db.execute('''INSERT OR IGNORE INTO pcyp_v4_phase2_sequence_candidate VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)''',values)
   inserted+=1;audit.append({'enzyme_id':eid,'action':action,'reason':'candidate imported'})
  if inserted!=336:raise RuntimeError(f'expected 336 candidate imports, got {inserted}')
  if digest_table(db,'event')!=old_event:raise RuntimeError('Event rows changed')
  if digest_table(db,'enzyme')!=old_enzyme:raise RuntimeError('Enzyme rows changed')
  if digest_table(db,'formal_reference_sequence')!=old_ref:raise RuntimeError('FormalReferenceSequence rows changed')
  if db.execute('pragma foreign_key_check').fetchone():raise RuntimeError('foreign key violation')
  if db.execute('pragma integrity_check').fetchone()[0]!='ok':raise RuntimeError('integrity check failed')
  db.commit()
 except Exception:
  db.rollback();raise
 finally:db.close()
 after=sha(dbp);ptr['previous_sha256']=before;ptr['sha256']=after;ptr['last_operation']='PCYP_V4_PHASE2_SEQUENCE_CANDIDATE_IMPORT';CURRENT.write_text(json.dumps(ptr,ensure_ascii=False,indent=2)+'\n')
 with (OUT/'PCYP_V4_PHASE2_SEQUENCE_IMPORT_AUDIT.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=['enzyme_id','action','reason'],delimiter='\t');w.writeheader();w.writerows(audit)
 receipt={'records_imported':inserted,'records_held':1,'active_db_before_sha256':before,'active_db_after_sha256':after,'source_hashes':sources,'event_rows_unchanged':True,'enzyme_rows_unchanged':True,'formal_reference_rows_unchanged':True,'integrity_check':'ok','foreign_key_violations':0,'note':'All imported records are candidates only; no formal references, events or catalytic evidence were promoted.'}
 (OUT/'PCYP_V4_PHASE2_SEQUENCE_IMPORT_RECEIPT.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n')
 print(json.dumps(receipt,ensure_ascii=False))
if __name__=='__main__':main()
