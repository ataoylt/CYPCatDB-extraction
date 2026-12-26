"""Refresh only the P1 v1 coverage views after their query definition changes."""
from __future__ import annotations
import hashlib, json, sqlite3
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
CURRENT=ROOT/'data/curation/publication_v1/current.json'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def main():
 p=json.loads(CURRENT.read_text()); dbp=ROOT/p['database']; before=sha(dbp)
 if before!=p['sha256']:raise RuntimeError('pointer hash mismatch')
 db=sqlite3.connect(dbp);db.execute('begin immediate')
 try:
  db.executescript('''
  DROP VIEW IF EXISTS v1_p1_event_evidence_coverage;
  CREATE VIEW v1_p1_event_evidence_coverage AS
  SELECT a.event_id, a.candidate_event_id, a.candidate_id, a.pmid,
         a.scientific_verdict, a.substrate_name, a.product_name,
         a.substrate_smiles, a.product_smiles, a.original_quote_sha256,
         a.source_pdf_sha256,
         (SELECT b.claim_id FROM p1_formal_claim_binding b
          WHERE b.event_id=a.event_id AND b.route_sha256=a.route_sha256
            AND b.claim_kind='ORIGINAL_PDF' LIMIT 1) AS original_pdf_claim_id,
         CASE WHEN a.scientific_verdict IN ('VERIFIED','PARTIAL') THEN 1 ELSE 0 END AS positive_eligible
  FROM p1_event_structure_assertion a
  WHERE a.assertion_scope='BOUND_EVENT'
    AND EXISTS(SELECT 1 FROM p1_formal_claim_binding b WHERE b.event_id=a.event_id
               AND b.route_sha256=a.route_sha256 AND b.claim_kind='ORIGINAL_PDF');
  DROP VIEW IF EXISTS v1_evidence_qualified_event;
  CREATE VIEW v1_evidence_qualified_event AS
  SELECT * FROM v1_p1_event_evidence_coverage WHERE positive_eligible=1;
  ''')
  if db.execute('pragma foreign_key_check').fetchone():raise RuntimeError('fk')
  if db.execute('pragma integrity_check').fetchone()[0]!='ok':raise RuntimeError('integrity')
  db.commit()
 except Exception:
  db.rollback();raise
 finally:db.close()
 after=sha(dbp);p['previous_sha256']=before;p['sha256']=after;p['last_operation']='P1_1873_EVIDENCE_VIEWS_REFRESH'
 CURRENT.write_text(json.dumps(p,ensure_ascii=False,indent=2)+'\n')
 print(json.dumps({'before':before,'after':after,'integrity':'ok','fk':0}))
if __name__=='__main__':main()
