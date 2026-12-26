"""Checkpoint the known zero-row V4 candidate-table schema initialization."""
from __future__ import annotations
import hashlib,json,sqlite3
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; CURRENT=ROOT/'data/curation/publication_v1/current.json'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def main():
 p=json.loads(CURRENT.read_text());dbp=ROOT/p['database'];actual=sha(dbp)
 if p['sha256']!='ae038897a10123ee27877ef06e57c3be8d7000544c63f1305b6c351ac04dc9e7':raise RuntimeError('unexpected old pointer')
 c=sqlite3.connect(dbp)
 n=c.execute('select count(*) from pcyp_v4_phase2_sequence_candidate').fetchone()[0]
 if n!=0 or c.execute('pragma integrity_check').fetchone()[0]!='ok' or c.execute('pragma foreign_key_check').fetchone():raise RuntimeError('not the expected zero-row schema state')
 p['previous_sha256']=p['sha256'];p['sha256']=actual;p['last_operation']='PCYP_V4_PHASE2_EMPTY_CANDIDATE_TABLE_SCHEMA_CHECKPOINT'
 CURRENT.write_text(json.dumps(p,ensure_ascii=False,indent=2)+'\n')
 print(json.dumps({'rows':n,'sha256':actual,'integrity':'ok','foreign_key_violations':0}))
if __name__=='__main__':main()
