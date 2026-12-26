"""Recover missing PDF provenance only when complete Markdown regeneration is byte-identical."""
from pathlib import Path
import sqlite3,json,hashlib,datetime,sys,tempfile
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from literature_text import pdf_to_markdown
home=ROOT/'data/curation/publication_v1';pointer=json.loads((home/'current.json').read_text());db=ROOT/pointer['database'];c=sqlite3.connect(db)
c.execute('''CREATE TABLE IF NOT EXISTS provenance888_repair(evidence_row INTEGER PRIMARY KEY,source_path TEXT,primary_path_before TEXT,primary_sha256_before TEXT,primary_path_after TEXT,primary_sha256_after TEXT,source_sha256 TEXT,regenerated_sha256 TEXT,verification_method TEXT,change_sha256 TEXT,applied_utc TEXT)''')
repairs=[]
for (source,) in c.execute("select distinct source_path from original_field_evidence where coalesce(primary_original_file_path,'')=''").fetchall():
 pdf=ROOT/'output/pdfs'/(Path(source).stem+'.pdf')
 with tempfile.TemporaryDirectory() as tmp:
  generated=pdf_to_markdown(pdf,Path(tmp)/Path(source).name,repo_root=ROOT)
  assert generated.read_bytes()==Path(source).read_bytes(),source
  sh=hashlib.sha256(generated.read_bytes()).hexdigest()
 ph=hashlib.sha256(pdf.read_bytes()).hexdigest();stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
 for rid,before_path,before_hash in c.execute('select import_row,primary_original_file_path,primary_original_file_sha256 from original_field_evidence where source_path=?',(source,)).fetchall():
  change=[rid,source,before_path,before_hash,str(pdf),ph,sh,sh,'FULL_PDF_TO_MARKDOWN_BYTE_IDENTICAL_REGENERATION']
  digest=hashlib.sha256(json.dumps(change,ensure_ascii=False).encode()).hexdigest()
  c.execute('insert into provenance888_repair values(?,?,?,?,?,?,?,?,?,?,?)',(*change,digest,stamp))
  c.execute('update original_field_evidence set primary_original_file_path=?,primary_original_file_sha256=? where import_row=?',(str(pdf),ph,rid))
 repairs.append(dict(source=source,pdf=str(pdf),pdf_sha256=ph,markdown_sha256=sh))
c.commit();c.close()
(home/'PRIMARY_PROVENANCE_REPAIR888.json').write_text(json.dumps(repairs,ensure_ascii=False,indent=2))
print(json.dumps({'recovered_sources':len(repairs),'method':'Byte-identical complete PDF to Markdown regeneration; original import archive unchanged'}))
