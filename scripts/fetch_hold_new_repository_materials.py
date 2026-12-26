"""New repository URLs located by DOI-directed search; no failed publisher URL retry."""
import urllib.request,json,hashlib,sys,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_formal_event_conversion_20261103/hold_resolution_20261103/new_materials'
items=[('10.1002/bit.26583','https://life.sjtu.edu.cn/teacher/assets/userfiles/files/Net/20190902184930609/Files/20191009/6370623067754142662356808.pdf','Author university repository primary paper, not previously attempted Wiley/TDM endpoints.'),('10.1126/science.aau0382','https://escholarship.org/content/qt8v8695rp/qt8v8695rp.pdf','Institutional dissertation containing explicitly identified original SI; parentage and page boundaries require confirmation.'),('10.1021/jacs.0c06312','https://par.nsf.gov/servlets/purl/10232024','Government repository primary article PDF, not automatically the missing SI.')]
for doi,url,note in items:
 slug=hashlib.sha256(url.encode()).hexdigest()[:20];f=O/(slug+'.json')
 if f.exists():continue
 d={'doi':doi,'url':url,'reason_new_endpoint':'DOI-directed search found a distinct institutional/government repository, not previously failed publisher path.','scientific_certification':'PENDING','note':note}
 try:
  req=urllib.request.Request(url,headers={'User-Agent':'ResearchLiteratureDownloader/1.0','Accept':'application/pdf'})
  with urllib.request.urlopen(req,timeout=40) as r:data=r.read(85*1024*1024);final=r.geturl()
  if not data.lstrip().startswith(b'%PDF'):raise ValueError('NOT_PDF_RESPONSE')
  p=O/(slug+'.pdf');p.write_bytes(data);test=subprocess.run([sys.executable,str(R/'scripts/microbe_pdf_header.py'),str(p)],capture_output=True,text=True,timeout=30)
  if test.returncode:raise ValueError('INVALID_PDF')
  d.update(status='DOWNLOADED_PENDING_DOCUMENT_ROLE_AND_PARENTAGE',path=str(p),sha256=hashlib.sha256(data).hexdigest(),resolved_url=final,header=json.loads(test.stdout))
 except Exception as e:d.update(status='NOT_DOWNLOADED',error=type(e).__name__+':'+str(e)[:140])
 f.write_text(json.dumps(d,ensure_ascii=False,indent=2));print(doi,d['status'],flush=True)
