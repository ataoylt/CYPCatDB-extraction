import urllib.request,concurrent.futures,zipfile,io,json,hashlib
from workdb import ROOT,connect
cache=ROOT/'work/publication_v1_review/supplements'
todo=[('28165039','PMC5303825'),('31481469','PMC6802498'),('36880371','PMC10952584')]
def fetch(t):
 pm,pmc=t;url=f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/supplementaryFiles';r=dict(pmid=pm,url=url)
 try:
  with urllib.request.urlopen(url,timeout=30) as f:b=f.read(40*1024*1024)
  if not b.startswith(b'PK'):raise ValueError('not a ZIP document')
  z=zipfile.ZipFile(io.BytesIO(b));names=z.namelist();dest=cache/pm;dest.mkdir(exist_ok=True);r['files']=[]
  for n in names:
   if n.endswith('/') or not n.lower().endswith(('.pdf','.docx','.xlsx','.xls')):continue
   p=dest/(__import__('pathlib').Path(n).name);data=z.read(n);p.write_bytes(data);r['files'].append(dict(path=str(p.relative_to(ROOT)),sha256=hashlib.sha256(data).hexdigest()))
  r['status']='RETRIEVED';r['archive_members']=len(names)
 except Exception as e:r['status']=str(e)
 return r
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as p:rs=list(p.map(fetch,todo))
(cache/'archive_retrieval_log.json').write_text(json.dumps(rs,indent=2));c=connect()
for r in rs:
 for f in r.get('files',[]):c.execute('insert or ignore into document_asset(paper_id,kind,path,sha256,identity_status) values(?,?,?,?,?)',('PMID:'+r['pmid'],'SUPPLEMENT',f['path'],f['sha256'],'PUBLIC_REPOSITORY_DOWNLOAD_CONTENT_REVIEW_PENDING'))
c.commit();c.close();print(json.dumps(rs,indent=2))
