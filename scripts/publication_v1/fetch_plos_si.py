import urllib.request,hashlib,json,concurrent.futures
from pathlib import Path
from workdb import ROOT,connect
folder=ROOT/'work/publication_v1_review/supplements/24324844';folder.mkdir(exist_ok=True,parents=True)
def get(n):
 url=f'https://journals.plos.org/plosone/article/file?id=10.1371%2Fjournal.pone.0075053.s{n:03}&type=supplementary';r=dict(pmid='24324844',url=url,supplement='S'+str(n))
 try:
  b=urllib.request.urlopen(url,timeout=25).read();signature=b[:4]
  ext='.jpg' if b.startswith(b'\xff\xd8') else '.tif' if signature in (b'II*\x00',b'MM\x00*') else None
  if ext is None:raise ValueError('Not a verified image document')
  p=folder/f'S{n}{ext}';p.write_bytes(b);r.update(path=str(p.relative_to(ROOT)),sha256=hashlib.sha256(b).hexdigest(),status='VALID_DOCUMENT_RETRIEVED')
  from PIL import Image
  im=Image.open(p);im.convert('RGB').save(folder/f'S{n}_view.png')
 except Exception as e:r['status']=str(e)
 return r
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:rows=list(pool.map(get,[4,5,8]))
(folder/'retrieval.json').write_text(json.dumps(rows,indent=2));c=connect()
for r in rows:
 if r['status']=='VALID_DOCUMENT_RETRIEVED':c.execute('insert or ignore into document_asset(paper_id,kind,path,sha256,identity_status) values(?,?,?,?,?)',('PMID:24324844','SUPPLEMENT_FIGURE',r['path'],r['sha256'],'PUBLISHER_LINK_CONTENT_REVIEW_PENDING'))
c.commit();c.close();print(json.dumps(rows,indent=2))
