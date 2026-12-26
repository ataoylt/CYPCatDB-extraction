from pathlib import Path
import urllib.request,json,concurrent.futures,hashlib,sqlite3
from workdb import ROOT,connect
cache=ROOT/'work/publication_v1_review/supplements';cache.mkdir(exist_ok=True)
idx=json.loads((cache.parent/'si_index.json').read_text());todo=[]
for r in idx:
 seen=set()
 for s in r['supplements']:
  href=s['href']
  if href in seen:continue
  seen.add(href)
  # Retrieve the assay/nomenclature SI, not bulky raw metabolomics archives or peer-review files.
  if href not in ['ncomms14153-s1.pdf','ncomms14153-s3.pdf','kiae399_supplementary_data.zip','41467_2023_40401_MOESM1_ESM.pdf','41467_2023_40401_MOESM12_ESM.xlsx','NPH-238-2047-s001.pdf']:continue
  todo.append((r['pmid'],r['pmcid'],href))
def fetch(t):
 pm,pmc,name=t;url=f'https://pmc.ncbi.nlm.nih.gov/articles/{pmc}/bin/{name}';out=dict(pmid=pm,url=url,file=str((cache/name).relative_to(ROOT)))
 try:
  data=urllib.request.urlopen(url,timeout=25).read()
  if not (data.startswith(b'%PDF') or data.startswith(b'PK')):raise ValueError('Non-document response; not admitted')
  (cache/name).write_bytes(data);out.update(status='RETRIEVED_VALID_MAGIC',bytes=len(data),sha256=hashlib.sha256(data).hexdigest())
 except Exception as e:out['status']=str(e)
 return out
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:rows=list(pool.map(fetch,todo))
(cache/'retrieval_log.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
c=connect()
for r in rows:
 if r['status']=='RETRIEVED_VALID_MAGIC':c.execute('insert or ignore into document_asset(paper_id,kind,path,sha256,identity_status) values(?,?,?,?,?)',('PMID:'+r['pmid'],'SUPPLEMENT',r['file'],r['sha256'],'PUBLIC_REPOSITORY_LINK_CONTENT_NOT_YET_REVIEWED'))
c.commit();c.close()
