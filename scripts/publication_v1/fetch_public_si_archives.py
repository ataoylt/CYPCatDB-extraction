from pathlib import Path
import urllib.request,xml.etree.ElementTree as E,json,hashlib,datetime,concurrent.futures
R=Path(__file__).resolve().parents[2];h=R/'work/publication_v1_review'
def fetch(item):
 pm,pmc=item;url=f'https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id={pmc}';r=dict(pmid=pm,pmcid=pmc,url=url,attempted_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
 try:
  b=urllib.request.urlopen(url,timeout=20).read();root=E.fromstring(b);r.update(status='OA_METADATA_RETRIEVED',sha256=hashlib.sha256(b).hexdigest(),links=[dict(x.attrib) for x in root.iter('link')]);(h/(pmc+'_oa.xml')).write_bytes(b)
 except Exception as e:r['status']=str(e)
 return r
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:rows=list(pool.map(fetch,[('22215670','PMC3307330'),('25425668','PMC4273391')]))
(h/'oa_archive_metadata_22215670_25425668.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2));print(json.dumps(rows,ensure_ascii=False))
