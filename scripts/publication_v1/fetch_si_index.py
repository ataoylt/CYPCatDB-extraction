from pathlib import Path
import json,urllib.request,concurrent.futures,xml.etree.ElementTree as E
ROOT=Path(__file__).resolve().parents[2];cache=ROOT/'work/publication_v1_review';records=json.loads((cache/'idconv.json').read_text())['records']
def get(r):
 pmc=r.get('pmcid');pm=str(r.get('pmid'));out={'pmid':pm,'pmcid':pmc,'supplements':[]}
 if not pmc:return out
 url=f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML';out['xml_url']=url
 try:
  b=urllib.request.urlopen(url,timeout=30).read();root=E.fromstring(b);(cache/f'{pmc}.xml').write_bytes(b)
  for el in root.iter():
   if el.tag.split('}')[-1] in ('supplementary-material','media'):
    href=el.attrib.get('{http://www.w3.org/1999/xlink}href','')
    if href:out['supplements'].append(dict(href=href,description=' '.join(el.itertext())[:500]))
  out['status']='XML_RETRIEVED'
 except Exception as e:out['status']=str(e)
 return out
with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:rows=list(pool.map(get,records))
(cache/'si_index.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2));print(json.dumps(rows,ensure_ascii=False,indent=2))
