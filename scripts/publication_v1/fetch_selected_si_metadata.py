from pathlib import Path
import urllib.request,xml.etree.ElementTree as E,json,hashlib
h=Path(__file__).resolve().parents[2]/'work/publication_v1_review';rows=[]
for pm,pmc in [('22215670','PMC3307330'),('25425668','PMC4273391')]:
 u=f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmc}/fullTextXML';r=dict(pmid=pm,pmcid=pmc,url=u)
 try:
  b=urllib.request.urlopen(u,timeout=20).read();root=E.fromstring(b);(h/(pmc+'.xml')).write_bytes(b);r['sha256']=hashlib.sha256(b).hexdigest();r['supplements']=[dict(href=el.attrib.get('{http://www.w3.org/1999/xlink}href'),description=' '.join(el.itertext())[:200]) for el in root.iter() if el.tag.split('}')[-1] in ('supplementary-material','media')];r['status']='XML_RETRIEVED'
 except Exception as e:r['status']=str(e)
 rows.append(r)
(h/'new_si_retrieval_22215670_25425668.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2));print(json.dumps(rows,ensure_ascii=False))
