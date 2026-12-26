"""Bounded public attachment fetch from explicit links in identity-verified primary XML."""
from pathlib import Path
import json,hashlib,urllib.request,urllib.parse,xml.etree.ElementTree as E,subprocess,sys,concurrent.futures
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_formal_event_conversion_20261103/source_recovery';OUT=O/'supplements';OUT.mkdir(exist_ok=True)
def read(p):return json.loads(p.read_text())
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2))
def one(item):
 key,pmcid,href,parent_sha=item;sig=hashlib.sha256((key+href).encode()).hexdigest()[:20];result=OUT/(sig+'.json')
 if result.exists():return read(result)
 r={'document_key':key,'pmcid':pmcid,'attachment_basename':href,'parent_primary_xml_sha256':parent_sha,'association_basis':'Explicit media href in identity-verified primary XML','attempts':[],'status':'NOT_DOWNLOADED','PDF_visual_and_spectra_review':'PENDING'}
 for base in ['https://pmc.ncbi.nlm.nih.gov/articles/'+pmcid+'/bin/','https://europepmc.org/articles/'+pmcid+'/bin/']:
  url=urllib.parse.urljoin(base,urllib.parse.quote(href));
  try:
   req=urllib.request.Request(url,headers={'User-Agent':'ResearchLiteratureDownloader/1.0','Accept':'application/pdf,application/octet-stream,*/*'})
   with urllib.request.urlopen(req,timeout=22) as response:data=response.read(30*1024*1024);final=response.geturl();ct=response.headers.get('Content-Type','')
   if not data.lstrip().startswith(b'%PDF'):r['attempts'].append({'url':url,'result':'NOT_PDF_OR_ACCESS_CHALLENGE','content_type':ct});continue
   p=OUT/(sig+'.pdf');p.write_bytes(data);test=subprocess.run([sys.executable,str(R/'scripts/microbe_pdf_header.py'),str(p)],capture_output=True,text=True,timeout=25)
   if test.returncode:p.unlink();r['attempts'].append({'url':url,'result':'INVALID_PDF'});continue
   r.update(status='DOWNLOADED_EXPLICIT_PRIMARY_ATTACHMENT',path=str(p),sha256=hashlib.sha256(data).hexdigest(),resolved_url=final,parent_identity_verified='Y_EXPLICIT_MAIN_XML_OFFICIAL_ATTACHMENT_PATH',pages=json.loads(test.stdout)['pages']);break
  except Exception as e:r['attempts'].append({'url':url,'error':type(e).__name__+':'+str(e)[:130]})
 save(result,r);return r
items=[]
for f in (O/'paper_results').glob('*.json'):
 d=read(f)
 if not d.get('candidate') or d.get('strict_primary_identity',{}).get('status')!='EXACT_PRIMARY_XML_IDENTIFIER':continue
 p=Path(d['material']['original_path']);root=E.parse(p).getroot();pmcid=next((t.text for t in root.findall('.//article-id') if t.attrib.get('pub-id-type') in ['pmc','pmcid']),'')
 if not pmcid:
  if p.stem.startswith('PMC'):pmcid=p.stem
 if not pmcid.startswith('PMC'):pmcid='PMC'+pmcid
 for n in root.iter():
  href=n.get('{http://www.w3.org/1999/xlink}href','')
  if n.tag=='media' and href.lower().endswith('.pdf'):items.append((d['paper']['document_key'],pmcid,href,hashlib.sha256(p.read_bytes()).hexdigest()))
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:rows=list(pool.map(one,items))
save(OUT/'SI_FETCH_REGISTER.json',rows);print(json.dumps({'linked_pdf_attachments':len(rows),'downloaded':sum(r['status']=='DOWNLOADED_EXPLICIT_PRIMARY_ATTACHMENT' for r in rows),'not_downloaded':sum(r['status']=='NOT_DOWNLOADED' for r in rows),'next_action':'Extract any downloaded attachment with new source bundle version; no silent overwrite, no chemical certification without original figure review.'},ensure_ascii=False))
