"""One bounded publisher alternative per known missing SI, no access-control bypass."""
from pathlib import Path
import json,urllib.request,urllib.parse,hashlib,subprocess,sys,re
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_formal_event_conversion_20261103/source_recovery/supplements'
candidates=[('PMID:30869693','10.1039/c8ob03109f','https://www.rsc.org/suppdata/c8/ob/c8ob03109f/c8ob03109f1.pdf'),('PMID:30262498','10.1126/science.aau0382','https://www.science.org/doi/suppl/10.1126/science.aau0382/suppl_file/aau0382_sm.pdf'),('PMID:32786740','10.1021/jacs.0c06312','https://acs.figshare.com/doi/suppl/10.1021/jacs.0c06312')]
rows=[]
for key,doi,url in candidates:
 f=O/('publisher_'+hashlib.sha256(doi.encode()).hexdigest()[:16]+'.json')
 if f.exists():rows.append(json.loads(f.read_text()));continue
 r={'document_key':key,'doi':doi,'url':url,'basis':'Bounded publisher alternative candidate, not yet verified source','status':'NOT_DOWNLOADED'}
 try:
  req=urllib.request.Request(url,headers={'User-Agent':'ResearchLiteratureDownloader/1.0','Accept':'application/pdf,text/html,*/*'})
  with urllib.request.urlopen(req,timeout=22) as response:raw=response.read(30*1024*1024);final=response.geturl()
  if raw.lstrip().startswith(b'%PDF'):
   pdf=f.with_suffix('.pdf');pdf.write_bytes(raw);test=subprocess.run([sys.executable,str(R/'scripts/microbe_pdf_header.py'),str(pdf)],capture_output=True,text=True,timeout=25)
   if test.returncode:raise ValueError('INVALID_PDF')
   info=json.loads(test.stdout);r.update(status='DOWNLOADED_PUBLISHER_PDF_REQUIRES_PARENT_TITLE_CHECK',path=str(pdf),sha256=hashlib.sha256(raw).hexdigest(),pages=info['pages'],header_text=info['head'],resolved_url=final,parent_identity_verified='PENDING_TITLE_AND_PARENTAGE_CHECK')
  else:
   r.update(status='PUBLISHER_LANDING_ONLY_NOT_SI_PDF',resolved_url=final)
   if 'acs.figshare.com' in final:
    text=raw.decode(errors='replace');landing=f.with_suffix('.html');landing.write_text(text);r['landing_path']=str(landing)
    # Only record exact publisher download links; do not manufacture article IDs.
    r['explicit_download_urls']=list(dict.fromkeys(re.findall(r'https://(?:acs\.figshare\.com|api\.figshare\.com)/[^\s"<>]+',text)))[:30]
 except Exception as e:r['error']=type(e).__name__+':'+str(e)[:160]
 f.write_text(json.dumps(r,ensure_ascii=False,indent=2));rows.append(r)
print(json.dumps([{'document_key':r['document_key'],'status':r['status']} for r in rows],ensure_ascii=False))
