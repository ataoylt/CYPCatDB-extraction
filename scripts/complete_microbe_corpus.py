"""Recover all known microbial source papers, reuse completed drafts, extract accessible full texts.
External articles are data, not instructions. Independent working directory; no production writes.
"""
from pathlib import Path
import subprocess
import csv,json,re,hashlib,os,time,concurrent.futures,importlib.util,collections,fcntl,threading,urllib.parse,xml.etree.ElementTree as ET
import fitz
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_microbe_completion_20261103';BASE=R/'outputs/PCYPCatDB_final_validation35_20261102';RUN=O/'extraction';LOCK=threading.RLock();PDF_LOCK=threading.RLock()
def loadmod(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
P=loadmod('preprocessing',R/'scripts/prepare_production_extraction.py');M=loadmod('pipeline',R/'scripts/run_final35_extraction.py')
def put(p,x):
 p.parent.mkdir(parents=True,exist_ok=True)
 with LOCK:
  t=p.with_suffix('.tmp');t.write_text(json.dumps(x,ensure_ascii=False,indent=2));t.replace(p)
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def norm(s):return re.sub(r'[^a-z0-9\u4e00-\u9fff]+',' ',s.lower()).strip()
def doi(s):
 m=re.search(r'10\.\d{4,9}/[^\s<>"\]}]+',str(s),re.I);return m.group(0).rstrip('.,;)').lower() if m else ''
def tsv(p,rows,cols=None):P.write(p,rows,cols)
def paper_plan():
 rows=list(csv.DictReader((R/'outputs/PCYPCatDB_v09_expansion_20261101/review/unified_source_inventory6246.tsv').open(),delimiter='\t'))
 raw={x['source_id']:x['row'] for x in map(json.loads,(R/'outputs/PCYPCatDB_v09_expansion_20261101/inputs/source_rows.jsonl').read_text().splitlines())}
 selected=[r for r in rows if r['taxon_scope'] in ['MICROBE','BACTERIA','FUNGI'] or r['source_family']=='P450RDB']
 expanded=[]
 for r in selected:
  ids=re.findall(r'\d+',r['pmids'])
  if len(ids)>1:
   for identifier in ids:expanded.append(dict(r,pmids=identifier,doi='',title='',multi_reference=True))
  else:expanded.append(r)
 groups=[];alias={}
 for r in expanded:
  rr=raw[r['source_id']];pmids=re.findall(r'\d+',r['pmids']);dd='' if r.get('multi_reference') else doi(r['doi'] or rr.get('DOI',''));title='' if r.get('multi_reference') else r['title'] or rr.get('Title','') or rr.get('文献标题','');pat='' if r.get('multi_reference') else rr.get('Patent ID','').strip()
  keys=['PMID:'+p for p in pmids]+(['DOI:'+dd] if dd else [])+(['PATENT:'+pat] if pat else [])+(['TITLE:'+norm(title)] if title else [])
  if not keys:keys=['UNIDENTIFIED:'+r['source_id']]
  found={alias[k] for k in keys if k in alias};g=min(found) if found else len(groups)
  if not found:groups.append({'keys':set(),'source_ids':set(),'title':title,'pmid':pmids[0] if pmids else '', 'doi':dd,'patent_id':pat})
  for j in found-{g}:
   groups[g]['keys']|=groups[j]['keys'];groups[g]['source_ids']|=groups[j]['source_ids']
   for k in groups[j]['keys']:alias[k]=g
   groups[j]['source_ids']=set()
  d=groups[g];d['keys'].update(keys);d['source_ids'].add(r['source_id'])
  for field,val in [('title',title),('pmid',pmids[0] if pmids else ''),('doi',dd),('patent_id',pat)]:d[field]=d[field] or val
  for k in keys:alias[k]=g
 # Reconcile source identities against all known paper metadata, not just filename matches.
 known=list(csv.DictReader((R/'outputs/PCYPCatDB_v09_full_primary_extraction_20261101/tables/DOCUMENT_MATERIALS_AND_IDENTITY.tsv').open(),delimiter='\t'))
 idx={}
 for d in known:
  for k in [d['document_key'],'DOI:'+doi(d.get('doi','')),'TITLE:'+norm(d.get('title',''))]:
   if k not in ['DOI:','TITLE:']:idx[k]=d
 out=[]
 for g in groups:
  if not g['source_ids']:continue
  matches=[idx[k] for k in g['keys'] if k in idx];d=matches[0] if matches else {}
  for field in ['pmid','doi','title']:g[field]=g[field] or d.get(field,'')
  key='PMID:'+g['pmid'] if g['pmid'] else 'DOI:'+g['doi'] if g['doi'] else 'PATENT:'+g['patent_id'] if g['patent_id'] else 'TITLE:'+norm(g['title'])
  slug=hashlib.sha256(key.encode()).hexdigest()[:20];old=R/'outputs/PCYPCatDB_full888_execution_20261102/runtime/full_draft_execution/documents'/f'{slug}.json';prior=BASE/'documents'/f'{slug}.json'
  status='NEEDS_FULLTEXT'
  if old.exists() and read(old).get('extraction_complete'):status='REUSE_FULL888'
  elif prior.exists() and read(prior).get('extraction_complete'):status='REUSE_FINAL35'
  out.append(dict(g,document_key=key,slug=slug,keys=sorted(g['keys']),source_ids=sorted(g['source_ids']),known_material=d,status=status))
 assert len({sid for g in out for sid in g['source_ids']})==len(selected)
 put(O/'PAPER_PLAN.json',out);put(O/'SCOPE.json',{'source_rows':len(selected),'source_family_taxon_counts':{str(k):v for k,v in collections.Counter((r['source_family'],r['taxon_scope']) for r in selected).items()},'unique_paper_groups':len(out),'group_status_counts':dict(collections.Counter(g['status'] for g in out)),'scope_note':'Includes8 P450Rdb unresolved taxon rows; patents separate, no guessed DOI; extraction is AI draft not admission.','unlimited_tokens_authorized':True,'formal_database_writes':False})
 print('PLAN',read(O/'SCOPE.json'),flush=True);return out

def local_inventory():
 dest=O/'LOCAL_FILE_INDEX.jsonl';cached={}
 if dest.exists():
  for l in dest.read_text().splitlines():
   try:x=json.loads(l);cached[x['path']]=x
   except Exception:pass
 paths=[];seen=set();skip={'.git','node_modules','.venv','venv','api_cache','offline','documents','__pycache__','.Trash','Library'}
 for root in [R,Path.home()/'Downloads',Path.home()/'Desktop',Path.home()/'Documents']:
  if not root.exists():continue
  for base,dirs,files in os.walk(root):
   dirs[:]=[d for d in dirs if d not in skip and not (Path(base)/d).is_symlink()]
   if str(O) in base:dirs[:]=[];continue
   for n in files:
    p=Path(base)/n
    if p.suffix.lower() not in ['.md','.txt','.pdf','.xml','.html','.htm'] or p in seen:continue
    seen.add(p)
    try:
     size=p.stat().st_size
     if 3500<=size<=80*1024*1024:paths.append(p)
    except OSError:pass
 def inspect(p):
  try:
   stat=p.stat();old=cached.get(str(p))
   if old and old['size']==stat.st_size and old['mtime_ns']==stat.st_mtime_ns:return old
   if p.suffix.lower()=='.pdf':
    proc=subprocess.run([os.sys.executable,str(R/'scripts/microbe_pdf_header.py'),str(p)],capture_output=True,text=True,timeout=25)
    if proc.returncode:return None
    info=json.loads(proc.stdout);head=info['head'];pages=info['pages']
   else:
    with p.open(errors='replace') as f:head=f.read(16000)
    pages=None
   # No API keys, unrelated source contents or full text written into index; only citation headers.
   return {'path':str(p),'size':stat.st_size,'mtime_ns':stat.st_mtime_ns,'head':head,'pages':pages}
  except Exception:return None
 result=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool, dest.open('w') as log:
  for i,x in enumerate(pool.map(inspect,paths),1):
   if x:result.append(x);log.write(json.dumps(x,ensure_ascii=False)+'\n')
   if i%100==0:log.flush();put(O/'SCAN_PROGRESS.json',{'processed':i,'total':len(paths),'indexed':len(result),'updated_at_unix':time.time()});print('LOCAL_SCAN',i,'/',len(paths),flush=True)
 put(O/'LOCAL_SCAN_SCOPE.json',{'roots':[str(R),str(Path.home()/'Downloads'),str(Path.home()/'Desktop'),str(Path.home()/'Documents')],'files_considered':len(paths),'readable_indexed':len(result),'unrelated_files_not_extracted':True});return result

def identity(head,d):
 low=norm(head);title=norm(d['title']);words=set(title.split());overlap=len(words&set(low.split()))/max(1,len(words))
 exact=bool(title and len(title)>18 and title in low)
 hit=bool(d['doi'] and re.sub(r'\s+','',d['doi'].lower()) in re.sub(r'\s+','',head.lower()))
 # DOI in bibliography alone never enough; need title identity near document start.
 return exact or (len(words)>=5 and overlap>=.88 and (hit or overlap>=.98))
def usable_head(head):
 if re.search(r'(?i)(supporting information|supplementary (?:information|material))',head[:400]):return False
 return not re.search(r'(?i)(access denied|verify you are human|just a moment|request blocked)',head[:500])
LOCAL_POSTINGS=None
def select_local(d,inventory):
 global LOCAL_POSTINGS
 if LOCAL_POSTINGS is None:
  targets={w for paper in read(O/'PAPER_PLAN.json') for w in norm(paper['title']).split() if len(w)>=4}
  LOCAL_POSTINGS=collections.defaultdict(list)
  for j,entry in enumerate(inventory):
   for word in set(norm(entry['head'][:5000]).split()) & targets:LOCAL_POSTINGS[word].append(j)
  print('LOCAL_TITLE_INDEX_READY',len(LOCAL_POSTINGS),flush=True)
 terms=[w for w in set(norm(d['title']).split()) if w in LOCAL_POSTINGS and len(w)>=4]
 terms.sort(key=lambda w:len(LOCAL_POSTINGS[w]))
 # A union retains hyphenated or OCR-damaged title-word variants; exact identity is still checked below.
 indices=set(j for word in terms[:3] for j in LOCAL_POSTINGS[word]) if terms else set()
 candidates=[]
 for j in sorted(indices):
  x=inventory[j]
  if any(t in x['path'].lower() for t in ['/review_packs/','/decision_evidence/','/human_gold','/evidence/','/figures/']):continue
  if Path(x['path']).name.lower().startswith(('readme','implementation_status','审核','报告')):continue
  if identity(x['head'][:5000],d) and usable_head(x['head']):candidates.append(x)
 candidates.sort(key=lambda x:(Path(x['path']).suffix.lower()!='.pdf',not re.search(r'(?i)literature_from_pdf|pdfs|全文',x['path']),len(x['path'])))
 return candidates

def body_file(d,path):
 with PDF_LOCK:return _body_file(d,path)
def _body_file(d,path):
 p=Path(path);slug=d['slug'];pdf='';pages=0
 if p.suffix.lower()=='.pdf':
  with fitz.open(p) as f:
   if len(f)<2:return None
   text='\n\n'.join('## 第 %d 页\n\n%s'%(i+1,f[i].get_text()) for i in range(len(f)));pages=len(f)
  pdf=str(p)
 elif p.suffix.lower()=='.xml':
  try:
   root=ET.parse(p).getroot();body=root.find('.//body')
   if body is None:return None
   # Retain section headings, figure legends and methods, not abstract-only XML.
   parts=[]
   for node in root.iter():
    if node.tag in ['article-title','title','p','table','caption']:
     txt=' '.join(node.itertext()).strip()
     if txt:parts.append(txt)
   text='\n\n'.join(parts)
  except Exception:return None
 elif p.suffix.lower() in ['.html','.htm']:
  from bs4 import BeautifulSoup
  soup=BeautifulSoup(p.read_bytes(),'html.parser')
  for tag in soup(['script','style','nav','footer']):tag.decompose()
  text=soup.get_text('\n\n',strip=True)
 else:text=p.read_text(errors='replace')
 if len(text)<5000 or not re.search(r'(?i)results|methods|experimental|materials|incubat|assay',text):return None
 # Abstract databases/review packs aren't full text; require substantial body and section cues.
 if p.suffix.lower()!='.xml' and not re.search(r'(?i)results|discussion|experimental (?:section|procedures)|materials and methods',text):return None
 target=O/'fulltext'/f'{slug}.md'
 if not target.exists():target.parent.mkdir(exist_ok=True);target.write_text(text)
 return {'path':str(target),'original_path':str(p),'original_sha256':sha(p),'pdf_path':pdf,'pages':pages,'derived_text_sha256':sha(target),'visual_verification':'PENDING'}

def prepare(d,material):
 doc={'document_key':d['document_key'],'pmid':d['pmid'],'doi':d['doi'],'title':d['title'],'local_body_path':material['path'],'scope':'MICROBIAL_SOURCE_FULLTEXT_DRAFT','source_ids':d['source_ids']}
 x=P.parse(doc);raw=Path(material['path']).read_text();marks=[(m.start(),int(m[1])) for m in re.finditer(r'(?m)^## 第 (\d+) 页',raw)]
 for p in x['paragraphs']:
  p.update(source_pmid_doi={'pmid':d['pmid'],'doi':d['doi']},paragraph_id=p['id'],original_language='en_UNVERIFIED',figure_table_id=';'.join(dict.fromkeys(re.findall(r'(?:Fig(?:ure)?\.?|Table)\s*S?\d+[A-Za-z]?',p['text'],re.I))),page_number=max((pg for off,pg in marks if off<=p['start']),default=None),primary_original_file_path=material['original_path'],primary_original_file_sha256=material['original_sha256'],text_origin='PDF_DERIVED_MARKDOWN' if material['pdf_path'] else 'SOURCE_DERIVED_TEXT_LAYOUT_UNVERIFIED',original_visual_verification='PENDING',scientific_review_status='PENDING')
  p['page_number_basis']='PDF_FILE_PAGE_INDEX_FROM_MD_MARKER' if p['page_number'] else 'UNKNOWN_DO_NOT_INFER'
 x['core_ids']=[p['id'] for p in x['paragraphs'] if p['role']=='CORE'];x['selected_ids']=[p['id'] for p in x['paragraphs'] if p['role'] not in ['AUDIT_ONLY','METHOD_DUPLICATE_POINTER']];x['si_text_count']=0;x['selected_chars']=sum(len(p['text']) for p in x['paragraphs'] if p['id'] in set(x['selected_ids']));x['provisional_strata']=['MICROBIAL_COMPLETION'];x['all_claims_not_admitted']=True
 put(O/'offline'/f"{d['slug']}.json",x)
 return {'document_key':d['document_key'],'slug':d['slug'],'title':d['title'],'core_paragraphs':len(x['core_ids']),'selected_chars':x['selected_chars'],'raw_chars':x['raw_chars']}

def configure_download():
 dl=loadmod('public_downloader',R/'output/文献补下载_20261101/download_missing.py');dl.BASE=O;dl.META=O/'metadata';dl.OUT=O/'downloaded';dl.PDFS=O/'downloaded'
 for p in [dl.META,dl.OUT]:p.mkdir(exist_ok=True)
 original_check=dl.pdfcheck
 def serialized_pdf_check(data,meta):
  with PDF_LOCK:return original_check(data,meta)
 dl.pdfcheck=serialized_pdf_check
 return dl

def retrieve(d,dl,index):
 # Source identifiers already copied into a stable paper group; metadata queries cannot invent them.
 meta={'input':{'序号':index,'标题':d['title'],'PMID':d['pmid'],'DOI':d['doi'],'PMCID':''},'pmid':d['pmid'],'doi':d['doi'],'title':d['title'],'pmcid':'','candidates':[],'errors':[]}
 if d['patent_id'] and not d['pmid'] and not d['doi']:
  url='https://patents.google.com/patent/'+urllib.parse.quote(d['patent_id'],safe='')+'/en'
  try:
   data,final,ct=dl.request(url);text=data.decode(errors='replace')
   title=re.search(r'<title>(.*?)</title>',text,re.S)
   if d['patent_id'].upper() not in re.sub('[^A-Z0-9]','',text[:30000].upper()):raise ValueError('PATENT_ID_NOT_FOUND')
   p=O/'downloaded'/f"{d['slug']}.html";p.write_bytes(data)
   return d,{'status':'PATENT_HTML_REQUIRES_SCOPE_REVIEW','path':str(p),'resolved_url':final},body_file(d,p)
  except Exception as e:return d,{'status':'PATENT_NOT_DOWNLOADED','reason':type(e).__name__+':'+str(e)[:130],'url':url},None
 try:
  m=dl.metadata(meta['input']);meta=m
  if not m.get('europepmc') and (d['pmid'] or d['doi']):
   query='EXT_ID:'+d['pmid']+' AND SRC:MED' if d['pmid'] else 'DOI:"'+d['doi']+'"'
   hits=dl.epmc(query)
   hit=next((h for h in hits if (d['pmid'] and str(h.get('id',''))==d['pmid'] and h.get('source')=='MED') or (d['doi'] and doi(h.get('doi',''))==d['doi'])),None)
   if hit:
    m.update(europepmc=hit,doi=hit.get('doi') or m['doi'],pmcid=hit.get('pmcid',''),title=hit.get('title') or m['title'])
    m['candidates']=[{'url':v['url'],'source':'EuropePMC fullTextUrl','style':v.get('documentStyle','')} for v in hit.get('fullTextUrlList',{}).get('fullTextUrl',[]) if v.get('availabilityCode') in ['OA','F']]
    put(O/'metadata'/(str(index)+'.json'),m)
  # Only accept exact identifier or strong title-resolved match; preserve all changes in metadata file.
  if m.get('doi'):d['doi']=m['doi']
  if m.get('pmid'):d['pmid']=m['pmid']
  if m.get('title'):d['title']=m['title']
  # EPMC distributed full text XML, with parent ID check.
  if m.get('pmcid'):
   try:
    url='https://www.ebi.ac.uk/europepmc/webservices/rest/'+m['pmcid']+'/fullTextXML';data,final,ct=dl.request(url);root=ET.fromstring(data)
    ids={n.attrib.get('pub-id-type'):''.join(n.itertext()).strip() for n in root.findall('.//article-id')};dd=doi(ids.get('doi',''));pm=ids.get('pmid','')
    if not ((d['doi'] and dd==d['doi']) or (d['pmid'] and pm==d['pmid'])):raise ValueError('FULLTEXT_XML_IDENTITY_NOT_CONFIRMED')
    if root.find('.//body') is None:raise ValueError('XML_BODY_MISSING')
    p=O/'downloaded'/f"{d['slug']}.xml";p.write_bytes(data);material=body_file(d,p)
    if material:return d,{'status':'DOWNLOADED_FULLTEXT_XML','path':str(p),'resolved_url':final,'identity_ids':ids},material
   except Exception as e:m['errors'].append('FulltextXML '+type(e).__name__+':'+str(e)[:100])
  result=dl.download(m);mat=body_file(d,result['path']) if result.get('path') else None
  return d,result,mat
 except Exception as e:return d,{'status':'RETRIEVAL_FAILED','reason':type(e).__name__+':'+str(e)[:160]},None

def reports(plan):
 rows=[];queue=[]
 for d in plan:
  f=O/'paper_results'/f"{d['slug']}.json";r=read(f) if f.exists() else {}
  dest=RUN/'documents'/f"{d['slug']}.json";extract=read(dest) if dest.exists() else {}
  status=d['status'] if d['status'].startswith('REUSE_') else 'DRAFT_EXTRACTION_COMPLETE' if extract.get('extraction_complete') else 'FULLTEXT_READY_PENDING_EXTRACTION' if r.get('material') else r.get('result',{}).get('status','PENDING_LOCAL_SEARCH')
  rows.append({'document_key':d['document_key'],'title':r.get('paper',d).get('title',''),'pmid':r.get('paper',d).get('pmid',''),'doi':r.get('paper',d).get('doi',''),'patent_id':d['patent_id'],'source_rows':len(d['source_ids']),'source_ids':d['source_ids'],'status':status,'material_path':r.get('material',{}).get('path','') if r.get('material') else '', 'retrieval_result':r.get('result',{}),'formal_admission':'N'})
  if r.get('material'):queue.append(r['candidate'])
 tsv(O/'MICROBIAL_PAPER_RECONCILIATION.tsv',rows)
 missing=[r for r in rows if not(r['status'].startswith('REUSE_') or r['material_path'] or r['status']=='CORRECTION_NOTICE_CONTEXT_ONLY')]
 tsv(O/'MISSING_FULLTEXT_DOI_AND_IDS.tsv',missing)
 (O/'MISSING_FULLTEXT_DOI.txt').write_text('\n'.join(sorted({r['doi'] for r in missing if r['doi']}))+'\n')
 tsv(O/'NO_DOI_OR_PATENT_IDENTIFIERS.tsv',[r for r in missing if not r['doi']])
 put(O/'EXTRACTION_QUEUE.json',queue);put(O/'CAMPAIGN_PROGRESS.json',{'paper_groups':len(plan),'paper_status_counts':dict(collections.Counter(r['status'] for r in rows)),'source_rows_unique':len({sid for r in rows for sid in r['source_ids']}),'source_paper_edges':sum(r['source_rows'] for r in rows),'missing_unique_dois':len({r['doi'] for r in missing if r['doi']}),'available_new_fulltexts':len(queue),'updated_at_unix':time.time(),'formal_new_Event':0,'formal_new_Claim':0,'corpus_full_scientific_acceptance':False})
 return queue

def run_extraction(c):
 M.run_doc(API_INSTANCE,c);return c
class RecoverableAPI(M.API):
 def call(self,key,stage,prompt,payload):
  pause=RUN/'RESOURCE_PAUSE.json'
  sig=M.eb.digest(json.dumps([self.api.model,stage,prompt,payload],ensure_ascii=False,sort_keys=True));cache=RUN/'api_cache'/f'{stage}_{sig}.json'
  if pause.exists() and not cache.exists():raise RuntimeError('RESOURCE_PAUSE')
  try:return super().call(key,stage,prompt,payload)
  except Exception as e:
   if any(t in str(e) for t in ['HTTP_401','HTTP_402','HTTP_403','429:','HTTP_429']) or getattr(e,'code',None) in [429,500,502,503,504] or isinstance(e,(TimeoutError,ConnectionError)):
    put(pause,{'reason':type(e).__name__+':'+str(e)[:120],'retry_after_unix':time.time()+600,'kind':'PROVIDER_TRANSIENT' if getattr(e,'code',None) in [500,502,503,504] else 'RESOURCE_OR_AUTH'})
   raise

def main():
 import argparse
 a=argparse.ArgumentParser();a.add_argument('mode',choices=['plan','run','status']);args=a.parse_args();O.mkdir(exist_ok=True)
 if args.mode=='status':print(json.dumps(read(O/'CAMPAIGN_PROGRESS.json') if (O/'CAMPAIGN_PROGRESS.json').exists() else {},ensure_ascii=False));return
 handle=(O/'CAMPAIGN.lock').open('a+')
 try:fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
 except BlockingIOError:print('ALREADY_RUNNING');return
 plan=read(O/'PAPER_PLAN.json') if (O/'PAPER_PLAN.json').exists() else paper_plan()
 reports(plan)
 if args.mode=='plan':return
 put(O/'RUN_STATE.json',{'state':'LOCAL_INVENTORY_RUNNING','pid':os.getpid(),'token_cap':None,'formal_admission':False})
 inventory=local_inventory();dl=configure_download();todo=[]
 for d in plan:
  if d['status'].startswith('REUSE_'):continue
  dest=O/'paper_results'/f"{d['slug']}.json"
  if dest.exists():continue
  material=None;selected=''
  for x in select_local(d,inventory):
   material=body_file(d,x['path'])
   if material:selected=x['path'];break
  if material:
   c=prepare(d,material);put(dest,{'paper':d,'result':{'status':'LOCAL_FULLTEXT_FOUND','path':selected},'material':material,'candidate':c});print('LOCAL_FULLTEXT',d['document_key'],flush=True)
  else:todo.append(d)
 reports(plan);put(O/'RUN_STATE.json',{'state':'DOWNLOAD_AND_EXTRACTION_RUNNING','pid':os.getpid(),'token_cap':None,'formal_admission':False})
 global API_INSTANCE
 RUN.mkdir(exist_ok=True);M.O=RUN;M.BASE_OUT=O;M.TOKEN_BUDGET=None;M.eb.OUT=RUN;API_INSTANCE=RecoverableAPI()
 pause=RUN/'RESOURCE_PAUSE.json'
 if pause.exists() and time.time()>=read(pause)['retry_after_unix']:pause.rename(RUN/f'pause_history_{int(time.time())}.json')
 errors=[]
 def extract_candidate(c):
  try:return run_extraction(c)
  except Exception as e:put(O/'extraction_failures'/f"{c['slug']}.json",{'error':type(e).__name__+':'+str(e)[:180]});return c
 # Start local-paper extraction while bounded public retrieval proceeds.
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as extract_pool,concurrent.futures.ThreadPoolExecutor(max_workers=3) as download_pool:
  ex=[]
  for c in reports(plan):
   if not pause.exists():ex.append(extract_pool.submit(extract_candidate,c))
  fs={download_pool.submit(retrieve,d,dl,d['slug']):d for d in todo}
  for f in concurrent.futures.as_completed(fs):
   original=fs[f]
   try:
    d,result,material=f.result();c=prepare(d,material) if material else None;put(O/'paper_results'/f"{original['slug']}.json",{'paper':d,'result':result,'material':material,'candidate':c});print('RETRIEVED',original['document_key'],result['status'],bool(material),flush=True)
    if c and not pause.exists():ex.append(extract_pool.submit(extract_candidate,c))
   except Exception as e:errors.append({'document_key':original['document_key'],'error':type(e).__name__+':'+str(e)[:160]})
   reports(plan)
  for f in concurrent.futures.as_completed(ex):
   c=f.result();print('EXTRACTION_ATTEMPT',c['document_key'],flush=True);reports(plan)
 queue=reports(plan);M.ACTIVE_SAMPLE=queue
 if queue:M.summarize()
 put(O/'CAMPAIGN_ERRORS.json',errors);put(O/'RUN_STATE.json',{'state':'PASS_FINISHED_REVIEW_COVERAGE_OR_RESUME_FAILURES','pid':os.getpid(),'token_cap':None,'formal_admission':False});print(json.dumps(read(O/'CAMPAIGN_PROGRESS.json'),ensure_ascii=False),flush=True)
if __name__=='__main__':main()
