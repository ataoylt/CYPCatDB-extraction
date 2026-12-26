from pathlib import Path
import json,csv,time,urllib.request,urllib.parse,hashlib,concurrent.futures
R=Path(__file__).resolve().parents[2];O=R/'outputs/chemical_structure_retrieval';C=O/'additional_sources_raw';C.mkdir(exist_ok=True)
names=sorted({json.loads(p.read_text())['name'] for p in (O/'pubchem_raw').glob('*.json')})
# Also include names not yet reached by PubChem.
import sqlite3
ptr=json.loads((R/'data/curation/publication_v1/current.json').read_text());db=sqlite3.connect('file:'+str(R/ptr['database'])+'?mode=ro',uri=True)
for a,b,c,d in db.execute('select substrate_name,substrate_smiles,product_name,product_smiles from event'):
 for name,sm in [(a,b),(c,d)]:
  if name and not sm:names.append(name.strip())
names=sorted(set(names));db.close()
def run(source):
 out=[]
 for i,name in enumerate(names):
  url=('https://www.ebi.ac.uk/chebi/backend/api/public/es_search/?'+urllib.parse.urlencode({'term':name,'page':1,'size':100}) if source=='ChEBI' else 'https://www.npatlas.org/api/v1/compounds/full/?'+urllib.parse.urlencode({'name':name,'limit':100}))
  f=C/(source+'_'+hashlib.sha256(name.encode()).hexdigest()+'.json')
  if f.exists():r=json.loads(f.read_text())
  else:
   try:
    data=json.load(urllib.request.urlopen(url,timeout=20));r={'name':name,'source':source,'url':url,'retrieved_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'response':data,'status':'RETRIEVED'}
   except Exception as e:r={'name':name,'source':source,'url':url,'status':'RETRIEVAL_FAILED','error':str(e)}
   f.write_text(json.dumps(r,ensure_ascii=False,indent=2));time.sleep(.4 if source=='ChEBI' else 3.1)
  data=r.get('response',{});hits=[x['_source'] for x in data.get('results',[])] if source=='ChEBI' and isinstance(data,dict) else data if isinstance(data,list) else []
  for h in hits:
   sm=h.get('smiles') or h.get('SMILES') or '';out.append({'query_name':name,'source':source,'accession':h.get('chebi_accession') or h.get('npaid',''),'matched_name':h.get('name',''),'smiles':sm,'inchikey':h.get('inchikey',''),'status':'CANDIDATE_IDENTITY_REVIEW_REQUIRED','url':url})
  with (O/(source+'_CANDIDATES.tsv')).open('w') as fh:
   w=csv.DictWriter(fh,fieldnames=['query_name','source','accession','matched_name','smiles','inchikey','status','url'],delimiter='\t');w.writeheader();w.writerows(out)
  (O/(source+'_PROGRESS.json')).write_text(json.dumps({'queried':i+1,'total':len(names),'candidates':len(out),'last_status':r['status']}))
  if source=='NPAtlas' and '403' in r.get('error',''):break # use documented public bulk alternative, not repeated forbidden calls
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:list(ex.map(run,['ChEBI','NPAtlas']))
