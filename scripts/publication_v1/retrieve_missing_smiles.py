"""Retrieve candidates only; never admit same-name structures into scientific events."""
from pathlib import Path
import csv,json,sqlite3,urllib.request,urllib.parse,time,hashlib
from rdkit import Chem
R=Path(__file__).resolve().parents[2];O=R/'outputs/chemical_structure_retrieval';O.mkdir(exist_ok=True);cache=O/'pubchem_raw';cache.mkdir(exist_ok=True)
p=json.loads((R/'data/curation/publication_v1/current.json').read_text());c=sqlite3.connect('file:'+str(R/p['database'])+'?mode=ro',uri=True);c.row_factory=sqlite3.Row
jobs=[]
for r in c.execute('select event_id,substrate_name,product_name,substrate_smiles,product_smiles from event'):
 for role in ['substrate','product']:
  if not r[role+'_smiles'] and r[role+'_name'].strip():jobs.append({'event_id':r['event_id'],'role':role,'original_name':r[role+'_name'].strip()})
c.close();names=sorted({r['original_name'] for r in jobs});results={}
for name in names:
 key=hashlib.sha256(name.encode()).hexdigest();f=cache/(key+'.json');url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+urllib.parse.quote(name,safe='')+'/property/IsomericSMILES,CanonicalSMILES,InChIKey,MolecularFormula/JSON'
 if f.exists():res=json.loads(f.read_text())
 else:
  try:
   with urllib.request.urlopen(url,timeout=18) as h:data=json.load(h)
   candidates=data.get('PropertyTable',{}).get('Properties',[])
   res={'name':name,'url':url,'accessed_utc':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'candidates':candidates,'status':'NAME_MATCH_REQUIRES_SOURCE_IDENTITY' if candidates else 'NO_MATCH'}
  except Exception as e:res={'name':name,'url':url,'status':'RETRIEVAL_FAILED','error':str(e),'candidates':[]}
  f.write_text(json.dumps(res,ensure_ascii=False,indent=2));time.sleep(.3)
 results[name]=res
 rows=[]
 for j in jobs:
  res=results.get(j['original_name']);
  if res is None:continue
  for q in res['candidates'] or [{}]:
   sm=q.get('SMILES') or q.get('IsomericSMILES') or q.get('ConnectivitySMILES') or q.get('CanonicalSMILES') or '';m=Chem.MolFromSmiles(sm) if sm else None
   rows.append(dict(j,status=res['status'],cid=q.get('CID',''),smiles=sm,inchikey=q.get('InChIKey',''),formula=q.get('MolecularFormula',''),rdkit_valid=bool(m),source_url=res['url'],formal_writeback='N'))
 with (O/'MISSING_SMILES_CANDIDATES.tsv').open('w') as out:
  w=csv.DictWriter(out,fieldnames=['event_id','role','original_name','status','cid','smiles','inchikey','formula','rdkit_valid','source_url','formal_writeback'],delimiter='\t');w.writeheader();w.writerows(rows)
 (O/'PROGRESS.json').write_text(json.dumps({'missing_event_roles':len(jobs),'unique_names':len(names),'queried':len(results),'candidate_names':sum(bool(v['candidates']) for v in results.values()),'complete':len(results)==len(names)},indent=2))
 print(len(results),len(names),name,results[name]['status'],flush=True)
