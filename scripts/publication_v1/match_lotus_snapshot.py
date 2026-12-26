from pathlib import Path
import json,csv,time
R=Path(__file__).resolve().parents[2];O=R/'outputs/chemical_structure_retrieval';f=O/'bulk/LOTUS_7085061_compounds.tsv'
while not Path(str(f)+'.provenance.json').exists():
 if Path(str(f)+'.error.json').exists():raise SystemExit('LOTUS download failed; inspect error log')
 time.sleep(5)
keys={}
for p in (O/'pubchem_raw').glob('*.json'):
 j=json.loads(p.read_text())
 for c in j.get('candidates',[]):
  if c.get('InChIKey'):keys.setdefault(c['InChIKey'],set()).add(j['name'])
rows=[]
with f.open() as h:
 for x in csv.DictReader(h,delimiter='\t'):
  for name in keys.get(x.get('inchiKey',''),[]):rows.append({'query_name':name,'source':'LOTUS_ZENODO_7085061_2022_SNAPSHOT','wikidataId':x['wikidataId'],'smiles':x.get('isomericSmiles') or x.get('canonicalSmiles'),'inchikey':x['inchiKey'],'status':'EXACT_INCHIKEY_CROSSREFERENCE_NOT_ORIGINAL_PAPER_IDENTITY_CONFIRMATION'})
with (O/'LOTUS_CANDIDATES.tsv').open('w') as h:
 w=csv.DictWriter(h,fieldnames=['query_name','source','wikidataId','smiles','inchikey','status'],delimiter='\t');w.writeheader();w.writerows(rows)
print('LOTUS cross-reference matches',len(rows),flush=True)
