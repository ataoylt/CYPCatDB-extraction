from pathlib import Path
import importlib.util,json,hashlib,time
R=Path(__file__).resolve().parents[1]
s=importlib.util.spec_from_file_location('campaign',R/'scripts/complete_microbe_corpus.py');c=importlib.util.module_from_spec(s);s.loader.exec_module(c)
O=c.O;plan=c.read(O/'PAPER_PLAN.json')
for f in (O/'paper_results').glob('*.json'):
 x=c.read(f);d=x['paper']
 if x.get('result',{}).get('status')=='FULLTEXT_XML_ONLY' and not x.get('material'):
  if d['document_key']=='PMID:35388094':
   x['result']['status']='CORRECTION_NOTICE_CONTEXT_ONLY';x['result']['scope_note']='Full correction notice exists, not primary catalytic article; original referenced DOI 10.1038/s41598-019-52274-7 requires separate linkage, no catalysis inferred.';c.put(f,x)
  else:
   mat=c.body_file(d,x['result']['path'])
   if mat:x['material']=mat;x['candidate']=c.prepare(d,mat);c.put(f,x)
# One overfull source paragraph: divide original offsets, never fabricate quote text.
for f in (O/'extraction/documents').glob('*.json'):
 d=c.read(f)
 if d.get('extraction_complete'):continue
 offline=O/'offline'/f.name;x=c.read(offline);failed={eid for e in d.get('errors',[]) if e.get('error')=='OUTPUT_LENGTH' for eid in e.get('ids',[])}
 if failed:
  changed=[]
  for p in x['paragraphs']:
   if p['id'] not in failed:changed.append(p);continue
   for j,a in enumerate(range(p['start'],p['end'],400)):
    q=dict(p);q.update(id=p['id']+'R'+str(j),paragraph_id=p['id']+'R'+str(j),start=a,end=min(a+400,p['end']));q['text']=Path(p['source_path']).read_text(errors='replace')[q['start']:q['end']];changed.append(q)
  c.put(O/'repair_history'/f.name,{'before_offline_sha256':c.sha(offline),'failed_ids':sorted(failed),'reason':'OUTPUT_LENGTH_SINGLE_PARAGRAPH','all_quotes_preserved_from_original_offsets':True})
  x['paragraphs']=changed;x['core_ids']=[p['id'] for p in changed if p['role']=='CORE'];c.put(offline,x)
queue=c.reports(plan);m=c.M;m.O=O/'extraction';m.BASE_OUT=O;m.ACTIVE_SAMPLE=queue;m.TOKEN_BUDGET=None;m.eb.OUT=m.O;api=c.RecoverableAPI()
for q in queue:
 f=m.O/'documents'/f"{q['slug']}.json"
 if not f.exists() or not c.read(f).get('extraction_complete'):
  print('TAIL_EXTRACT',q['document_key'],flush=True);m.run_doc(api,q);c.reports(plan)
m.summarize();c.reports(plan);c.put(O/'RUN_STATE.json',{'state':'ACCESSIBLE_FULLTEXTS_EXTRACTED_PENDING_DELIVERY_VALIDATION','updated_at_unix':time.time(),'token_cap':None,'formal_admission':False})
