"""Final35 validation only. Evidence comes from source offsets, never model-generated quotes."""
from pathlib import Path
import json,csv,re,hashlib,threading,collections,concurrent.futures,importlib.util,os,argparse
ROOT=Path(__file__).resolve().parents[1];O=ROOT/'outputs/PCYPCatDB_final_validation35_20261102'
spec=importlib.util.spec_from_file_location('eb',ROOT/'scripts/evidence_bound_extractor.py');eb=importlib.util.module_from_spec(spec);spec.loader.exec_module(eb);eb.OUT=O
BASE_OUT=O; ACTIVE_SAMPLE=None; TOKEN_BUDGET=2000000
import sys
if str(ROOT/'scripts') not in sys.path:sys.path.insert(0,str(ROOT/'scripts'))
from pcyp_extraction.evidence_validator import normalize_field, validate as validate_local
from pcyp_extraction.adaptive_verifier import risk as assess_risk
from pcyp_extraction.paper_classifier import layers as experiment_layers, classify as classify_layers, classify_screening
FIELDS=eb.FIELDS+['polarity','linkage']
LOCK=threading.RLock();RESERVED=0;CACHE={}
def read(p):return json.loads(p.read_text())
def save(p,x):eb.put(p,x)
def tokens():
 p=O/'API_USAGE.jsonl'
 return sum(json.loads(l).get('usage',{}).get('total_tokens',0) for l in p.read_text().splitlines()) if p.exists() else 0
class CostStop(Exception):pass
class API:
 def __init__(self):self.api=eb.API()
 def call(self,key,stage,prompt,payload):
  global RESERVED
  if 'json' not in prompt.lower():raise ValueError('JSON_MODE_PROMPT_MISSING_JSON_KEYWORD_NO_REQUEST_SENT')
  sig=eb.digest(json.dumps([self.api.model,stage,prompt,payload],ensure_ascii=False,sort_keys=True))
  dest=O/'api_cache'/f'{stage}_{sig}.json'
  if dest.exists():return read(dest)['parsed']
  reserve=len(json.dumps(payload,ensure_ascii=False).encode())+len(prompt.encode())+14000
  with LOCK:
   if TOKEN_BUDGET is not None and tokens()+RESERVED+reserve>TOKEN_BUDGET:raise CostStop('PILOT_2M_TOKEN_GUARD')
   if (O/'STOP').exists():raise CostStop('STOP_FLAG')
   RESERVED+=reserve
   with (O/'REQUEST_DOCUMENT_MAP.jsonl').open('a') as f:f.write(json.dumps({'document_key':key,'request_hash':sig,'stage':stage})+'\n')
  try:return self.api.call(O,stage,prompt,payload)
  finally:
   with LOCK:RESERVED-=reserve

BASE=eb.COMMON+''' VERBATIM-FIRST HARD RULE: NEVER return original_quote, evidence_text, translations or invented quotations. Return paragraph IDs only. Every extracted value is an AI interpretation, not original evidence. Do not concatenate evidence spans into a purported original sentence. Missing same-experiment linkage -> HOLD. Only CYP-relevant observations; non-CYP controls get brief principal-enzyme context, not every unrelated gene/method. Background/prior citations are not current facts. Gene catalogs, omics feature tables, protein binding and expression are not single-CYP catalysis.'''
CLASS=BASE+''' Return JSON {"paper_class":"CYP_CATALYSIS|PATHWAY_ENGINEERING|NON_CYP|EXPRESSION_CONTEXT|INTERACTION_CONTEXT|UNCERTAIN","evidence_ids":[],"limitations":"brief"}. CYP mention alone insufficient.'''
EXTRACT=BASE+''' Extract ALL distinct relevant experimental observations from CORE. CONTEXT resolves identity, construct, strain, concentration/time/control and antecedents; not separate new experiments. Preserve positives, negatives, substrate scope, tentative products and fusion/multienzyme attribution limits. Resolve latter/former only when unambiguous; otherwise unknown and ambiguity. Return compact JSON {"facts":[{"kind":"ENUM","enzyme_type":"CYP|NON_CYP|FUSION_CYP_OTHER|UNKNOWN","f":{"enzyme":["short value",["ID"]],...},"ambiguities":[]}],"covered":[],"has_more":false}. Field format [short value,evidence-ID array]; each nonempty field has its own IDs. Fields: '''+','.join(FIELDS)+'. kinds:'+','.join(eb.KINDS)+'''. linkage field must describe why enzyme/substrate/product belong to SAME experiment using IDs, not just cooccurrence. No invented SMILES or accessions. Generic Methods are identity/condition context, not observations. No one-fact-per-background sentence. Every CORE ID must be in covered, including no-fact passages. If output cannot fit set has_more=true; no silent omissions.'''
VERIFY=BASE+''' Independently check each proposed fact and each field against ITS cited IDs plus supplied antecedents. Check named CYP/strain/construct, polarity, substrate-product direction, prior vs current, quantitative values, fusion/domain/host roles, and same experiment. Return compact JSON {"reviews":[[0,"SUPPORTED",[]],[1,"HOLD",["short reason"]]]}. Return every index exactly once. Do not rewrite corrections. Ambiguity or unsupported field -> HOLD. SUPPORTED is text-level AI judgment, never independent human gold.'''

def validate(f,allowed):
 bad=[]
 if any(k in f for k in ['original_quote','evidence_text','verbatim_quote']):bad.append('MODEL_QUOTE_GENERATION_FORBIDDEN')
 if f.get('kind') not in eb.KINDS:bad.append('BAD_KIND')
 if f.get('enzyme_type') not in eb.TYPES:bad.append('BAD_ENZYME_TYPE')
 if not isinstance(f.get('f'),dict):return bad+['BAD_FIELDS']
 for k,v in f['f'].items():
  if k not in FIELDS:bad.append('FORBIDDEN_FIELD:'+k);continue
  if not isinstance(v,list) or len(v)!=2 or not isinstance(v[0],str) or not isinstance(v[1],list):bad.append('SCHEMA:'+k);continue
  if v[0] and (not v[1] or any(i not in allowed for i in v[1])):bad.append('UNBOUND:'+k)
 return bad

def quote(doc,field,value,p):
 path=p['source_path']
 if path not in CACHE:
  CACHE[path]={'text':Path(path).read_text(errors='replace'),'sha':hashlib.sha256(Path(path).read_bytes()).hexdigest()}
 raw=CACHE[path];q=raw['text'][p['start']:p['end']]
 if q!=p['text'] or raw['sha']!=p['source_sha256']:raise ValueError('SOURCE_QUOTE_OR_HASH_MISMATCH')
 return {'original_quote':q,'original_language':p['original_language'],'source_pmid_doi':p['source_pmid_doi'],'source_path':path,'source_file_sha256':p['source_sha256'],'primary_original_file_path':p['primary_original_file_path'],'primary_original_file_sha256':p['primary_original_file_sha256'],'section':p['section'],'page_number':p['page_number'],'page_number_basis':p['page_number_basis'],'paragraph_id':p['id'],'figure_table_id':p['figure_table_id'],'evidence_role':{'enzyme':'Enzyme','substrate':'Substrate','product':'Product','linkage':'Linkage'}.get(field,field),'quote_match_status':'EXACT_SOURCE_FILE_SPAN_NOT_PDF_VISUAL_CERTIFICATION','curator_interpretation':value,'interpretation_origin':'AI_FIELD_EXTRACTION_NOT_EVIDENCE','scientific_review_status':'PENDING','original_visual_verification':'PENDING','text_origin':p['text_origin'],'field':field,'start':p['start'],'end':p['end']}

def run_doc(api,c):
 dest=O/'documents'/f"{c['slug']}.json"
 if dest.exists() and read(dest).get('extraction_complete'):return
 x=read(BASE_OUT/'offline'/f"{c['slug']}.json");d=x['document'];key=d['document_key'];
 if key!=c['document_key'] or hashlib.sha256(Path(d['local_body_path']).read_bytes()).hexdigest()!=x['source_sha256']:raise ValueError('SOURCE_CHANGED_OR_SCOPE_ID_MISMATCH_NO_API_SENT')
 ps=x['paragraphs'];by={p['id']:p for p in ps};ix={p['id']:i for i,p in enumerate(ps)}
 core=[by[i] for i in x['core_ids']];registry=[];n=0
 for p in ps:
  if p['role'] in ['ENTITY_CONTEXT','METHOD_CONTEXT','SI_IDENTITY_CONTEXT','SI_CATALOG_CONTEXT'] and n+len(p['text'])<=4500:registry.append(p);n+=len(p['text'])
 scope=api.call(key,'scope',CLASS,{'title':d['title'],'evidence':[{'id':p['id'],'text':p['text']} for p in registry[:4]+core[:2]]})
 facts=[];covered=[];errors=[]
 def one(part,depth=0):
  ids={p['id'] for p in part};ctx={p['id']:p for p in registry}
  for p in part:
   for j in range(max(0,ix[p['id']]-1),min(len(ps),ix[p['id']]+2)):
    if ps[j]['id'] not in ids:ctx[ps[j]['id']]=ps[j]
   if p.get('table_header_evidence_id') in by:ctx[p['table_header_evidence_id']]=by[p['table_header_evidence_id']]
  allowed=ids|set(ctx);payload={'paper_scope_provisional':scope,'CORE':[{'id':p['id'],'text':p['text'],'material':p['material_type']} for p in part],'CONTEXT':[{'id':p['id'],'text':p['text']} for p in ctx.values()]}
  try:
   r=api.call(key,'extract',EXTRACT,payload)
   if r.get('has_more'):raise eb.Truncated('EXPLICIT_CONTINUATION')
   if not ids.issubset(set(r.get('covered',[]))):
    r=api.call(key,'coverage_repair',EXTRACT+' covered must include all required_ids.',dict(payload,required_ids=sorted(ids)))
    if not ids.issubset(set(r.get('covered',[]))):raise eb.Truncated('INCOMPLETE_COVERAGE')
   ff=r.get('facts',[])
   if not isinstance(ff,list):raise eb.Truncated('INVALID_FACTS')
   for f in ff:
    if not isinstance(f,dict):continue
    f['original_model_field_representation']=f.get('f',{})
    f['f']={k:[normalize_field(v)[0],normalize_field(v)[1]] for k,v in f.get('f',{}).items()}
    f['binding_errors']=validate(f,allowed);facts.append(f)
   covered.extend(ids)
  except eb.Truncated as e:
   if len(part)>1 and depth<8:
    k=len(part)//2;one(part[:k],depth+1);one(part[k:],depth+1)
   else:errors.append({'ids':sorted(ids),'error':str(e)})
  except Exception as e:errors.append({'ids':sorted(ids),'error':type(e).__name__+':'+str(e)[:120]})
 for part in eb.chunks(core,8000):
  one(part)
  if (O/'STOP').exists():break
 unique={}
 for f in facts:
  sig=eb.digest(json.dumps([f.get('kind'),f.get('enzyme_type'),{k:v[0] for k,v in f.get('f',{}).items() if isinstance(v,list) and len(v)==2}],sort_keys=True))
  f['signature']=sig
  if sig not in unique:unique[sig]=f
  else:
   for k,v in f.get('f',{}).items():
    if k in unique[sig]['f'] and isinstance(v,list) and len(v)==2:unique[sig]['f'][k][1]=sorted(set(unique[sig]['f'][k][1])|set(v[1]))
 facts=list(unique.values())
 for off in range(0,len(facts),10):
  fs=facts[off:off+10];needed=set()
  for f in fs:
   for v in f.get('f',{}).values():
    if isinstance(v,list) and len(v)==2 and isinstance(v[1],list):
     for eid in v[1]:
      if eid in ix:
       for j in range(max(0,ix[eid]-1),min(len(ps),ix[eid]+2)):needed.add(ps[j]['id'])
  local_checks=[validate_local(f,by) for f in fs]
  risks=[assess_risk(f,v,len(set(re.findall(r'CYP\\d+[A-Za-z]*\\d*',' '.join(str(ff.get('f',{}).get('enzyme','')) for ff in facts),re.I)))) for f,v in zip(fs,local_checks)]
  active=[i for i,risk in enumerate(risks) if risk['requires_AI_semantic_review']]
  reviews={i:[i,'HOLD',['LOCAL_INTEGRITY_ONLY_CONTEXT_NOT_SEMANTIC_APPROVAL']] for i in range(len(fs)) if i not in active};counts=collections.Counter({i:1 for i in reviews})
  try:
   if active:
    r=api.call(key,'verify',VERIFY,{'facts':[{k:fs[i][k] for k in ['kind','enzyme_type','f']} for i in active],'evidence':[{'id':i,'text':by[i]['text']} for i in sorted(needed)]})
    for row in r.get('reviews',[]):
     if isinstance(row,list) and len(row)==3 and isinstance(row[0],int) and 0<=row[0]<len(active):
      i=active[row[0]];reviews[i]=[i,row[1],row[2]];counts[i]+=1
  except Exception:pass
  for f,v,risk in zip(fs,local_checks,risks):
   f['four_layer_experiment']=experiment_layers(f,v);f['adaptive_verification_risk']=risk
  for i,f in enumerate(fs):
   v=reviews.get(i,[i,'HOLD',['VERIFIER_RESULT_MISSING']])
   if counts.get(i)!=1:v=[i,'HOLD',['VERIFIER_INDEX_INVALID']]
   f['AI_semantic_review']=v;f['machine_status']='AI_TEXT_BOUND_CANDIDATE' if v[1]=='SUPPORTED' and not f['binding_errors'] and not f.get('ambiguities') else 'HOLD'
   if f['kind'] in ['CATALYTIC_POSITIVE','CATALYTIC_NEGATIVE'] and not f['f'].get('linkage',[''])[0]:f['machine_status']='HOLD';f['binding_errors'].append('SAME_EXPERIMENT_LINKAGE_MISSING')
   f['field_evidence']={}
   for name,pair in f.get('f',{}).items():
    if name in FIELDS and isinstance(pair,list) and len(pair)==2 and pair[0] and isinstance(pair[1],list):
     f['field_evidence'][name]=[quote(d,name,pair[0],by[e]) for e in pair[1] if e in by]
   if any(e['text_origin'].startswith('SI_') for evs in f['field_evidence'].values() for e in evs):f['machine_status']='HOLD';f['binding_errors'].append('SI_PARENT_LAYOUT_SPECTRA_UNVERIFIED')
   f['scientific_review_status']='PENDING';f['human_review_status']='PENDING';f['formal_admission']='N';f['chemical_structure_verification']='NOT_DONE'
 save(dest,{'document_key':key,'scope':scope,'paper_type_four_layer_provisional':classify_layers(scope.get('paper_class',''),[f['four_layer_experiment'] for f in facts]),'paper_screening_stage_A':classify_screening(scope.get('paper_class',''),[(f,validate_local(f,by)) for f in facts],d['title']),'scientific_admission_stage_C':'HOLD_UNTIL_INDEPENDENT_EVIDENCE_REVIEW','facts':facts,'covered_ids':sorted(set(covered)),'core_ids':x['core_ids'],'extraction_complete':not errors and set(covered)==set(x['core_ids']),'errors':errors,'excluded_passage_recall':'HUMAN_GOLD_PENDING','formal_admission':'N'})
 with LOCK:print(json.dumps({'document':key,'facts':len(facts),'covered':len(set(covered)),'core':len(core),'errors':len(errors)}),flush=True)

def summarize():
 sample=ACTIVE_SAMPLE or read(BASE_OUT/'FINAL35_SAMPLE_LOCKED.json')
 docs=[read(p) for p in (O/'documents').glob('*.json')];rows=[];evidence=[];u=collections.defaultdict(collections.Counter);mapping={}
 if (O/'REQUEST_DOCUMENT_MAP.jsonl').exists():
  for l in (O/'REQUEST_DOCUMENT_MAP.jsonl').read_text().splitlines():
   m=json.loads(l);mapping[m['request_hash']]=m['document_key']
 if (O/'API_USAGE.jsonl').exists():
  for l in (O/'API_USAGE.jsonl').read_text().splitlines():
   r=json.loads(l);key=mapping.get(r['request_hash'],'UNASSIGNED')
   for k,v in r['usage'].items():
    if isinstance(v,(int,float)):u[key][k]+=v
   u[key]['returned_calls']+=1
 for d in docs:
  for f in d['facts']:
   fid=eb.digest(d['document_key']+f['signature'])[:24];row={'fact_id':fid,'document_key':d['document_key'],'kind':f['kind'],'enzyme_type':f['enzyme_type'],'machine_status':f['machine_status'],'scientific_review_status':'PENDING','formal_admission':'N','interpretation_origin':'AI_EXTRACTION_NOT_ORIGINAL_EVIDENCE'}
   for k,v in f['f'].items():
    if k in FIELDS and isinstance(v,list) and len(v)==2:row['extracted_'+k]=v[0]
   rows.append(row)
   for name,evs in f['field_evidence'].items():
    for e in evs:evidence.append(dict(fact_id=fid,**e))
 eb.tsv(O/'EXPERIMENT_FACTS_AI_INTERPRETATIONS_NOT_ADMITTED.tsv',rows,fields=list(dict.fromkeys(k for r in rows for k in r)) or ['fact_id'])
 eb.tsv(O/'ORIGINAL_VERBATIM_FIELD_EVIDENCE.tsv',evidence,fields=list(evidence[0]) if evidence else ['fact_id'])
 per=[]
 for c in sample:
  key=c['document_key'];r=next((d for d in docs if d['document_key']==key),None)
  per.append({'document_key':key,'stratum':c.get('assigned_stratum','FULL_REMAINDER'),'extraction_complete':r['extraction_complete'] if r else False,'tokens':u[key].get('total_tokens',0),'returned_calls':u[key].get('returned_calls',0),'drafts':len(r['facts']) if r else 0,'human_validated_facts':None,'validated_facts_per_million_tokens':None,'new_events_per_million_tokens':None,'human_seconds_per_fact':None,'metrics_state':'INDEPENDENT_HUMAN_GOLD_PENDING'})
 eb.tsv(O/'PER_PAPER_COST_AND_YIELD.tsv',per)
 save(O/'PILOT_RUN_SUMMARY.json',{'expected_papers':len(sample),'papers_with_results':len(docs),'extraction_complete':sum(d['extraction_complete'] for d in docs),'AI_interpretation_rows_not_Event_count':len(rows),'original_quote_records':len(evidence),'returned_tokens':tokens(),'mean_tokens_per_expected_paper':tokens()/len(sample),'human_precision':None,'human_recall':None,'independent_gold_status':'PENDING','allow_remaining888':False,'formal_new_Event':0,'formal_new_Claim':0})
 print(json.dumps(read(O/'PILOT_RUN_SUMMARY.json'),indent=2))
def main():
 global O,ACTIVE_SAMPLE,TOKEN_BUDGET
 ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['pilot','summarize','full']);a=ap.parse_args()
 if a.mode=='summarize':summarize();return
 if a.mode=='full':
  gate_spec=importlib.util.spec_from_file_location('goldgate',ROOT/'scripts/evaluate_final35_gate.py');gate_module=importlib.util.module_from_spec(gate_spec);gate_spec.loader.exec_module(gate_module)
  gate=gate_module.evaluate()
  if not gate['allow_full888']:raise SystemExit('FULL BLOCKED: independent human gold/quality/cost gate not passed. No API called.')
  sample=list(csv.DictReader((BASE_OUT/'REMAINING888_EXECUTION_QUEUE.tsv').open(),delimiter='\t'))
  excluded={r['document_key'] for r in csv.DictReader((BASE_OUT/'EXCLUDE_TESTED25.tsv').open(),delimiter='\t')}|{r['document_key'] for r in read(BASE_OUT/'FINAL35_SAMPLE_LOCKED.json')}
  if len(sample)!=888 or len({r['document_key'] for r in sample})!=888 or any(r['document_key'] in excluded for r in sample):raise SystemExit('FULL SCOPE/DE-DUP FAILURE. No API called.')
  O=BASE_OUT/'full_execution';O.mkdir(exist_ok=True);eb.OUT=O;TOKEN_BUDGET=888*read(BASE_OUT/'ACCEPTANCE_CRITERIA_LOCKED.json')['mean_new_tokens_per_paper_max']
 else:sample=read(BASE_OUT/'FINAL35_SAMPLE_LOCKED.json')
 ACTIVE_SAMPLE=sample
 api=API()
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
  fs={pool.submit(run_doc,api,c):c for c in sample}
  for f in concurrent.futures.as_completed(fs):
   try:f.result()
   except Exception as e:
    c=fs[f];save(O/'document_failures'/f"{c['slug']}.json",{'document_key':c['document_key'],'error_type':type(e).__name__,'error':str(e)[:150],'formal_admission':'N'});print('DOCUMENT_FAILED',c['document_key'],type(e).__name__,flush=True)
 summarize()
if __name__=='__main__':main()
