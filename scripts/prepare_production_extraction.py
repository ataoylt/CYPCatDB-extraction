"""All-corpus offline preprocessing + one immutable 35-paper final validation sample."""
from pathlib import Path
import re,json,csv,hashlib,collections,importlib.util
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/PCYPCatDB_final_validation35_20261102'
M=ROOT/'outputs/PCYPCatDB_v09_full_primary_extraction_20261101/tables/DOCUMENT_MATERIALS_AND_IDENTITY.tsv'
def sha(x):return hashlib.sha256(x if isinstance(x,bytes) else x.encode()).hexdigest()
def dump(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2))
def write(p,rs,fields=None):
 p.parent.mkdir(parents=True,exist_ok=True)
 fields=fields or list(dict.fromkeys(k for r in rs for k in r))
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader()
  for r in rs:w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict)) else v for k,v in r.items()})
def section(s,current):
 t=s.strip().strip('#').strip();t=re.sub(r'^\d+(?:\.\d+)*[.\s]+','',t).strip()
 if len(t)>95:return current
 if re.fullmatch(r'References|Bibliography|Literature cited',t,re.I):return 'REFERENCES'
 if re.fullmatch(r'Introduction|Background',t,re.I):return 'INTRODUCTION'
 if re.fullmatch(r'Results(?: and [Dd]iscussion)?|Results & [Dd]iscussion',t,re.I):return 'RESULTS'
 if re.fullmatch(r'(?:Materials|Material) and [Mm]ethods|Methods|Experimental (?:Procedures|Section)',t,re.I):return 'METHODS'
 if re.fullmatch(r'Discussion|Conclusions?|Summary',t,re.I):return 'DISCUSSION'
 if re.match(r'(Supplementary|Supporting) (?:Information|Materials?|Results|Methods|Tables?)\b',t,re.I):return 'SUPPLEMENT'
 if re.fullmatch(r'Abstract',t,re.I):return 'ABSTRACT'
 return current
REACTION=re.compile(r'cataly[sz]|hydroxyl|epoxid|demethyl|substrate|converted|conversion|incubat|assay|fed |feeding|negative control|LC.?MS|GC.?MS|NMR|chromatogra|product peak',re.I)
SPECIFIC=re.compile(r'CYP\d|P450|construct|plasmid|mutant|variant|truncat|microsom|purif|substrate|incubat|\d\s*(?:µM|μM|mM|mg/mL|hours?|min\b)|control|NADPH|ferredoxin|transformat|expression host|strain|His.?tag|LC.?MS|GC.?MS|NMR',re.I)
CYP=re.compile(r'CYP\d+[A-Za-z]*\d*|P450|cytochrome P.?450|\bC4H\b|\bF3.H\b',re.I)

def parse(doc):
 path=Path(doc['local_body_path']);raw=path.read_text(errors='replace');h=sha(path.read_bytes());pid=sha(doc['document_key'])[:10]
 # Preserve exact raw offset. Blank-delimited paragraphs are cut at line boundaries only when too long.
 spans=[];pos=0;mode='UNKNOWN'
 for block in re.finditer(r'.+?(?:\n\s*\n|\Z)',raw,re.S):
  a,b=block.span();start=a
  while start<b:
   end=min(start+1800,b)
   if end<b:
    nl=raw.rfind('\n',start+550,end)
    if nl>=0:end=nl+1
   txt=raw[start:end]
   for line in txt.splitlines():mode=section(line,mode)
   tag=mode
   if re.match(r'\s*(?:FIG(?:URE)?\.?|Fig\.?|Table|TABLE|Supplementary (?:Fig|Table))\s*\d',txt):tag='CAPTION_TABLE'
   role='AUDIT_ONLY';reason='UNCLASSIFIED_NO_EXPERIMENTAL_CUE'
   if mode=='REFERENCES':reason='REFERENCE_INDEX_ONLY'
   elif mode=='INTRODUCTION':reason='BACKGROUND_NOT_CURRENT_EXPERIMENT'
   elif tag in ['RESULTS','CAPTION_TABLE','SUPPLEMENT']:
    role='CORE';reason='RESULT_CAPTION_OR_SUPPLEMENT_PRESERVED'
   elif mode=='METHODS':
    if SPECIFIC.search(txt):role='METHOD_CONTEXT';reason='SPECIFIC_CONSTRUCT_ASSAY_OR_IDENTITY'
    else:reason='GENERIC_METHOD_RETAINED_OFFLINE'
   elif mode=='ABSTRACT':role='ENTITY_CONTEXT';reason='ABSTRACT_NOT_INDEPENDENT_EXPERIMENT'
   elif REACTION.search(txt):role='CORE';reason='EXPERIMENTAL_CUE_UNKNOWN_SECTION_KEEP_FOR_RECALL'
   elif CYP.search(txt) or SPECIFIC.search(txt):role='ENTITY_CONTEXT';reason='CYP_IDENTITY_OR_CONSTRUCT_CONTEXT'
   if txt.lstrip().startswith('> PDF') or 'PDF 正文（' in txt:role='AUDIT_ONLY';reason='PDF_METADATA'
   spans.append({'id':f'{pid}P{len(spans)+1:05d}','source_path':str(path),'source_sha256':h,'start':start,'end':end,'line':raw.count('\n',0,start)+1,'text':txt,'section':tag,'role':role,'reason':reason,'material_type':'PRIMARY_BODY'});start=end
 if ''.join(s['text'] for s in spans)!=raw:raise ValueError('EXACT_SOURCE_PARTITION_FAILURE '+doc['document_key'])
 # Keep cross-paragraph antecedents surrounding all core experiments, even inside preceding background.
 core={i for i,s in enumerate(spans) if s['role']=='CORE'}
 for i in sorted(core):
  for j in range(max(0,i-2),min(len(spans),i+3)):
   s=spans[j]
   if s['role']=='AUDIT_ONLY' and s['section']!='REFERENCES':s['role']='ANTECEDENT_CONTEXT';s['reason']='NEIGHBOUR_CONTEXT_FOR_COREFERENCE'
 # Within-document exact repeated generic methods only. Never merge changed numbers, hosts or constructs.
 seen={}
 for s in spans:
  if s['role']=='METHOD_CONTEXT':
   key=re.sub(r'\s+',' ',s['text']).strip()
   if key in seen:s['role']='METHOD_DUPLICATE_POINTER';s['duplicate_of']=seen[key]
   else:seen[key]=s['id']
 return {'document':doc,'source_sha256':h,'paragraphs':spans,'raw_chars':len(raw)}

def main():
 OUT.mkdir(exist_ok=True)
 if (OUT/'PRE_API_BLIND_MANIFEST.json').exists():raise SystemExit('Prepared scope is locked: reuse offline files; do not overwrite human annotations.')
 docs=list(csv.DictReader(M.open(),delimiter='\t'))
 pool=[d for d in docs if d['local_body_path'] and Path(d['local_body_path']).is_file() and d['original_four_reused']!='Y' and 'QUARANTINE' not in d['document_identity_check']]
 tested=[]
 for g in ['original5','stratified20']:tested+=json.loads((ROOT/f'outputs/PCYPCatDB_evidence_bound_regression_20261102/{g}/DOCUMENT_SAMPLE.json').read_text())
 exclusions={d['document_key']:d for d in tested};assert len(pool)==948 and len(exclusions)==25
 pointer=ROOT/'outputs/PCYPCatDB_v09_local_primary_extraction_20261101/tables/LOCAL_SI_RESOURCE_POINTERS.tsv'
 sis=collections.defaultdict(list)
 for row in csv.DictReader(pointer.open(),delimiter='\t'):
  if row.get('exists')=='Y' and Path(row['path']).is_file():sis[row['paper_key']].append(row)
 inventory=[];candidates=[];counts=collections.Counter();allchar=keptchar=0
 for d in pool:
  key=d['document_key'];slug=sha(key)[:20]
  if key in exclusions:
   inventory.append({'document_key':key,'status':'REUSE_TESTED25_NO_NEW_API','offline_cache':'outputs/PCYPCatDB_evidence_bound_regression_20261102','source_sha256':d['local_body_sha256'],'raw_chars':'','selected_chars':'','core_paragraphs':'','SI_texts':len(sis[key])});continue
  x=parse(d)
  for k,row in enumerate(sis[key]):
   sp=Path(row['path']);txt=sp.read_text(errors='replace')
   # SI is a distinct material with parent identity explicitly still provisional.
   for a in range(0,len(txt),1700):
    b=min(a+1700,len(txt));x['paragraphs'].append({'id':f'{slug[:10]}S{k:02d}P{a//1700+1:05d}','source_path':str(sp),'source_sha256':sha(sp.read_bytes()),'start':a,'end':b,'line':txt.count('\n',0,a)+1,'text':txt[a:b],'section':'SI_UNVALIDATED_PARENT','role':'SI_CORE','reason':'LOCAL_SI_PROVISIONAL_PARENT_ASSOCIATION','material_type':'SI_TEXT','parent_identity_verified':'N'})
  core=[s for s in x['paragraphs'] if s['role'] in ['CORE','SI_CORE']]
  selected=[s for s in x['paragraphs'] if s['role'] not in ['AUDIT_ONLY','METHOD_DUPLICATE_POINTER']]
  x['core_ids']=[s['id'] for s in core];x['selected_ids']=[s['id'] for s in selected];x['si_text_count']=len(sis[key]);x['selected_chars']=sum(len(s['text']) for s in selected)
  text='\n'.join(s['text'] for s in x['paragraphs'] if s['role']!='AUDIT_ONLY');title=d['title'];search=title+'\n'+text
  members=set(m.upper() for m in re.findall(r'CYP\d+[A-Za-z]*\d*',search,re.I))
  tags=[]
  if re.search(r'purified|microsom|reconstitut',search,re.I) and len(members)<=3:tags.append('DIRECT_CYP')
  if len(members)>=3 or re.search(r'substrate (?:scope|specificit)|substrate spectrum',search,re.I):tags.append('MULTI_CYP_SCOPE')
  if re.search(r'fung|bacter|yeast|Streptomyces|Aspergillus',search,re.I) and re.search(r'heterolog|reconstruct|co.?express',search,re.I):tags.append('MICROBIAL_RECONSTRUCTION')
  if re.search(r'mutant|truncat|chimer|fusion|strain',search,re.I):tags.append('MULTI_STRAIN_CONSTRUCT')
  if re.search(r'not detect|no (?:activity|conversion)|inactive|negative control',search,re.I):tags.append('POS_NEG')
  if sis[key]:tags.append('SI_LINKED_COMPLEX')
  if re.search(r'expression|transcriptom|interaction|proteomic|acyltransferase|laccase',title,re.I):tags.append('CONTEXT_NONCYP_CONTROL')
  x['provisional_strata']=tags;x['all_claims_not_admitted']=True
  dump(OUT/'offline'/f'{slug}.json',x)
  inventory.append({'document_key':key,'status':'OFFLINE_PREPROCESSED_NO_NEW_API','offline_cache':str(OUT/'offline'/f'{slug}.json'),'source_sha256':x['source_sha256'],'raw_chars':x['raw_chars'],'selected_chars':x['selected_chars'],'core_paragraphs':len(core),'SI_texts':len(sis[key])})
  candidates.append({'document_key':key,'slug':slug,'title':title,'strata':tags,'raw_chars':x['raw_chars'],'selected_chars':x['selected_chars'],'core_paragraphs':len(core),'SI_texts':len(sis[key])})
  allchar+=x['raw_chars'];keptchar+=x['selected_chars'];counts.update(s['role'] for s in x['paragraphs'])
 write(OUT/'ALL948_DOCUMENT_INVENTORY.tsv',inventory);write(OUT/'EXCLUDE_TESTED25.tsv',[{'document_key':k,'source_sha256':d['local_body_sha256'],'action':'REUSE_EXISTING_CACHE_NO_REPEAT_API'} for k,d in exclusions.items()])
 sample=[];taken=set();targets=['SI_LINKED_COMPLEX','CONTEXT_NONCYP_CONTROL','DIRECT_CYP','MULTI_CYP_SCOPE','MICROBIAL_RECONSTRUCTION','MULTI_STRAIN_CONSTRUCT','POS_NEG']
 for tag in targets:
  options=[c for c in candidates if tag in c['strata'] and c['document_key'] not in taken and c['core_paragraphs']>0]
  # Deterministic stratified choice, not just easiest/shortest papers.
  options.sort(key=lambda c:sha('final35-v1:'+tag+':'+c['document_key']))
  chosen=options[:5]
  if len(chosen)<5:raise ValueError('INSUFFICIENT_STRATUM '+tag+' '+str(len(chosen)))
  for c in chosen:sample.append(dict(c,assigned_stratum=tag));taken.add(c['document_key'])
 assert len(sample)==35
 dump(OUT/'FINAL35_SAMPLE_LOCKED.json',sample);write(OUT/'FINAL35_SAMPLE.tsv',sample)
 remainder=[c for c in candidates if c['document_key'] not in taken];assert len(remainder)==888
 write(OUT/'REMAINING888_EXECUTION_QUEUE.tsv',remainder)
 # Blind gold packet is produced BEFORE any new model extraction; no predictions or AI labels.
 blind=OUT/'HUMAN_GOLD_BLIND';blind.mkdir(exist_ok=True);evidence=[];templates=[];completion=[];neutral=[]
 for c in sample:
  x=json.loads((OUT/'offline'/f"{c['slug']}.json").read_text());d=x['document']
  neutral.append({'document_key':c['document_key'],'title':d['title'],'doi':d['doi'],'source_path':d['local_body_path'],'source_sha256':x['source_sha256']})
  for s in x['paragraphs']:evidence.append({'document_key':c['document_key'],'evidence_id':s['id'],'material_type':s['material_type'],'source_path':s['source_path'],'source_sha256':s['source_sha256'],'start':s['start'],'end':s['end'],'line':s['line'],'text':s['text']})
  templates.append({'document_key':c['document_key'],'gold_fact_id':'','enzyme':'','source_taxon':'','expression_host':'','strain':'','construct':'','substrate':'','product':'','conditions':'','result':'','polarity':'','evidence_type':'','field_evidence_ids':'','reviewer':'','review_date':'','annotation_status':'PENDING'})
  completion.append({'document_key':c['document_key'],'source_sha256':x['source_sha256'],'whole_document_annotation_complete':'N','excluded_passages_also_checked':'N','SI_materials_checked':'N','no_experimental_facts_found':'','reviewer':'','review_date':''})
 write(blind/'SOURCE_DOCUMENTS.tsv',neutral);write(blind/'ALL_ORIGINAL_EVIDENCE.tsv',evidence);write(blind/'HUMAN_GOLD_FACTS.tsv',templates);write(blind/'HUMAN_DOCUMENT_COMPLETENESS.tsv',completion)
 write(OUT/'ADJUDICATED_FACT_MATCHES_PENDING.tsv',[],['document_key','gold_fact_id','predicted_fact_id','decision','critical_error_type','reviewer','review_date','reason'])
 criteria={'version':'final35-v1-frozen-before-API','human_gold_required':True,'human_precision_min':0.95,'human_recall_min':0.90,'critical_enzyme_strain_construct_direction_or_polarity_errors_max':0,'evidence_replay_rate_required':1.0,'non_CYP_core_events_max':0,'duplicate_automatic_event_creation_max':0,'unresolved_SI_structure_and_identity_must_HOLD':True,'mean_new_tokens_per_paper_max':50000,'pilot_returned_token_budget_max':2000000,'human_review_seconds_per_fact':'MEASURE_NOT_INVENT','gold_or_formal_admission_automatic':False,'full_corpus_conditions':'All35 independently annotated; metrics adjudicated and human signed; quality/cost gates PASS. Until then remaining888 blocked.'}
 dump(OUT/'ACCEPTANCE_CRITERIA_LOCKED.json',criteria)
 summary={'available_pool_before_tests':948,'tested25_in_pool':25,'duplicate_DOI_count':len([k for k,v in collections.Counter(d['doi'].lower().strip() for d in pool if d['doi']).items() if v>1]),'pool_raw_body_hash_duplicates':len(pool)-len({d['local_body_sha256'] for d in pool}),'remaining_offline_preprocessed':len(candidates),'last_validation_sample':35,'remaining_after_validation':888,'offline_primary_raw_chars':allchar,'offline_selected_chars_including_SI':keptchar,'paragraph_roles':dict(counts),'sample_strata':dict(collections.Counter(c['assigned_stratum'] for c in sample)),'existing25_api_reuse':True,'human_gold_exists':False,'API_calls_during_prepare':0,'formal_writes':False}
 dump(OUT/'OFFLINE_SUMMARY.json',summary)
 # Immutable selection and blank annotation snapshot for detecting model contamination later.
 dump(OUT/'PRE_API_BLIND_MANIFEST.json',{str(p.relative_to(OUT)):sha(p.read_bytes()) for p in sorted(blind.glob('*')) if p.is_file()})
 print(json.dumps(summary,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
