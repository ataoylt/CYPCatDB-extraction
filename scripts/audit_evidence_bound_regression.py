"""Local structural/numeric guards and honest regression gates; never formal admission."""
from pathlib import Path
import json,csv,collections,hashlib,re
ROOT=Path(__file__).resolve().parents[1];OUT=ROOT/'outputs/PCYPCatDB_evidence_bound_regression_20261102'
def read(p):return json.loads(p.read_text())
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2))
def table(p,rs):
 if not rs:return
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rs[0]),delimiter='\t');w.writeheader();w.writerows(rs)
def audit(group):
 p=OUT/group;records=[read(x) for x in (p/'documents').glob('*.json')];rows=[];checks=[];replayed=0;invalid=0;duplicate_groups=collections.defaultdict(list)
 for d in records:
  raw=Path(d['path']).read_text(errors='replace')
  for fact in d['facts']:
   fields=fact.get('fields',{});fid=hashlib.sha256((d['document_key']+fact['signature']).encode()).hexdigest()[:24]
   flags=[];numeric=[]
   for name,v in fields.items():
    if not isinstance(v,dict) or not v.get('v'):continue
    evs=fact.get('field_evidence',{}).get(name,[])
    if not evs:flags.append('FIELD_EVIDENCE_MISSING:'+name)
    for e in evs:
     replayed+=1
     if raw[e['start']:e['end']]!=e['text']:invalid+=1;flags.append('SOURCE_REPLAY_FAILURE')
    if name in ['result','conversion_rate','conditions']:
     nums=re.findall(r'(?<![A-Za-z])\d+(?:\.\d+)?',v['v']);joined=' '.join(e['text'] for e in evs)
     for n in nums:
      if n not in joined:numeric.append(name+':'+n)
     if nums and any('\x02' in e['text'] for e in evs):flags.append('DAMAGED_NUMERIC_GLYPH_OR_TABLE_REQUIRES_PDF')
   if numeric:flags.append('NUMERIC_SUPPORT_RECHECK:'+','.join(numeric))
   # Corrected verifier must address its single input as index zero. Do not accept a stray prior index.
   if fact.get('correction_recheck') and (len(fact['correction_recheck'])!=1 or fact['correction_recheck'][0].get('i')!=0):flags.append('CORRECTION_VERIFIER_INDEX_INVALID')
   result=fields.get('result',{}).get('v','');conditions=fields.get('conditions',{}).get('v','');strain=fields.get('strain',{}).get('v','');enzyme=fields.get('enzyme',{}).get('v','');construct=fields.get('construct',{}).get('v','')
   paper_class=d['scope'].get('paper_class','');route=fact['route']
   boundary=re.search(r'(?im)^(?:#{1,6}\s*)?(?:Materials and Methods|Experimental Procedures|Results|Results and Discussion)\s*$',raw)
   result_evidence=fact.get('field_evidence',{}).get('result',[])
   if route=='CYP_EVENT_OR_EXISTING_CLAIM_DEDUP_REQUIRED' and boundary and result_evidence and all(e['start']<boundary.start() for e in result_evidence):
    flags.append('PRE_RESULTS_ACTIVITY_REQUIRES_CURRENT_VS_CITED_RESOLUTION');route='PRIOR_CURRENT_ATTRIBUTION_HOLD'

   if route=='CYP_EVENT_OR_EXISTING_CLAIM_DEDUP_REQUIRED' and paper_class=='PATHWAY_ENGINEERING':
    if re.search(r'produced|production|mg/L|g/L|titer|titre',result,re.I) and not re.search(r'feed|microsom|purified|isolated|in vitro',conditions,re.I):
     flags.append('ENGINEERED_STRAIN_TITER_NOT_ISOLATED_CYP_STEP');route='PATHWAY_CONTEXT_REQUIRES_ATTRIBUTION'
   if fact.get('enzyme_type')=='UNKNOWN' and fact.get('kind','').startswith('CATALYTIC'):flags.append('UNKNOWN_ENZYME_TYPE')
   status='HOLD' if flags or fact['status']=='HOLD' else 'TEXT_BOUND_AI_REVIEW_ONLY'
   key=json.dumps([d['document_key'],enzyme.casefold(),strain.casefold(),construct.casefold(),fields.get('substrate',{}).get('v','').casefold(),fields.get('product',{}).get('v','').casefold(),conditions.casefold()],ensure_ascii=False)
   duplicate_groups[key].append(fid)
   rows.append({'fact_id':fid,'document_key':d['document_key'],'enzyme':enzyme,'strain':strain,'construct':construct,'result':result,'conversion_rate':fields.get('conversion_rate',{}).get('v',''),'model_status':fact['status'],'guarded_status':status,'guarded_route':route,'guard_flags':';'.join(flags),'chemical_graph_check':'NOT_DONE_FROM_PRIMARY_STRUCTURES','SI_spectra_review':'NOT_DONE','formal_admission':'N'})
 table(p/'GUARDED_FACT_REVIEW.tsv',rows)
 dup=[{'group_id':hashlib.sha256(k.encode()).hexdigest()[:20],'candidate_fact_ids':';'.join(ids),'count':len(ids),'decision':'EXPERIMENT_CONDITIONS_AND_RESULTS_DEDUP_REVIEW_NOT_AUTOMATIC_MERGE'} for k,ids in duplicate_groups.items() if len(ids)>1];table(p/'POSSIBLE_DUPLICATE_EXPERIMENTS.tsv',dup)
 if group=='original5':
  target=[r for r in rows if r['document_key']=='PMID:34153454' and '27.2' in (r['result']+r['conversion_rate'])]
  checks.append({'case':'AP_PTA','observations':len(target),'passed':bool(target) and all(r['strain']=='PTA' or (not r['strain'] and r['guarded_status']=='HOLD') for r in target),'meaning':'PTA supported or ambiguous held; no wrong AP binding'})
  for pm in ['18419782','39363925','39506999','38545393']:
   fs=[r for r in rows if r['document_key']=='PMID:'+pm]
   checks.append({'case':'NONCATALYTIC_OR_NONCYP_'+pm,'observations':len(fs),'passed':bool(fs) and not any(r['guarded_status']!='HOLD' and r['guarded_route']=='CYP_EVENT_OR_EXISTING_CLAIM_DEDUP_REQUIRED' for r in fs)})
 else:
  for pm,reason in [('38816492','Wolfiporia expression is contextual'),('22952225','MycG binding/previous assays not new activity')]:
   fs=[r for r in rows if r['document_key']=='PMID:'+pm]
   checks.append({'case':reason,'observations':len(fs),'passed':bool(fs) and not any(r['guarded_status']!='HOLD' and r['guarded_route']=='CYP_EVENT_OR_EXISTING_CLAIM_DEDUP_REQUIRED' for r in fs)})
  fs=[r for r in rows if r['document_key']=='PMID:40029258' and re.search(r'Rus[EG]',r['enzyme'])]
  checks.append({'case':'RusE_RusG_nonCYP','observations':len(fs),'passed':bool(fs) and not any(r['guarded_route']=='CYP_EVENT_OR_EXISTING_CLAIM_DEDUP_REQUIRED' for r in fs)})
 result={'group':group,'document_results':len(records),'all_fulltext_chunks_processed':len(records)==len(read(p/'DOCUMENT_SAMPLE.json')) and all(r['complete'] for r in records),'facts':len(rows),'guards_HOLD':sum(r['guarded_status']=='HOLD' for r in rows),'field_evidence_segments_replayed':replayed,'replay_errors':invalid,'cases':checks,'possible_duplicate_groups':len(dup),'production_allowed':False,'reason':'Only local text extraction and regression checks. No independently labeled exhaustive recall set, complete SI-image or primary-chemical audit; not all HOLD resolved. Never promote AI verdicts to formal data.'};save(p/'INDEPENDENT_LOCAL_GUARDS.json',result);return result
if __name__=='__main__':
 import sys;print(json.dumps(audit(sys.argv[1] if len(sys.argv)>1 else 'original5'),ensure_ascii=False,indent=2))
