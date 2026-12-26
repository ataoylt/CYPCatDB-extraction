from pathlib import Path
import json,csv,collections,statistics,importlib.util
from tokenizers import Tokenizer
from jinja2 import Environment,StrictUndefined
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_acceptance_recalculation_20261102';B=R/'outputs/PCYPCatDB_final_validation35_20261102';S=R/'outputs/PCYPCatDB_full888_execution_20261102';T=R/'tools/deepseek_tokenizer/deepseek_v4_tokenizer'
sp=importlib.util.spec_from_file_location('run35',R/'scripts/run_final35_extraction.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
cfg=json.loads((T/'tokenizer_config.json').read_text());tok=Tokenizer.from_file(str(T/'tokenizer.json'));template=Environment(undefined=StrictUndefined).from_string(cfg['chat_template'])
def count(prompt,payload):
 messages=[{'role':'system','content':prompt},{'role':'user','content':json.dumps(payload,ensure_ascii=False)}]
 text=template.render(messages=messages,add_generation_prompt=True,bos_token=cfg['bos_token'],eos_token=cfg['eos_token'],tools=None)
 return len(tok.encode(text,add_special_tokens=False).ids)
usage=[json.loads(l) for l in (B/'API_USAGE.jsonl').read_text().splitlines()];distributions=collections.defaultdict(list)
for x in usage:distributions[x['stage']].append(x['usage'].get('completion_tokens',0))
def p95(x):return sorted(x)[int(.95*(len(x)-1))]
requests=list(csv.DictReader((S/'EXPERIMENT_PACK_TASKS_ALL888.tsv').open(),delimiter='\t'));bydoc=collections.defaultdict(list)
for r in requests:bydoc[r['document_key']].append(r)
queue=list(csv.DictReader((B/'REMAINING888_EXECUTION_QUEUE.tsv').open(),delimiter='\t'));rows=[]
for c in queue:
 x=json.loads((B/'offline'/f"{c['slug']}.json").read_text());ps={p['id']:p for p in x['paragraphs']};reg=[];n=0
 for p in x['paragraphs']:
  if p['role'] in ['ENTITY_CONTEXT','METHOD_CONTEXT','SI_IDENTITY_CONTEXT','SI_CATALOG_CONTEXT'] and n+len(p['text'])<=4500:reg.append(p);n+=len(p['text'])
 core=[ps[e] for e in x['core_ids']];scope={'title':x['document']['title'],'evidence':[{'id':p['id'],'text':p['text']} for p in reg[:4]+core[:2]]};sn=count(m.CLASS,scope);en=0
 for r in bydoc[c['document_key']]:
  ids=json.loads(r['core_evidence_ids']);ctx=set(json.loads(r['antecedent_context_ids']))|{p['id'] for p in reg};ctx-=set(ids)
  payload={'paper_scope_provisional':'UNKNOWN_UNTIL_SCOPE_RESULT','CORE':[{'id':i,'text':ps[i]['text'],'material':ps[i]['material_type']} for i in ids],'CONTEXT':[{'id':i,'text':ps[i]['text']} for i in sorted(ctx)]}
  en+=count(m.EXTRACT,payload)
 rows.append({'document_key':c['document_key'],'scope_requests':1,'planned_extract_requests':len(bydoc[c['document_key']]),'scope_template_tokens':sn,'extract_template_tokens':en,'scope_extract_output_estimate_p50':statistics.median(distributions['scope'])+len(bydoc[c['document_key']])*statistics.median(distributions['extract']),'scope_extract_output_estimate_p95':p95(distributions['scope'])+len(bydoc[c['document_key']])*p95(distributions['extract'])})
sim=json.loads((O/'REQUEST132_TOKENIZER_COUNTS_AND_SCENARIOS.json').read_text())['summary']
base_input=sum(r['scope_template_tokens']+r['extract_template_tokens'] for r in rows);npacks=len(requests)
# No fake exact Verify count: these are explicit observed-request-rate scenarios.
extract_calls=sum(x['stage']=='extract' for x in usage);verify_calls=sum(x['stage']=='verify' for x in usage)
ratio_original=verify_calls/extract_calls;ratio_reorg=132/extract_calls
perverify_input=sim['new_template_input_tokens']/132;perverify_output=sim['output_estimate_p50']/132
scenario=base_input+sum(r['scope_extract_output_estimate_p50'] for r in rows)+npacks*ratio_reorg*(perverify_input+perverify_output)
result={'papers':888,'actual_planned_scope_requests':888,'actual_planned_extract_requests':npacks,'official_tokenizer_scope_extract_template_input':base_input,'scope_result_content_unknown_placeholder_used':True,'new_prompt_version_changes_are_not_cached_hits':True,'successful_exact_request_cache_hits_confirmed':0,'verify_request_count_unknown_until_new_facts_exist':True,'historical_verify_per_extract_request':ratio_original,'reorganized35_verify_per_extract_proxy':ratio_reorg,'illustrative_total_tokens_under_reorganized35_request_rate':scenario,'full888_budget':44400000,'actual_full888_API_usage':None,'full_cost_gate_pass':False,'reason':'Verify risk/number of facts, scope response, retries and cache hits depend on actual results. Request-token plan improves on character extrapolation but cannot certify upper bound or new usage.','API_calls':0}
with (O/'ALL888_REQUEST_TOKEN_PLAN.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
(O/'ALL888_REQUEST_COST_SCENARIOS.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
