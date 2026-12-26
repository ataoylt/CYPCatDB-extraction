"""Official offline tokenizer counts + empirical output scenarios. Never paid API usage."""
from pathlib import Path
import json,hashlib,statistics,collections,importlib.util
from tokenizers import Tokenizer
from jinja2 import Environment,StrictUndefined
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_acceptance_recalculation_20261102';B=R/'outputs/PCYPCatDB_final_validation35_20261102';T=R/'tools/deepseek_tokenizer/deepseek_v4_tokenizer'
cfg=json.loads((T/'tokenizer_config.json').read_text());tokenizer=Tokenizer.from_file(str(T/'tokenizer.json'));template=Environment(undefined=StrictUndefined).from_string(cfg['chat_template'])
sp=importlib.util.spec_from_file_location('f35',R/'scripts/run_final35_extraction.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
original=json.loads((O/'RECONSTRUCTED_REQUESTS.json').read_text());new=json.loads((O/'REORG_VERIFY_REQUESTS_NOT_SENT.json').read_text());usage=[json.loads(l) for l in (B/'API_USAGE.jsonl').read_text().splitlines()]
def count(payload):
 messages=[{'role':'system','content':m.VERIFY},{'role':'user','content':json.dumps(payload,ensure_ascii=False)}]
 rendered=template.render(messages=messages,add_generation_prompt=True,bos_token=cfg['bos_token'],eos_token=cfg['eos_token'],tools=None)
 request={'model':'deepseek-chat','messages':messages,'temperature':0,'max_tokens':7000,'response_format':{'type':'json_object'}}
 return len(tokenizer.encode(rendered,add_special_tokens=False).ids),len(tokenizer.encode(json.dumps(request,ensure_ascii=False),add_special_tokens=False).ids)
calibration=[];perfact=[]
for u in usage:
 if u['stage']!='verify' or u['request_hash'] not in original:continue
 payload=original[u['request_hash']]['payload'];n,transport=count(payload);reported=u['usage']['prompt_tokens'];output=u['usage'].get('completion_tokens',0)
 calibration.append({'hash':u['request_hash'],'template_input_count':n,'reported_prompt_tokens':reported,'relative_difference':(n-reported)/max(1,reported)})
 if payload.get('facts'):perfact.append(output/len(payload['facts']))
p50=statistics.median(perfact);p95=sorted(perfact)[int(.95*(len(perfact)-1))]
rows=[];bydoc=collections.defaultdict(lambda:collections.Counter())
for req in new:
 n,transport=count(req['payload']);nf=len(req['payload'].get('facts',[]));row={'document_key':req['document_key'],'original_request_hash':req['original_request_hash'],'official_template_input_tokens':n,'serialized_transport_tokens_not_billed_prompt':transport,'output_tokens_estimate_p50':round(p50*nf),'output_tokens_estimate_p95':round(p95*nf),'new_API_usage':None}
 rows.append(row);bydoc[row['document_key']]['verify_input']+=n;bydoc[row['document_key']]['output_estimate_p50']+=row['output_tokens_estimate_p50'];bydoc[row['document_key']]['output_estimate_p95']+=row['output_tokens_estimate_p95']
mapdoc={}
for l in (B/'REQUEST_DOCUMENT_MAP.jsonl').read_text().splitlines():
 x=json.loads(l);mapdoc[x['request_hash']]=x['document_key']
base=0;retries=0;seen=set()
for u in usage:
 if u['request_hash'] in seen:retries+=u['usage'].get('total_tokens',0)
 seen.add(u['request_hash'])
 if u['stage']!='verify':
  v=u['usage'].get('total_tokens',0);base+=v;bydoc[mapdoc[u['request_hash']]]['observed_scope_extract']+=v
for key,v in bydoc.items():
 v['forecast_total_p50']=v['observed_scope_extract']+v['verify_input']+v['output_estimate_p50'];v['forecast_total_p95']=v['observed_scope_extract']+v['verify_input']+v['output_estimate_p95']
summary={'official_tokenizer_source':'https://api-docs.deepseek.com/quick_start/token_usage/','download':'https://cdn.deepseek.com/api-docs/deepseek_v4_tokenizer.zip','tokenizer_sha256':hashlib.sha256((T/'tokenizer.json').read_bytes()).hexdigest(),'configured_model':'deepseek-chat','observed_provider_model':'deepseek-flash','provider_model_tokenizer_version_exactly_attested':False,'calibration_requests':len(calibration),'median_absolute_relative_prompt_error':statistics.median(abs(r['relative_difference']) for r in calibration),'reorganized_requests':len(rows),'new_template_input_tokens':sum(r['official_template_input_tokens'] for r in rows),'output_estimate_p50':sum(r['output_tokens_estimate_p50'] for r in rows),'output_estimate_p95':sum(r['output_tokens_estimate_p95'] for r in rows),'observed_scope_extract_tokens':base,'historical_duplicate_hash_retry_tokens_separate_not_added_twice':retries,'predicted_total_p50':sum(v['forecast_total_p50'] for v in bydoc.values()),'predicted_total_p95':sum(v['forecast_total_p95'] for v in bydoc.values()),'forecast_mean_p50':sum(v['forecast_total_p50'] for v in bydoc.values())/35,'measured_new_usage':None,'actual_cost_gate_pass':False,'API_calls':0,'888_forecast_not_replaced_by_mean_times888':'Requires same request planning/tokenization over888, not extrapolated here.'}
(O/'REQUEST132_TOKENIZER_COUNTS_AND_SCENARIOS.json').write_text(json.dumps({'summary':summary,'requests':rows,'calibration':calibration,'per_document':dict(bydoc)},indent=2));print(json.dumps(summary,indent=2))
