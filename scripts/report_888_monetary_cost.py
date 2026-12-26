"""Price actual returned usage; interval because historical requests lack billing time."""
import json
from pathlib import Path
R=Path(__file__).resolve().parents[1]
O=R/'outputs/PCYPCatDB_full888_execution_20261102/runtime/full_draft_execution'
rows=[json.loads(s) for s in (O/'API_USAGE.jsonl').read_text().splitlines() if s.strip()]
hit=miss=out=0
for r in rows:
 u=r['usage'];h=u.get('prompt_cache_hit_tokens',u.get('prompt_tokens_details',{}).get('cached_tokens',0));hit+=h;miss+=u.get('prompt_cache_miss_tokens',u.get('prompt_tokens',0)-h);out+=u.get('completion_tokens',0)
x={'currency':'CNY','price_source':'https://api-docs.deepseek.com/zh-cn/quick_start/pricing/','price_checked_date':'2026-11-02','actual_response_model':'deepseek-flash','returned_responses':len(rows),'tokens':{'cache_hit_input':hit,'cache_miss_input':miss,'output':out},'CNY_per_million_tokens':{'off_peak':{'cache_hit_input':.02,'cache_miss_input':1,'output':4},'peak':{'cache_hit_input':.04,'cache_miss_input':2,'output':8}},'estimated_returned_usage_cost_CNY_interval':[(hit*.02+miss+out*4)/1e6,(hit*.04+miss*2+out*8)/1e6],'billing_note':'Interval, not invoice. Per-request billing timestamps and holiday calendar not logged; final provider bill authoritative. Failed requests without returned usage not measurable here.','token_cap':None,'token_authorization':'User removed token cap on 2026-11-03','cap_all_output_extreme_CNY_interval':[177.6,355.2],'cap_extreme_note':'Conservative mathematical envelope at current rates, not expected bill. Historical cap removed by explicit user authorization on 2026-11-03; envelope retained only as historical comparison.'}
(O/'MONETARY_COST_ESTIMATE.json').write_text(json.dumps(x,ensure_ascii=False,indent=2))
print(json.dumps(x,ensure_ascii=False,indent=2))
