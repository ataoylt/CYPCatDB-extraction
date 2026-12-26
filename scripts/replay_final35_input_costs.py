"""Reconstruct successful request source roles from caches, NEVER network or paid re-extraction."""
from pathlib import Path
import importlib.util,json,hashlib,collections,tempfile,contextlib,io
ROOT=Path(__file__).resolve().parents[1];O=ROOT/'outputs/PCYPCatDB_final_validation35_20261102'
sp=importlib.util.spec_from_file_location('final35',ROOT/'scripts/run_final35_extraction.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m)
model=next((json.loads(p.read_text())['model'] for p in (O/'api_cache').glob('*.json')),'deepseek-chat')
captured={};roles={}
for c in m.read(O/'FINAL35_SAMPLE_LOCKED.json'):
 x=m.read(O/'offline'/f"{c['slug']}.json")
 roles[c['document_key']]={p['id']:p['role'] for p in x['paragraphs']}
class CacheOnly:
 def call(self,key,stage,prompt,payload):
  sig=m.eb.digest(json.dumps([model,stage,prompt,payload],ensure_ascii=False,sort_keys=True));path=O/'api_cache'/f'{stage}_{sig}.json'
  counts=collections.Counter()
  for bucket in ['CORE','CONTEXT','evidence']:
   for p in payload.get(bucket,[]):
    if isinstance(p,dict) and p.get('id'):counts[roles[key].get(p['id'],'UNKNOWN')]+=len(p.get('text',''))
  if path.exists():
   captured[sig]={'document_key':key,'stage':stage,'source_chars_by_role':dict(counts)}
   return m.read(path)['parsed']
  raise RuntimeError('CACHE_MISS_NO_NETWORK_ALLOWED')
with tempfile.TemporaryDirectory(prefix='pcyp_cache_role_replay_') as tmp:
 m.O=Path(tmp)
 with contextlib.redirect_stdout(io.StringIO()):
  for c in m.read(O/'FINAL35_SAMPLE_LOCKED.json'):
   try:m.run_doc(CacheOnly(),c)
   except Exception:pass
usage=[json.loads(l) for l in (O/'API_USAGE.jsonl').read_text().splitlines()];bydoc=collections.defaultdict(collections.Counter);allroles=collections.Counter();covered=0
for u in usage:
 p=captured.get(u['request_hash'])
 if p:
  covered+=1
  for k,v in p['source_chars_by_role'].items():allroles[k]+=v;bydoc[p['document_key']][k]+=v
total=sum(allroles.values());background=sum(v for k,v in allroles.items() if k in ['AUDIT_ONLY','ENTITY_CONTEXT','ANTECEDENT_CONTEXT']);methods=sum(v for k,v in allroles.items() if k.startswith('METHOD'))
result={'method':'deterministic cache-only payload reconstruction; no model API calls','returned_responses':len(usage),'responses_with_reconstructed_source_roles':covered,'source_chars_by_role_repeated_per_actual_request':dict(allroles),'background_and_entity_context_char_fraction':background/total if total else None,'method_context_char_fraction':methods/total if total else None,'not_a_token_level_role_allocation':True,'source_role_mapping_is_heuristic':True,'per_document_roles':dict(bydoc),'API_calls_during_replay':0}
(O/'ACTUAL_INPUT_ROLE_METRICS.json').write_text(json.dumps(result,ensure_ascii=False,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='per_document_roles'},indent=2))
