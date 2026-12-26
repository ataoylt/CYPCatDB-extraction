"""Validate source replay and deliver accessible microbial draft extraction + missing DOI list."""
from pathlib import Path
import json,csv,hashlib,collections,time,zipfile
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_microbe_completion_20261103';E=O/'extraction'
def read(p):return json.loads(p.read_text())
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
q=read(O/'EXTRACTION_QUEUE.json');docs={x['document_key']:x for x in (read(p) for p in (E/'documents').glob('*.json'))};incomplete=[c['document_key'] for c in q if c['document_key'] not in docs or not docs[c['document_key']].get('extraction_complete')]
if incomplete:raise SystemExit('INCOMPLETE_NO_FINAL_PACKAGE:'+str(incomplete))
source={};errors=[];quotes=0;facts=0;ids=set();kinds=collections.Counter();machine=collections.Counter()
for key,d in docs.items():
 if set(d['covered_ids'])!=set(d['core_ids']):errors.append([key,'CORE_COVERAGE_MISMATCH'])
 for f in d['facts']:
  facts+=1;kinds[f['kind']]+=1;machine[f['machine_status']]+=1
  fid=hashlib.sha256((key+f['signature']).encode()).hexdigest()[:24]
  if fid in ids:errors.append([key,'DUPLICATE_FACT_ID'])
  ids.add(fid)
  if f.get('formal_admission')!='N':errors.append([key,'UNAUTHORIZED_FORMAL_FLAG'])
  for evs in f.get('field_evidence',{}).values():
   for e in evs:
    quotes+=1;p=Path(e['source_path'])
    if str(p) not in source:source[str(p)]=(p.read_text(errors='replace'),sha(p))
    text,h=source[str(p)]
    if text[e['start']:e['end']]!=e['original_quote'] or h!=e['source_file_sha256']:errors.append([key,'QUOTE_REPLAY_OR_HASH_FAILURE',str(p),e['paragraph_id']])
rs=list(csv.DictReader((O/'MICROBIAL_PAPER_RECONCILIATION.tsv').open(),delimiter='\t'));counts=collections.Counter(x['status'] for x in rs)
reused=0
for x in rs:
 if x['status'] not in ['REUSE_FULL888','REUSE_FINAL35']:continue
 key=x['document_key'];slug=hashlib.sha256(key.encode()).hexdigest()[:20];b=R/'outputs/PCYPCatDB_full888_execution_20261102/runtime/full_draft_execution/documents' if x['status']=='REUSE_FULL888' else R/'outputs/PCYPCatDB_final_validation35_20261102/documents';f=b/(slug+'.json')
 if not f.exists() or not read(f).get('extraction_complete'):errors.append([key,'REUSE_COVERAGE_INVALID'])
 else:reused+=1
usage=[json.loads(l)['usage'] for l in (E/'API_USAGE.jsonl').read_text().splitlines() if l.strip()];hit=sum(u.get('prompt_cache_hit_tokens',0) for u in usage);miss=sum(u.get('prompt_cache_miss_tokens',u.get('prompt_tokens',0)-u.get('prompt_cache_hit_tokens',0)) for u in usage);out=sum(u.get('completion_tokens',0) for u in usage)
cost={'model':'deepseek-flash','price_source':'https://api-docs.deepseek.com/zh-cn/quick_start/pricing/','price_checked_date':'2026-11-02','returned_tokens':sum(u.get('total_tokens',0) for u in usage),'cache_hit_input':hit,'cache_miss_input':miss,'output_tokens':out,'CNY_estimate_interval':[(.02*hit+miss+4*out)/1e6,(.04*hit+2*miss+8*out)/1e6],'not_actual_invoice':True,'note':'Interval reflects peak/off-peak pricing; request billing timestamps unavailable. API bill authoritative; unchanged price must be checked if reused later.','token_cap':None}
put(O/'COST_ESTIMATE.json',cost)
val={'unique_source_rows':read(O/'SCOPE.json')['source_rows'],'unique_paper_groups':len(rs),'status_counts':dict(counts),'accessible_new_fulltexts':len(q),'extraction_complete':len(q)-len(incomplete),'reused_papers_checked':reused,'AI_observations_not_Event_count':facts,'original_field_quote_records':quotes,'quote_replay_failures':len(errors),'source_files_replayed':len(source),'fact_kind_counts':dict(kinds),'machine_status_counts':dict(machine),'formal_new_Event':0,'formal_new_Claim':0,'PDF_visual_spectra_and_SI_complete':False,'scientific_acceptance_passed':False,'new_fact_human_signoff_inherited':False,'errors':errors}
put(O/'DELIVERY_VALIDATION.json',val)
if errors:raise SystemExit('VALIDATION_FAILED_NO_FINAL_PACKAGE')
text=f'''# 微生物补充文献：可获取全文提取交付\n\n来源范围：2086行，包含148行历史微生物、1938行P450Rdb（其中8行分类未定）；原始多篇引用已拆分，归并为{len(rs)}个文献/专利组，不是{len(rs)}个反应。\n\n本轮新增有效全文{len(q)}份，全部完成草稿提取；复用既有完整结果{reused}组。另有{counts.get('CORRECTION_NOTICE_CONTEXT_ONLY',0)}份更正通知，仅作上下文，不能算催化实验。公开下载尝试未取得可用全文的项目列在MISSING_FULLTEXT_DOI_AND_IDS.tsv；DOI纯文本见MISSING_FULLTEXT_DOI.txt，无DOI及专利另列。未获取不等于不存在或无活性。\n\n本轮新增AI观察{facts}条，不是独立Event数；字段逐字引文{quotes}条，源文件哈希与偏移回放通过。主要数据见extraction/EXPERIMENT_FACTS_AI_INTERPRETATIONS_NOT_ADMITTED.tsv与extraction/ORIGINAL_VERBATIM_FIELD_EVIDENCE.tsv。已有888篇/35篇的原结果不重复调用或覆盖，通过清单关联。\n\n所有引文由派生文本切片恢复，不等于PDF原图、SI、NMR或完整结构均已人工核验。酶归属、直接产物、构建体、组合体系及科学缺口保留HOLD；AI语义复核不是人工签核。原始来源文件路径/哈希、下载URL、HTTP尝试及失败原因保留于paper_results与metadata。\n\n新增正式Event/Claim=0，正式库、v0.8及Gold/G6不写入。Token累计{cost['returned_tokens']:,}，按已核实价格估算费用{cost['CNY_estimate_interval'][0]:.2f}–{cost['CNY_estimate_interval'][1]:.2f}元，以账单为准。\n'''
(O/'README_DELIVERY.md').write_text(text)
files=[O/n for n in ['README_DELIVERY.md','DELIVERY_VALIDATION.json','COST_ESTIMATE.json','SCOPE.json','PAPER_PLAN.json','MICROBIAL_PAPER_RECONCILIATION.tsv','MISSING_FULLTEXT_DOI_AND_IDS.tsv','MISSING_FULLTEXT_DOI.txt','NO_DOI_OR_PATENT_IDENTIFIERS.tsv','EXTRACTION_QUEUE.json']]
files+=list(E.glob('*.tsv'))+[E/'API_USAGE.jsonl',E/'REQUEST_DOCUMENT_MAP.jsonl']
for folder in ['paper_results','fulltext','downloaded','fulltext_xml','metadata','extraction/documents','repair_history']:
 files.extend(p for p in (O/folder).rglob('*') if p.is_file())
files=sorted(set(f for f in files if f.is_file()));manifest={str(f.relative_to(O)):sha(f) for f in files};put(O/'DELIVERY_SHA256.json',manifest)
z=R/'outputs/PCYPCatDB_microbe_completion_delivery_20261103.zip'
with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED) as outzip:
 for f in files+[O/'DELIVERY_SHA256.json']:outzip.write(f,str(f.relative_to(O)))
put(O/'RUN_STATE.json',{'state':'ACCESSIBLE_MICROBIAL_EXTRACTION_DELIVERED_UNAVAILABLE_DOIS_LISTED','updated_at_unix':time.time(),'delivery_zip':str(z),'scientific_admission':False})
print(json.dumps(val,ensure_ascii=False));print(z)
