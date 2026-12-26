from pathlib import Path
import json,csv,hashlib,collections,zipfile,shutil,importlib.util
ROOT=Path(__file__).resolve().parents[1];O=ROOT/'outputs/PCYPCatDB_final_validation35_20261102'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2))
def table(p,rs,fields=None):
 fields=fields or list(dict.fromkeys(k for r in rs for k in r)) or ['fact_id']
 with p.open('w') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader()
  for r in rs:w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in r.items()})
def main():
 sample=read(O/'FINAL35_SAMPLE_LOCKED.json');samplekeys={r['document_key'] for r in sample}
 inv=list(csv.DictReader((O/'ALL948_DOCUMENT_INVENTORY.tsv').open(),delimiter='\t'));docs={read(p)['document_key']:read(p) for p in (O/'documents').glob('*.json')}
 criteria=read(O/'ACCEPTANCE_CRITERIA_LOCKED.json')
 # Reconcile the effective, refined SI-aware offline plan without overwriting historical plan.
 counts=collections.Counter();raw_chars=selected_chars=0;reference_index=[];figure_tasks=[]
 for p in (O/'offline').glob('*.json'):
  x=read(p);key=x['document']['document_key'];raw_chars+=x['raw_chars'];selected_chars+=x['selected_chars']
  for v in x['paragraphs']:
   counts[v['role']]+=1
   if v['section']=='REFERENCES':
    reference_index.append({'document_key':key,'paragraph_id':v['id'],'source_path':v['source_path'],'source_file_sha256':v['source_sha256'],'start':v['start'],'end':v['end'],'use':'CITED_SOURCE_INDEX_NOT_CURRENT_EXPERIMENT'})
   if key in samplekeys and (v['section']=='CAPTION_TABLE' or v['figure_table_id'] or v['material_type']=='SI_TEXT'):
    figure_tasks.append({'document_key':key,'paragraph_id':v['id'],'source_path':v['source_path'],'source_file_sha256':v['source_sha256'],'figure_table_id':v['figure_table_id'],'page_number':v['page_number'],'raw_graphic_asset_path':v['primary_original_file_path'],'raw_graphic_asset_sha256':v['primary_original_file_sha256'],'caption_or_table_text_span_start':v['start'],'caption_or_table_text_span_end':v['end'],'image_or_table_column_visual_review':'PENDING','OCR_verified':'N','spectral_or_product_interpretation':'NOT_VERBATIM_TEXT','scientific_status':'HOLD_UNTIL_REQUIRED_ASSET_AND_LINKAGE_REVIEW'})
 table(O/'REFERENCE_INDEX_NOT_CURRENT_ASSAYS.tsv',reference_index);table(O/'FIGURE_TABLE_SI_REVIEW_TASKS.tsv',figure_tasks)
 sourcecache={};evidence=[];facts=[];esp=[];bad=[];sourcehashes={};missing_semantic_reviews=0
 for key,d in docs.items():
  for f in d['facts']:
   missing_semantic_reviews+=int(any('MISSING' in str(i) or 'INDEX_INVALID' in str(i) for i in f['AI_semantic_review'][2]));fid=hashlib.sha256((key+f['signature']).encode()).hexdigest()[:24];fs=f.get('f',{});flags=list(f.get('binding_errors',[]));status=f['machine_status']
   def val(k):return fs.get(k,[''])[0] if isinstance(fs.get(k,[]),list) and fs.get(k) else ''
   proofgroups={}
   for field,rr in f['field_evidence'].items():
    proofgroups[field]=[r['paragraph_id'] for r in rr]
    for r in rr:
     path=r['source_path']
     if path not in sourcecache:sourcecache[path]=Path(path).read_text(errors='replace');sourcehashes[path]=sha(path)
     ok=sourcecache[path][r['start']:r['end']]==r['original_quote'] and sourcehashes[path]==r['source_file_sha256']
     if not ok:bad.append({'fact_id':fid,'field':field,'paragraph_id':r['paragraph_id'],'error':'QUOTE_OR_SOURCE_HASH_MISMATCH'})
     evidence.append(dict(fact_id=fid,**r))
   if f['kind'] in ['CATALYTIC_POSITIVE','CATALYTIC_NEGATIVE']:
    for k in ['enzyme','substrate','product','linkage']:
     if not val(k) or not proofgroups.get(k):flags.append('ESP_OR_LINKAGE_EVIDENCE_MISSING:'+k);status='HOLD'
   if f['enzyme_type']=='NON_CYP':route='NON_CYP_ENZYME_BRANCH_NOT_CYP_EVENT'
   elif f['kind']=='CATALYTIC_NEGATIVE':route='NEGATIVE_EVIDENCE_SPECIFIED_ASSAY_ONLY'
   elif f['kind'] in ['EXPRESSION_CONTEXT','INTERACTION_CONTEXT']:route='FUNCTIONAL_EVIDENCE_NOT_CATALYTIC_EVENT'
   elif f['kind'] in ['GENETIC_CONTEXT','METHOD_ONLY','CONSTRUCT_INFO','STRUCTURE_BINDING','OTHER_CONTEXT','PRIOR_CITED']:route='CONTEXTUAL_OR_PRIOR_EVIDENCE_NOT_NEW_CURRENT_EVENT'
   elif f['kind'] in ['PATHWAY_COMBINATION','TENTATIVE_PRODUCT','NONENZYMATIC_OR_HOST']:route='HOLD_CATALYTIC_ATTRIBUTION'
   elif f['enzyme_type']!='CYP':route='HOLD_MEMBER_OR_FUSION_DOMAIN_IDENTITY'
   else:route='CYP_CATALYTIC_CANDIDATE_EVENT_OR_CLAIM_DEDUP_REQUIRED'
   if status=='HOLD':route='HOLD'
   # Primary graphs and raw spectra were not independently checked by these API text calls.
   science='HOLD_PRIMARY_STRUCTURE_OR_SCIENTIFIC_REVIEW_PENDING' if f['kind'].startswith('CATALYTIC') else 'PENDING_INDEPENDENT_HUMAN_REVIEW'
   row={'fact_id':fid,'document_key':key,'kind':f['kind'],'enzyme_type':f['enzyme_type'],'machine_status':status,'route':route,'scientific_review_status':science,'curator_interpretation_origin':'AI_STRUCTURED_EXTRACTION_NOT_ORIGINAL_EVIDENCE','guard_reasons':';'.join(dict.fromkeys(flags)),'formal_admission':'N'}
   for k in fs:
    if k in ['enzyme','source_taxon','expression_host','strain','construct','substrate','product','conditions','result','polarity','accession','linkage','locator']:row[k]=val(k)
   facts.append(row)
   esp.append({'fact_id':fid,'document_key':key,'enzyme_evidence_ids':proofgroups.get('enzyme',[]),'substrate_evidence_ids':proofgroups.get('substrate',[]),'product_evidence_ids':proofgroups.get('product',[]),'linkage_evidence_ids':proofgroups.get('linkage',[]),'AI_linkage_review':f['AI_semantic_review'],'same_experiment_human_verification':'PENDING','separate_quotes_preserved':'Y','no_quote_splicing':'Y','scientific_review_status':science,'formal_admission':'N'})
 table(O/'EFFECTIVE_FACTS_NOT_ADMITTED.tsv',facts);table(O/'ESP_SEPARATE_EVIDENCE_AND_LINKAGE.tsv',esp)
 # Current coverage: 25 reused, final35 attempted, 888 held behind independent human gate.
 coverage=[]
 for r in inv:
  key=r['document_key']
  if r['status']=='REUSE_TESTED25_NO_NEW_API':state='REUSED_TEST25_LOCKED_NO_REPEAT_API'
  elif key in samplekeys:state='FINAL35_SELECTED_TEXT_EXTRACTION_COMPLETE' if docs.get(key,{}).get('extraction_complete') else 'FINAL35_INCOMPLETE_OR_BUDGET_HOLD'
  else:state='OFFLINE_READY_WAITING_HUMAN_QUALITY_AND_COST_GATE'
  coverage.append(dict(document_key=key,state=state,source_sha256=r['source_sha256'],formal_admission='N'))
 table(O/'ALL948_CURRENT_COVERAGE.tsv',coverage)
 base=read(ROOT/'outputs/PCYPCatDB_v09_expansion_20261101/PROTECTED_BASELINE.json')
 protected=[{'path':p,'expected':h,'actual':sha(p),'unchanged':sha(p)==h} for p,h in base.items()]
 save(O/'PROTECTED_BASELINE_CHECK.json',{'files':protected,'all_unchanged':all(r['unchanged'] for r in protected)})
 manifest=read(O/'PRE_API_BLIND_MANIFEST.json')
 blindunchanged=all(sha(O/p)==h for p,h in manifest.items())
 checks={'all948_accounted_once':len(coverage)==948 and len({r['document_key'] for r in coverage})==948,'tested25_excluded_from_new_API_scope':sum(r['state']=='REUSED_TEST25_LOCKED_NO_REPEAT_API' for r in coverage)==25 and not ({r['document_key'] for r in coverage if r['state']=='REUSED_TEST25_LOCKED_NO_REPEAT_API'} & samplekeys),'remaining923_offline_preprocessed':len(list((O/'offline').glob('*.json')))==923,'all35_sample_IDs_unique_and_locked':len(samplekeys)==35,'all_original_quotes_replay':not bad,'original_evidence_and_AI_interpretation_separate':all(e['interpretation_origin']=='AI_FIELD_EXTRACTION_NOT_EVIDENCE' for e in evidence),'reused25_quotes_replay':not read(O/'REUSED25_POLICY_VALIDATION.json')['source_replay_errors'],'no_formal_admission':all(r['formal_admission']=='N' for r in facts),'human_blind_initial_files_unchanged':blindunchanged,'protected_baseline_unchanged':all(r['unchanged'] for r in protected)}
 save(O/'VERBATIM_VALIDATION.json',{'checks':checks,'all_passed':all(checks.values()),'original_quote_rows':len(evidence),'quote_errors':bad,'source_text_replay_does_not_certify_original_PDF_OCR':True,'scientific_approval':False})
 save(O/'OFFLINE_EFFECTIVE_SUMMARY.json',{'total_pool_before_tests':948,'reused25':25,'new_offline923':923,'last_sample35':35,'remaining888':888,'primary_raw_chars':raw_chars,'selected_chars_including_SI':selected_chars,'role_counts':dict(counts),'all_excluded_original_material_retained':True,'gold_precision_recall':'UNKNOWN_UNTIL_HUMAN_GOLD'})
 gate_spec=importlib.util.spec_from_file_location('gate',ROOT/'scripts/evaluate_final35_gate.py');gm=importlib.util.module_from_spec(gate_spec);gate_spec.loader.exec_module(gm);gate=gm.evaluate()
 run=read(O/'PILOT_RUN_SUMMARY.json');rolemetrics=read(O/'ACTUAL_INPUT_ROLE_METRICS.json') if (O/'ACTUAL_INPUT_ROLE_METRICS.json').exists() else {}
 total=run['returned_tokens'];complete=run['extraction_complete'];proxy=sum(r['machine_status']=='AI_TEXT_BOUND_CANDIDATE' for r in facts)
 save(O/'COST_QUALITY_METRICS.json',{'returned_tokens_including_retries_with_usage':total,'tokens_per_selected_paper':total/35,'tokens_per_extraction_complete_paper':total/complete if complete else None,'baseline_prior25_tokens_per_paper':4784918/25,'human_supported_facts_per_million_tokens':None,'independently_deduplicated_events_per_million_tokens':None,'human_seconds_per_supported_fact':None,'facts_with_missing_or_invalid_AI_review':missing_semantic_reviews,'AI_text_bound_proxy_count_not_human_validated':proxy,'AI_proxy_per_million_tokens':proxy*1000000/total if total else None,'human_metrics_status':'PENDING_NOT_SUBSTITUTED_WITH_AI_SCORES','input_role_metrics':rolemetrics,'mean_token_threshold':criteria['mean_new_tokens_per_paper_max'],'mean_token_threshold_passed':complete==35 and total/35<=criteria['mean_new_tokens_per_paper_max'],'initial_HTTP400_attempts':'Historical parameter-rejection failures retained separately; no usage returned; bill from provider authoritative.'})
 # Freeze and export the software without credentials.
 software=O/'software';software.mkdir(exist_ok=True)
 for name in ['prepare_production_extraction.py','enforce_verbatim_policy.py','run_final35_extraction.py','evaluate_final35_gate.py','replay_final35_input_costs.py','reuse25_verbatim_crosswalk.py','finalize_final35.py']:
  shutil.copy2(ROOT/'scripts'/name,software/name)
 shutil.copy2(ROOT/'tests/test_final35_verbatim.py',software/'test_final35_verbatim.py')
 shutil.copy2(ROOT/'docs/VERBATIM_FIRST_EVIDENCE_POLICY.md',O/'VERBATIM_FIRST_EVIDENCE_POLICY.md')
 msg=f'''# 全量离线处理与最后35篇验证（2026-11-02）

## 范围对账

948是扣除4篇锁定旧深读和4份错配正文后的既有可用文档总池，**尚未扣除25篇测试**。25篇均在池中；剩余923篇完成离线预处理。35篇为同一最终验证清单，另888篇已准备，未调用。没有新来源队列或新一轮5篇/20篇抽样。

全部948项在ALL948_CURRENT_COVERAGE.tsv中唯一对账。原文和SI保留，筛掉的引言/引用/通用方法只退出催化模型输入，不被删除。构建体、宿主、菌株、底物浓度/时间/对照、测活方法和相邻指代上下文仍保留。大型组学/基因目录不是测活SI，已单列目录与原始表格索引；不能将它们变成催化Event。

分层35篇：7个关键词富集设计组各5篇。分层是离线筛选标签，不是人工确认的研究设计或催化结论。包括5组有本地SI指针的材料，但不是5组测活SI或已审谱图。

## API实际结果

- 35篇目标，{len(docs)}篇有结果，{complete}篇完成选定实验段落提取；剩余失败/成本HOLD不会包装成完成。
- {len(facts)}条解释性草稿，{len(evidence)}条程序恢复的字段原文证据记录，均未准入。草稿不是独立反应数。
- 返回且有usage的响应累计{total:,} tokens，按35篇均摊{total/35:,.1f} tokens。实际费用以账户账单为准，未返回usage的失败不能据此称免费。
- 初次分类请求因JSON模式缺少显式JSON关键词被HTTP400拒绝。修复后单次验证成功再恢复同35篇；历史失败保留，未扩大范围。
- 原25篇缓存不重发。另用零API程序将其9,608条旧字段证据转换为同一原文政策格式，回放错误为0；不改变原决定。没有启动888篇，没有修改正式库。\n- {missing_semantic_reviews}条草稿的机器复核索引/结果缺失或不完整，已保持HOLD；不能把35篇选段处理完成说成全部语义复核完成。

## Verbatim-first硬规则

模型只能返回字段解释和段落ID；original_quote由源文件偏移恢复。每条引文独立保存，不能拼接、改写或翻译成“原文”。Enzyme/Substrate/Product/Linkage分别保存；curator_interpretation与original_quote不同列。

原文回放校验错误数：{len(bad)}。所有证据保留PMID/DOI、文本来源哈希、原PDF路径/哈希（能找到时）、段落ID、节、已知PDF页、图表ID和原文偏移。未知页码不补造。PDF派生Markdown逐字回放不等于原PDF字形、表格列、OCR或NMR/GC-MS/LC-MS图谱已核验；这些状态保持PENDING/HOLD。SI父文献关联、图表布局和结构未知时不准入。

EFFECTIVE_FACTS_NOT_ADMITTED.tsv中为有效待审状态；ESP_SEPARATE_EVIDENCE_AND_LINKAGE.tsv分列三组证据与实验关联。ORIGINAL_VERBATIM_FIELD_EVIDENCE.tsv仅包含程序恢复的原文。字段、同一实验及化学/图谱审核未闭合的核心记录继续HOLD。

## 人工盲审与全量门槛

你已确认没有独立人工金标准。HUMAN_GOLD_BLIND_ONLY.zip仅含原文、出处、空白人工标注表和协议，不含本次模型答案；先完成并锁定金标准，再看模型结果做匹配裁决。初始盲审材料完整性：{blindunchanged}。

精确率/召回率目前都是null，不以第二次AI调用代填。预先阈值：precision>=0.95，recall>=0.90，关键成员/菌株/构建体/方向/阳性阴性错误=0，原文回放100%，非CYP不得进入核心；未决SI/结构HOLD；平均每篇新增token<=50,000，试运行预算2,000,000。指标必须同时报告分母，未独立验证的“有效事实/百万token”和人工耗时保持未知。

全量门槛当前通过：{gate['allow_full888']}。阻断原因：{'; '.join(gate['blocked_reasons'])}。独立人工标注、逐项裁决和签核完成后，evaluate_final35_gate.py重算；只有所有条件PASS，full模式才可读取已准备的888篇清单。不会再自动抽新小批次，也不会仅凭手填PASS或AI评分放行。

## 交付入口

- HUMAN_GOLD_BLIND_ONLY.zip：先交给实际独立人工标注者；勿先看模型答案。
- HUMAN_GOLD_BLIND/HUMAN_GOLD_FACTS.tsv、HUMAN_DOCUMENT_COMPLETENESS.tsv：人工事实与整篇标注完成状态。
- ADJUDICATED_FACT_MATCHES_PENDING.tsv、HUMAN_GOLD_SIGNOFF.json：金标准锁定后填写，不由AI代签。
- OFFLINE_EFFECTIVE_SUMMARY.json、ALL948_CURRENT_COVERAGE.tsv、REMAINING888_EXECUTION_QUEUE.tsv：全量范围与后续清单。
- EFFECTIVE_FACTS_NOT_ADMITTED.tsv、ORIGINAL_VERBATIM_FIELD_EVIDENCE.tsv、ESP_SEPARATE_EVIDENCE_AND_LINKAGE.tsv：解释、原文与关联分离。
- FIGURE_TABLE_SI_REVIEW_TASKS.tsv：待看原图/表格/谱图任务，不是已验证图像。
- PER_PAPER_COST_AND_YIELD.tsv、COST_QUALITY_METRICS.json：成本、输入角色与仍待人工测量的效率指标。
- FULL_EXECUTION_GATE.json、VERBATIM_VALIDATION.json：上线门槛与机器证据完整性分开。
- offline/：923篇完整原段落及筛选理由；无原文删除。25篇复用原回归包，不重复入网。
- api_cache/、API_USAGE.jsonl、historical_HTTP400_failures/：成功响应、实际用量和失败历史。
- software/：可复现程序，无密钥。正式Event/Claim新增=0，v0.8/Gold-G6及5个受保护文件未变。

本包是全量提取的准备与最后分层验证，不是全库科学终审或正式数据发布。
'''
 (O/'README.md').write_text(msg)
 manifest={str(p.relative_to(O)):sha(p) for p in sorted(O.rglob('*')) if p.is_file() and '__pycache__' not in p.parts and p.name not in ['SHA256.json','finalization_receipt.log']}
 save(O/'SHA256.json',manifest)
 zp=O.with_suffix('.zip')
 with zipfile.ZipFile(zp,'w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(O.rglob('*')):
   if p.is_file() and '__pycache__' not in p.parts and p.name!='finalization_receipt.log':z.write(p,str(p.relative_to(O.parent)))
 with zipfile.ZipFile(zp) as z:assert z.testzip() is None
 print(json.dumps({'results':run,'verbatim_validation':all(checks.values()),'full_allowed':gate['allow_full888'],'zip':str(zp),'zip_sha256':sha(zp)},ensure_ascii=False,indent=2))
if __name__=='__main__':main()
