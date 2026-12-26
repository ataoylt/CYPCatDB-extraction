from pathlib import Path
import json,csv,hashlib,re,collections
ROOT=Path(__file__).resolve().parents[1];O=ROOT/'outputs/PCYPCatDB_final_validation35_20261102'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2))
policy={'name':'Verbatim-first Evidence Policy','version':'2026-11-02-v1','model_generated_original_quote_allowed':False,'quote_factory':'file[start:end] only; never concatenate separate spans','required_fields':['original_quote','original_language','source_pmid_doi','source_file_sha256','primary_original_file_sha256','section','page_number','paragraph_id','figure_table_id','evidence_role','quote_match_status','curator_interpretation','scientific_review_status'],'quote_replay_required':True,'derivative_exact_match_is_not_PDF_visual_verification':True,'separate_ESP_evidence':True,'same_experiment_linkage_required':True,'unresolved_member_or_linkage':'HOLD','OCR_requires_image_review':True,'spectral_AI_interpretation':'IMAGE_ASSISTED_INTERPRETATION_NEVER_VERBATIM_TEXT','formal_write_allowed':False}
put(O/'VERBATIM_FIRST_POLICY_LOCKED.json',policy)
checks=collections.Counter();sample=json.loads((O/'FINAL35_SAMPLE_LOCKED.json').read_text());si=[]
# Pre-API refinement, no paper re-selection and no source mutation.
for f in (O/'offline').glob('*.json'):
 x=json.loads(f.read_text());doc=x['document'];bypath=collections.defaultdict(list)
 for p in x['paragraphs']:
  if p['material_type']=='SI_TEXT':bypath[p['source_path']].append(p)
 for path,ps in bypath.items():
  head=Path(path).read_text(errors='replace')[:2200]
  if re.search(r'feature table|enrichment analysis|Kegg pathway|FPKM|BLAST results|identified genes in centromeric|number of CYP',head,re.I):role='SI_DATA_INDEX'
  elif re.search(r'Description of Additional Supplementary Files',head,re.I):role='SI_RESOURCE_INDEX'
  elif re.search(r'amino acid sequences|primer names|primer sequence',head,re.I):role='SI_IDENTITY_CONTEXT'
  else:role='SI_CORE'
  for i,p in enumerate(ps):
   p['role']=role
   if role in ['SI_DATA_INDEX','SI_RESOURCE_INDEX'] and i==0:p['role']='SI_CATALOG_CONTEXT'
   if role=='SI_IDENTITY_CONTEXT' and re.search(r'[ACDEFGHIKLMNPQRSTVWY]{60}',p['text']) and i>0:p['role']='SI_SEQUENCE_INDEX'
   p['reason']='SI_ROLE_CLASSIFICATION_NO_RAW_TABLE_REMOVAL';p['table_header_evidence_id']=ps[0]['id']
  si.append({'document_key':doc['document_key'],'path':path,'sha256':sha(path),'role':role,'parent_identity_verified':'N','raw_table_preserved':'Y','source_chars':sum(len(p['text']) for p in ps)})
 primary=Path(doc['local_body_path']);raw=primary.read_text(errors='replace')
 pp=ROOT/'output/pdfs'/f"{doc['pmid']}.pdf" if doc['pmid'] else Path('/nonexistent')
 primary_sha=sha(pp) if pp.is_file() else ''
 pagemarks=[(m.start(),int(m[1])) for m in re.finditer(r'(?m)^## 第 (\d+) 页',raw)]
 for p in x['paragraphs']:
  p['source_pmid_doi']={'pmid':doc['pmid'],'doi':doc['doi']};p['paragraph_id']=p['id'];p['original_language']='en_UNVERIFIED_LANGUAGE_HEURISTIC';p['figure_table_id']=';'.join(dict.fromkeys(re.findall(r'(?:Fig(?:ure)?\.?|Table|Supplementary (?:Fig(?:ure)?\.?|Table))\s*(?:S?\d+[A-Za-z]?)',p['text'],re.I)))
  p['page_number']=max((pg for off,pg in pagemarks if off<=p['start']),default=None) if p['material_type']=='PRIMARY_BODY' else None
  p['page_number_basis']='PDF_FILE_PAGE_INDEX_FROM_MD_MARKER' if p['page_number'] else 'UNKNOWN_DO_NOT_INFER'
  p['primary_original_file_path']=str(pp) if p['material_type']=='PRIMARY_BODY' and pp.is_file() else ''
  p['primary_original_file_sha256']=primary_sha if p['material_type']=='PRIMARY_BODY' else ''
  p['text_origin']='PDF_DERIVED_MARKDOWN' if p['material_type']=='PRIMARY_BODY' else 'SI_DERIVED_TEXT_PARENT_AND_RAW_LAYOUT_UNVERIFIED'
  p['original_visual_verification']='PENDING';p['scientific_review_status']='PENDING';checks[p['role']]+=1
 x['core_ids']=[p['id'] for p in x['paragraphs'] if p['role'] in ['CORE','SI_CORE']]
 x['selected_ids']=[p['id'] for p in x['paragraphs'] if p['role'] not in ['AUDIT_ONLY','METHOD_DUPLICATE_POINTER','SI_DATA_INDEX','SI_RESOURCE_INDEX','SI_SEQUENCE_INDEX']]
 x['selected_chars']=sum(len(p['text']) for p in x['paragraphs'] if p['id'] in set(x['selected_ids']));put(f,x)
# Blind text content unchanged; append neutral provenance only, no AI outputs.
blind=O/'HUMAN_GOLD_BLIND';e=[]
for c in sample:
 x=json.loads((O/'offline'/f"{c['slug']}.json").read_text());c['selected_chars']=x['selected_chars'];c['core_paragraphs']=len(x['core_ids'])
 for p in x['paragraphs']:
  e.append({k:p.get(k,'') for k in ['id','source_path','source_sha256','start','end','line','text','material_type','page_number','page_number_basis','primary_original_file_path','primary_original_file_sha256','figure_table_id']});e[-1]['document_key']=c['document_key']
with (blind/'ALL_ORIGINAL_EVIDENCE.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(e[0]),delimiter='\t');w.writeheader();w.writerows(e)
put(O/'FINAL35_SAMPLE_LOCKED.json',sample)
put(O/'PRE_API_BLIND_MANIFEST.json',{str(p.relative_to(O)):sha(p) for p in sorted(blind.glob('*')) if p.is_file()})
with (O/'SI_ROLE_INVENTORY.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(si[0]),delimiter='\t');w.writeheader();w.writerows(si)
put(O/'PRE_API_POLICY_REFINEMENT.json',{'same35_document_keys_unchanged':True,'API_calls_before_refinement':0,'sample_selected_chars_after_SI_role_filter':sum(c['selected_chars'] for c in sample),'all_offline_roles':dict(checks),'SI_role_counts':dict(collections.Counter(r['role'] for r in si)),'original_source_files_modified':False,'all_raw_SI_text_and_tables_preserved':True})
print('sample_chars',sum(c['selected_chars'] for c in sample),'SI_roles',dict(collections.Counter(r['role'] for r in si)))
