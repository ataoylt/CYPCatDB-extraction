"""Apply the quote factory policy to existing25 caches only; zero API calls."""
from pathlib import Path
import json,csv,re,hashlib
ROOT=Path(__file__).resolve().parents[1];O=ROOT/'outputs/PCYPCatDB_final_validation35_20261102';OLD=ROOT/'outputs/PCYPCatDB_evidence_bound_regression_20261102'
metadata={r['document_key']:r for r in csv.DictReader((ROOT/'outputs/PCYPCatDB_v09_full_primary_extraction_20261101/tables/DOCUMENT_MATERIALS_AND_IDENTITY.tsv').open(),delimiter='\t')}
cache={};rows=[];errors=[]
for group in ['original5','stratified20']:
 for path in (OLD/group/'documents').glob('*.json'):
  d=json.loads(path.read_text());meta=metadata[d['document_key']];pdf=ROOT/'output/pdfs'/f"{meta['pmid']}.pdf";pdfsha=hashlib.sha256(pdf.read_bytes()).hexdigest() if pdf.is_file() else ''
  for fact in d['facts']:
   for field,proofs in fact.get('field_evidence',{}).items():
    interpretation=fact.get('fields',{}).get(field,{}).get('v','')
    for e in proofs:
     p=Path(e['path'])
     if str(p) not in cache:cache[str(p)]=(p.read_text(errors='replace'),hashlib.sha256(p.read_bytes()).hexdigest())
     raw,h=cache[str(p)];quote=raw[e['start']:e['end']]
     if quote!=e['text'] or h!=e['source_sha256']:errors.append({'document_key':d['document_key'],'field':field,'source':str(p)});continue
     pg=max((int(m[1]) for m in re.finditer(r'(?m)^## 第 (\d+) 页',raw[:e['start']+1])),default=None)
     rows.append({'document_key':d['document_key'],'old_group':group,'old_fact_signature':fact['signature'],'field':field,'original_quote':quote,'original_language':'en_UNVERIFIED_LANGUAGE_HEURISTIC','source_pmid_doi':json.dumps({'pmid':meta['pmid'],'doi':meta['doi']}),'source_path':str(p),'source_file_sha256':h,'primary_original_file_path':str(pdf) if pdfsha else '', 'primary_original_file_sha256':pdfsha,'section':'PRIOR_CACHE_SECTION_NOT_REVALIDATED','page_number':pg,'paragraph_id':e['id'],'figure_table_id':';'.join(re.findall(r'(?:Fig(?:ure)?\.?|Table)\s*S?\d+[A-Za-z]?',quote,re.I)),'evidence_role':{'enzyme':'Enzyme','substrate':'Substrate','product':'Product'}.get(field,field),'quote_match_status':'EXACT_SOURCE_FILE_SPAN_NOT_PDF_VISUAL_CERTIFICATION','curator_interpretation':interpretation,'interpretation_origin':'REUSED_AI_FIELD_NOT_EVIDENCE','scientific_review_status':'PENDING_REUSE_PRIOR_GUARDED_DECISION_NO_PROMOTION','start':e['start'],'end':e['end'],'formal_admission':'N'})
with (O/'REUSED25_VERBATIM_POLICY_CROSSWALK.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
(O/'REUSED25_POLICY_VALIDATION.json').write_text(json.dumps({'reused_document_groups':25,'original_quote_rows':len(rows),'source_replay_errors':errors,'API_calls':0,'old_inputs_or_decisions_modified':False,'no_formal_promotion':True},ensure_ascii=False,indent=2))
print('reused_quotes',len(rows),'errors',len(errors),'API_calls',0)
