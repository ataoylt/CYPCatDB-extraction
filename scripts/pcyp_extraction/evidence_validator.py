from pathlib import Path
import hashlib
def normalize_field(value):
 if not isinstance(value,list) or not value or not isinstance(value[0],str):return '',[]
 if len(value)==2 and isinstance(value[1],list):return value[0],value[1]
 if all(isinstance(x,str) for x in value[1:]):return value[0],value[1:]
 return value[0],[]
def validate(fact,paragraphs):
 errors=[];fields={};quotes=[]
 for name,raw in fact.get('f',{}).items():
  value,ids=normalize_field(raw);fields[name]={'value':value,'ids':ids}
  if value and not ids:errors.append('UNBOUND:'+name)
  for eid in ids:
   if eid not in paragraphs:errors.append('INVALID_ID:'+eid);continue
   p=paragraphs[eid];path=Path(p['source_path'])
   text=path.read_text(errors='replace');q=text[p['start']:p['end']]
   if hashlib.sha256(path.read_bytes()).hexdigest()!=p['source_sha256'] or q!=p['text']:errors.append('SOURCE_REPLAY:'+eid);continue
   quotes.append({'field':name,'evidence_id':eid,'original_quote':q,'source_path':str(path),'source_sha256':p['source_sha256'],'start':p['start'],'end':p['end'],'curator_interpretation':value,'scientific_review_status':'PENDING'})
 complete=all(fields.get(k,{}).get('value') and fields.get(k,{}).get('ids') for k in ['enzyme','substrate','product','linkage'])
 return {'fields':fields,'quotes':quotes,'local_errors':errors,'ESP_linkage_bound':complete,'local_integrity_pass':not errors,'semantic_verification_implied':False}

def assemble_review_edges(document,records):
 """Stage B candidate edges only. Preserve each field span, never merge assays or quotes."""
 import re
 edges=[]
 for i,a in enumerate(records):
  for b in records[i+1:]:
   av=a['validation']['fields'];bv=b['validation']['fields']
   val=lambda fs,k:fs.get(k,{}).get('value','')
   if a['layers']['assay_type']!='UNKNOWN' and b['layers']['assay_type']!='UNKNOWN' and a['layers']['assay_type']!=b['layers']['assay_type']:continue
   same=[k for k in ['enzyme','construct','substrate','strain'] if val(av,k) and val(av,k)==val(bv,k)]
   if len(same)<2:continue
   aids={q['evidence_id'] for q in a['validation']['quotes']};bids={q['evidence_id'] for q in b['validation']['quotes']}
   figures=lambda r:set(re.findall(r'(?:Fig(?:ure)?\.?|Table)\s*S?\d+[A-Za-z]?', ' '.join(q['original_quote'] for q in r['validation']['quotes']),re.I))
   common_fig=figures(a)&figures(b)
   if not (aids&bids or common_fig):continue
   edges.append({'document_key':document,'left_signature':a['signature'],'right_signature':b['signature'],'shared_literal_fields':same,'shared_evidence_ids':sorted(aids&bids),'shared_figure_mentions':sorted(common_fig),'same_experiment_verified':False,'status':'ASSEMBLY_CANDIDATE_REQUIRES_LINKAGE_REVIEW','quote_splicing_allowed':False})
 return edges
