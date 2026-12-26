"""Locate verbatim source blocks for P450RDB rows in newly supplied PDFs.

Field co-occurrence is a search aid only. No catalytic assertion or admission is made.
"""
import csv,hashlib,json,re
from collections import Counter
from pathlib import Path
import pymupdf

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'work/p450rdb_newpdf_20261118'
MISSING=ROOT/'outputs/PCYPCatDB_microbe_completion_20261103/MISSING_FULLTEXT_DOI_AND_IDS.tsv'
RXN=Path('/Users/yangliantao/Desktop/p450rdb/1. Reactions.csv')
def norm(s):return re.sub(r'[^a-z0-9]','',str(s).lower())
def sha_text(s):return hashlib.sha256(s.encode()).hexdigest()
def names(r,prefix):
 return list(dict.fromkeys(x.strip() for i in range(1,7 if prefix=='Product' else 5) for x in [r.get(f'{prefix}{i}','')] if x.strip() and x.strip()!='/'))
def main():
 manifest=json.load(open(OUT/'PDF_MATCH_MANIFEST.json'))['files']
 missing={r['document_key']:r for r in csv.DictReader(MISSING.open(encoding='utf-8-sig'),delimiter='\t')}
 rxns=list(csv.DictReader(RXN.open(encoding='latin-1')))
 records=[]
 for m in manifest:
  if m['match_status']!='UNIQUE':continue
  key=next(iter(m['matched_missing_keys']))
  paper=missing[key]
  pdf=Path(m['pdf_path']);doc=pymupdf.open(pdf)
  blocks=[]
  for page_num,page in enumerate(doc,1):
   for b in page.get_text('blocks'):
    text=b[4].strip()
    if text:blocks.append((page_num,text,norm(text)))
  doc.close()
  for source_id in json.loads(paper['source_ids']):
   if not source_id.startswith('P450RDB:'):continue
   index=int(source_id.split(':')[1]);r=rxns[index-1]
   enzymes=[r['Symbol'].strip(),r['Name'].strip()]
   enzymes=[x for x in dict.fromkeys(enzymes) if x and x!='/']
   subs=names(r,'Substrate');prods=names(r,'Product')
   found=[]
   for page,text,flat in blocks:
    hits={'enzyme':[x for x in enzymes if len(norm(x))>=3 and norm(x) in flat],
          'substrate':[x for x in subs if len(norm(x))>=5 and norm(x) in flat],
          'product':[x for x in prods if len(norm(x))>=5 and norm(x) in flat]}
    score=4*bool(hits['enzyme'])+2*bool(hits['substrate'])+2*bool(hits['product'])
    if score:found.append({'page':page,'score':score,'field_hits':hits,'verbatim_pdf_block':text,'block_sha256':sha_text(text)})
   found.sort(key=lambda x:(-x['score'],x['page']))
   records.append({'document_key':key,'pmid':paper['pmid'],'doi':paper['doi'],'source_id':source_id,
                   'enzyme_names':enzymes,'substrates':subs,'products':prods,
                   'pdf_path':str(pdf),'pdf_sha256':m['sha256'],'match_basis':next(iter(m['matched_missing_keys'].values())),
                   'candidate_blocks':found[:5],
                   'source_locator_status':'FIELDS_IN_PDF_BLOCKS' if any(x['score']>=8 for x in found) else 'PARTIAL_FIELD_MATCH' if found else 'NO_FIELD_MATCH',
                   'scientific_verdict':'','formal_admission':'N',
                   'limitation':'Verbatim text candidates only; inspect experimental methods, figures, controls, chemical identity and SI before scientific judgment.'})
 path=OUT/'P450RDB_NEWPDF_SOURCE_EVIDENCE_CANDIDATES.jsonl'
 path.write_text(''.join(json.dumps(r,ensure_ascii=False)+'\n' for r in records),encoding='utf-8')
 print(json.dumps({'matched_papers':sum(x['match_status']=='UNIQUE' for x in manifest),'source_rows':len(records),'locator_status':dict(Counter(r['source_locator_status'] for r in records)),'evidence_file':str(path)},ensure_ascii=False))
if __name__=='__main__':main()
