"""Safely ingest a user ZIP and link PDFs to P450RDB missing-literature rows."""
import csv,hashlib,json,re,zipfile
from pathlib import Path
import pymupdf

ROOT=Path(__file__).resolve().parents[1]
ZIP=Path('/Users/yangliantao/Library/Containers/com.tencent.xinWeChat/Data/Documents/xwechat_files/wxid_p3k3genvj7yk22_231b/msg/file/2026-11/涛(1).zip')
OUT=ROOT/'work/p450rdb_newpdf_20261118'
SOURCE=ROOT/'outputs/PCYPCatDB_microbe_completion_20261103/MISSING_FULLTEXT_DOI_AND_IDS.tsv'
DOI_RE=re.compile(r'10\.\d{4,9}/[^\s<>\]"“”]+',re.I)
def canon(x):return re.sub(r'[^a-z0-9]','',x.lower())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 OUT.mkdir(parents=True,exist_ok=True)
 missing=list(csv.DictReader(SOURCE.open(encoding='utf-8-sig'),delimiter='\t'))
 manifest=[]
 with zipfile.ZipFile(ZIP) as z:
  for i,info in enumerate(x for x in z.infolist() if not x.is_dir()):
   if not info.filename.lower().endswith('.pdf'):continue
   name=Path(info.filename).name
   dest=OUT/f'{i:03d}_{name}'
   if not dest.exists():dest.write_bytes(z.read(info))
   assert dest.stat().st_size==info.file_size
   try:
    doc=pymupdf.open(dest);pages=len(doc);text=' '.join(doc[j].get_text() for j in range(min(2,pages)));doc.close()
    doi_candidates=sorted(set(x.rstrip('.,);') for x in DOI_RE.findall(text)))
    status='READABLE' if len(text.strip())>100 else 'IMAGE_OR_ENCODING_CHECK'
   except Exception as e:pages=0;text='';doi_candidates=[];status='PDF_READ_ERROR:'+repr(e)
   hits=[]
   for row in missing:
    doi=row['doi'].strip()
    pmid=row['pmid'].strip()
    if doi and (canon(doi) in canon(name) or any(canon(doi)==canon(d) for d in doi_candidates)):
     hits.append((row['document_key'],'DOI'))
    elif pmid and (pmid in name or (len(text)>100 and re.search(r'\b'+re.escape(pmid)+r'\b',text))):
     hits.append((row['document_key'],'PMID'))
   uniq={key:kind for key,kind in hits}
   if not uniq and text:
    scores=[]
    body=canon(text[:12000])
    for row in missing:
     words=[w.lower() for w in re.findall(r'[A-Za-z0-9]+',row['title']) if len(w)>=4]
     if len(words)<5:continue
     score=sum(w in body for w in words)/len(words)
     if score>=0.9:scores.append((score,row['document_key']))
    scores.sort(reverse=True)
    if scores and (len(scores)==1 or scores[0][0]-scores[1][0]>=0.12):
     uniq={scores[0][1]:'TITLE_TOKEN_MATCH_REQUIRES_REVIEW'}
   manifest.append({'zip_member':info.filename,'pdf_path':str(dest),'sha256':sha(dest),'pages':pages,'extract_status':status,'doi_candidates':doi_candidates,'matched_missing_keys':uniq,'match_status':'UNIQUE' if len(uniq)==1 else 'MULTIPLE' if uniq else 'UNMATCHED'})
 (OUT/'PDF_MATCH_MANIFEST.json').write_text(json.dumps({'source_zip':str(ZIP),'source_zip_sha256':sha(ZIP),'missing_list_sha256':sha(SOURCE),'files':manifest},ensure_ascii=False,indent=2)+'\n')
 from collections import Counter
 print(json.dumps({'pdfs':len(manifest),'match_status':dict(Counter(x['match_status'] for x in manifest)),'matched_unique_keys':len({next(iter(x['matched_missing_keys'])) for x in manifest if x['match_status']=='UNIQUE'}),'extract_status':dict(Counter(x['extract_status'] for x in manifest))},ensure_ascii=False))
if __name__=='__main__':main()
