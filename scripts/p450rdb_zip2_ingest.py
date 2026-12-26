"""Ingest the user's second P450RDB PDF ZIP into the source-extraction queue.

This makes bibliographic candidates and verbatim locator blocks only. It does
not write SQLite or turn an external listing into a verified reaction.
"""
import csv
import hashlib
import json
import re
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import pymupdf

from p450rdb_newpdf_evidence import names, norm, sha_text

ROOT = Path(__file__).resolve().parents[1]
ZIP = Path('/Users/yangliantao/Library/Containers/com.tencent.xinWeChat/Data/Documents/xwechat_files/wxid_p3k3genvj7yk22_231b/msg/file/2026-11/涛2.zip')
OUT = ROOT / 'work/p450rdb_zip2_20261119'
RXN = Path('/Users/yangliantao/Desktop/p450rdb/1. Reactions.csv')
DOI_RE = re.compile(r'10\.\d{4,9}/[^\s<>\]"“”]+', re.I)
STOP = {'with','from','that','this','their','into','the','and','for','of','cytochrome','p450'}


def sha(data):return hashlib.sha256(data).hexdigest()
def tokens(s):return {w.lower() for w in re.findall(r'[A-Za-z]{4,}',s) if w.lower() not in STOP}
def doi(s):
 m=DOI_RE.search(s or '')
 return re.sub(r'[^a-z0-9]','',m.group(0).rstrip('.,);').lower()) if m else ''


def main():
 OUT.mkdir(parents=True,exist_ok=True)
 overrides=json.loads((OUT/'BIBLIOGRAPHIC_IDENTITY_OVERRIDES.json').read_text())
 with RXN.open(encoding='latin-1',newline='') as f:rxns=list(csv.DictReader(f))
 by_title=defaultdict(list);by_pmid=defaultdict(list);by_doi=defaultdict(list)
 for n,r in enumerate(rxns,1):
  title=(r.get('Title') or '').strip()
  if title not in {'','/'}:by_title[title].append(n)
  for pmid in re.findall(r'\b\d{6,9}\b',r.get('PMID','')):by_pmid[pmid].append(n)
  d=doi(r.get('DOI',''))
  if d:by_doi[d].append(n)
 old_hashes={x['sha256'] for x in json.load(open(ROOT/'work/p450rdb_newpdf_20261118/PDF_MATCH_MANIFEST.json'))['files']}
 manifest=[];records=[]
 with zipfile.ZipFile(ZIP) as z:
  entries=[x for x in z.infolist() if not x.is_dir() and x.filename.lower().endswith('.pdf')]
  for n,entry in enumerate(entries,1):
   safe=re.sub(r'[^A-Za-z0-9._-]','_',Path(entry.filename).name)
   dest=OUT/f'{n:03d}_{safe}'
   data=z.read(entry)
   if not dest.exists():dest.write_bytes(data)
   if sha(dest.read_bytes())!=sha(data):raise RuntimeError('extracted PDF hash mismatch')
   h=sha(data)
   with pymupdf.open(dest) as doc:
    first=doc[0].get_text() if len(doc) else ''
    first_two=' '.join(doc[i].get_text() for i in range(min(2,len(doc))))
    blocks=[(page_no,b[4].strip(),norm(b[4])) for page_no,page in enumerate(doc,1)
            for b in page.get_text('blocks') if b[4].strip()]
    pages=len(doc)
   filename_doi=doi(Path(entry.filename).name.replace('_','/'))
   pdf_dois={doi(x) for x in DOI_RE.findall(first_two)}
   pdf_dois.discard('')
   exact=set()
   for d in pdf_dois|({filename_doi} if filename_doi else set()):exact.update(by_doi.get(d,[]))
   if not exact:
    for pmid in re.findall(r'\b\d{6,9}\b',Path(entry.filename).name):exact.update(by_pmid.get(pmid,[]))
   basis='DOI_OR_FILENAME_PMID' if exact else 'TITLE_FIRST_PAGE_REQUIRES_VERIFICATION'
   title='';score=0.0;second=0.0
   if exact:
    titles=Counter(rxns[i-1].get('Title','') for i in exact)
    title=titles.most_common(1)[0][0]
    selected=sorted(exact)
   else:
    ranked=[]
    text=first.lower()
    for t,ids in by_title.items():
     words=tokens(t)
     if len(words)<4:continue
     value=sum(w in text for w in words)/len(words)
     if value>=.7:ranked.append((value,t,ids))
    ranked.sort(key=lambda x:(-x[0],-len(tokens(x[1])),x[1]))
    if ranked:
     score,title,selected=ranked[0]
     second=ranked[1][0] if len(ranked)>1 else 0
     # Ambiguous title candidates stay in identity triage, not science review.
     if second>=score-.05 and ranked[1][1]!=title:selected=[]
    else:selected=[]
   override=overrides.get(entry.filename)
   if override:
    selected=override['source_rows']
    basis='MANUAL_BIBLIOGRAPHIC_IDENTITY:'+override['basis']
    title=rxns[selected[0]-1]['Title']
   key='ZIP2:'+h[:16]
   manifest.append({'zip_member':entry.filename,'pdf_path':str(dest),'sha256':h,'pages':pages,
                    'duplicate_pdf_from_first_zip':h in old_hashes,'bibliographic_title':title,
                    'title_token_score_first_page':round(score,3),'second_best_score':round(second,3),
                    'matched_missing_keys':{key:basis} if selected else {},
                    'match_status':'UNIQUE' if selected else 'UNMATCHED',
                    'source_ids':[f'P450RDB:{i}' for i in selected],
                    'doi_candidates_first_two_pages':sorted(pdf_dois)})
   for i in selected:
    r=rxns[i-1];sid=f'P450RDB:{i}'
    enzymes=list(dict.fromkeys(x.strip() for x in (r['Symbol'],r['Name']) if x.strip() not in {'','/'}))
    subs=names(r,'Substrate');prods=names(r,'Product')
    found=[]
    for page,text,flat in blocks:
     hits={'enzyme':[x for x in enzymes if len(norm(x))>=3 and norm(x) in flat],
           'substrate':[x for x in subs if len(norm(x))>=5 and norm(x) in flat],
           'product':[x for x in prods if len(norm(x))>=5 and norm(x) in flat]}
     strength=4*bool(hits['enzyme'])+2*bool(hits['substrate'])+2*bool(hits['product'])
     if strength:found.append({'page':page,'score':strength,'field_hits':hits,
                                'verbatim_pdf_block':text,'block_sha256':sha_text(text)})
    found.sort(key=lambda x:(-x['score'],x['page']))
    records.append({'document_key':key,'pmid':r['PMID'].replace('/','').strip(),
                    'doi':r['DOI'].replace('/','').strip(),'source_id':sid,
                    'bibliographic_title':title,'enzyme_names':enzymes,'substrates':subs,'products':prods,
                    'pdf_path':str(dest),'pdf_sha256':h,'match_basis':basis,
                    'candidate_blocks':found[:5],
                    'source_locator_status':'FIELDS_IN_PDF_BLOCKS' if any(x['score']>=8 for x in found)
                    else 'PARTIAL_FIELD_MATCH' if found else 'NO_FIELD_MATCH',
                    'scientific_verdict':'','formal_admission':'N',
                    'limitation':'Bibliographic identity and actual catalysis require source review.'})
 (OUT/'PDF_MATCH_MANIFEST.json').write_text(json.dumps({'source_zip':str(ZIP),'source_zip_sha256':sha(ZIP.read_bytes()),'files':manifest},ensure_ascii=False,indent=2)+'\n')
 (OUT/'SOURCE_EVIDENCE_CANDIDATES.jsonl').write_text(''.join(json.dumps(r,ensure_ascii=False)+'\n' for r in records))
 print(json.dumps({'pdfs':len(manifest),'match_status':dict(Counter(x['match_status'] for x in manifest)),
                   'source_pdf_pairs':len(records),'unique_source_rows':len({x['source_id'] for x in records}),
                   'duplicates_from_zip1':sum(x['duplicate_pdf_from_first_zip'] for x in manifest)},ensure_ascii=False))


if __name__=='__main__':main()
