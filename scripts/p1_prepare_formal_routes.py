"""Prepare source and external-correspondence routes for reviewed P1 Events.

Only an exact PMID + enzyme + directed pair match (names or stereochemical
SMILES) licenses a P450RDB corroboration candidate. Verbatim quotes are replayed
against the local PDF independently of the original P1 runner's hash check.
"""
import csv
import hashlib
import json
import re
import sys
from collections import defaultdict, Counter
from pathlib import Path

import pymupdf
from rdkit import Chem, RDLogger

RDLogger.DisableLog('rdApp.*')
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import p1_full_review_runner as review

OUT=ROOT/'work/P1_evidence_review_20261118'
RXN=Path('/Users/yangliantao/Desktop/p450rdb/1. Reactions.csv')

def norm(s):return re.sub(r'[^a-z0-9]','',str(s or '').lower())
def space(s):return re.sub(r'\s+',' ',str(s or '')).strip().casefold()
def smiles(s):
 try:
  mol=Chem.MolFromSmiles(s or '')
  return Chem.MolToSmiles(mol,isomericSmiles=True) if mol else ''
 except Exception:return ''
def hashfile(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return h.hexdigest()
def binomial(s):return ' '.join(re.findall(r'[A-Za-z]+',str(s or ''))[:2]).lower()

def main():
 with review.MASTER.open(encoding='utf-8-sig',newline='') as f:master=list(csv.DictReader(f,delimiter='\t'))
 with RXN.open(encoding='latin-1',newline='') as f:rxns=list(csv.DictReader(f))
 by_pmid=defaultdict(list)
 for i,r in enumerate(rxns,1):
  for pm in re.findall(r'\b\d{6,9}\b',r.get('PMID','')):by_pmid[pm].append((i,r))
 completed=review.completed(review.source_rows())
 import sqlite3
 pointer=json.loads((ROOT/'data/curation/publication_v1/current.json').read_text())
 with sqlite3.connect(ROOT/pointer['database']) as db:
  event_species={event_id:species for event_id,species in db.execute('SELECT event_id,source_organism FROM event')}
 results={}
 with (OUT/'P1_BATCH01_152_AI独立复核_原样保存.tsv').open(encoding='utf-8-sig',newline='') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   results[r['event_id']]={'verdict':r['p1_ai_review_verdict'],'basis':r['p1_ai_review_basis'],
                           'locator':r['p1_ai_source_locator'],'limitation':r['p1_ai_limitation'],
                           'review_origin':'BATCH01_HUMAN_REPORT_LEVEL_APPROVED',
                           'new_pdf_excerpt':'','new_pdf_page':None}
 for pm,meta in completed.items():
  for line in Path(meta['path']).read_text().splitlines():
   if not line.strip():continue
   r=json.loads(line)
   if r['pmid']!=pm:continue
   results[r['event_id']]={'verdict':r['p1_ai_review_verdict'],'basis':r['p1_ai_review_basis'],
                           'locator':r['p1_ai_source_locator'],'limitation':r.get('p1_ai_limitation',''),
                           'review_origin':'AI_SOURCE_REVIEW_PENDING_HUMAN',
                           'new_pdf_excerpt':r.get('p1_ai_original_pdf_excerpt',''),
                           'new_pdf_page':r.get('p1_ai_original_pdf_page')}
 # Later literal-excerpt remediation may repair an otherwise valid scientific
 # judgment.  It may only add a replayable source excerpt; it never changes the
 # verdict, basis, human boundary, or external-match decision.
 for repair_path in OUT.glob('P1_REMEDIATION_PMID*_PDF_EXCERPTS.jsonl'):
  for line in repair_path.read_text(encoding='utf-8').splitlines():
   if not line.strip(): continue
   repair=json.loads(line)
   if repair.get('remediation_status') != 'EXACT_PDF_EXCERPT': continue
   target=results.get(repair.get('event_id'))
   if target is None: continue
   target['new_pdf_excerpt']=repair.get('original_pdf_excerpt','')
   target['new_pdf_page']=repair.get('original_pdf_page')
 assert len(results)==152+sum(x['rows'] for x in completed.values())
 pdf_cache={}
 routes=[]
 for r in master:
  event_id=r['event_id']
  if event_id not in results:continue
  pmid=r['pmid_assigned'];pdf=ROOT/'output/pdfs'/f'{pmid}.pdf'
  if pmid not in pdf_cache:
   if pdf.exists():
    with pymupdf.open(pdf) as d:pages=[page.get_text() for page in d]
    pdf_cache[pmid]=(str(pdf),hashfile(pdf),pages)
   else:pdf_cache[pmid]=('', '', [])
  path,pdf_sha,pages=pdf_cache[pmid]
  quote=r['primary_quote']
  replay=[i for i,t in enumerate(pages,1) if quote and space(quote) in space(t)]
  fresh=results[event_id].get('new_pdf_excerpt') or ''
  fresh_page=results[event_id].get('new_pdf_page')
  fresh_valid=bool(fresh and isinstance(fresh_page,int) and 1<=fresh_page<=len(pages)
                   and space(fresh) in space(pages[fresh_page-1]))
  source_excerpt=fresh if fresh_valid else quote if replay else ''
  source_pages=[fresh_page] if fresh_valid else replay
  sub_smi,prod_smi=smiles(r['substrate_smiles']),smiles(r['product_smiles'])
  matches=[]
  for i,x in by_pmid.get(pmid,[]):
   if norm(r['enzyme']) not in {norm(x['Symbol']),norm(x['Name'])}:continue
   named=norm(r['substrate'])==norm(x['Substrate1']) and norm(r['product'])==norm(x['Product1'])
   structured=bool(sub_smi and prod_smi and sub_smi==smiles(x['sub_Smiles1']) and prod_smi==smiles(x['pro_Smiles1']))
   if named or structured:
    matches.append({'source_id':f'P450RDB:{i}','match_basis':'PMID_ENZYME_DIRECTED_NAMES' if named else 'PMID_ENZYME_DIRECTED_ISOMERIC_SMILES',
                    'source_scope':x['Species'],'source_species':x['Species name'],
                    'source_row_sha256':hashlib.sha256(json.dumps(x,ensure_ascii=False,sort_keys=True).encode()).hexdigest()})
  exact=matches[0] if len(matches)==1 and matches[0]['source_scope'].lower()=='plant' else None
  existing_species=event_species.get(event_id,'')
  if exact and existing_species and binomial(existing_species)==binomial(exact['source_species']):
   external_status='UNIQUE_EXACT_PLANT_AND_SPECIES_MATCH'
  elif exact and existing_species:
   external_status='SPECIES_MISMATCH_HOLD'
  elif exact:
   external_status='EVENT_SPECIES_UNKNOWN_HOLD'
  else:
   external_status='NO_UNIQUE_EXACT_PLANT_MATCH'
  routes.append({'event_id':event_id,'candidate_id':r['candidate_id'],'pmid':pmid,
                 'enzyme':r['enzyme'],'substrate':r['substrate'],'product':r['product'],
                 'substrate_smiles':r['substrate_smiles'],'product_smiles':r['product_smiles'],
                 'primary_quote':quote,'primary_quote_sha256':hashlib.sha256(quote.encode()).hexdigest(),
                 'quote_pdf_path':path,'quote_pdf_sha256':pdf_sha,'quote_replay_pages':replay,
                 'quote_replay_status':'EXACT_TEXT_REPLAY' if replay else 'MASTER_QUOTE_NOT_REPLAYED',
                 'source_excerpt':source_excerpt,'source_excerpt_sha256':hashlib.sha256(source_excerpt.encode()).hexdigest(),
                 'source_excerpt_pages':source_pages,
                 'source_excerpt_status':'EXACT_NEW_SOURCE_EXCERPT' if fresh_valid else 'EXACT_MASTER_QUOTE' if replay else 'NO_REPLAYABLE_EXCERPT',
                 'review':results[event_id],'existing_event_species':existing_species,
                 'external_p450rdb_match':exact,
                 'external_match_count':len(matches),'external_match_scope':Counter(x['source_scope'] for x in matches),
                 'external_support_status':external_status})
 dest=OUT/'P1_FORMAL_SOURCE_ROUTES.jsonl'
 dest.write_text(''.join(json.dumps(x,ensure_ascii=False,default=dict)+'\n' for x in routes))
 summary={'reviewed_events':len(routes),'quote_replayed':sum(x['quote_replay_status']=='EXACT_TEXT_REPLAY' for x in routes),
          'source_excerpt_replayed':sum(x['source_excerpt_status']!='NO_REPLAYABLE_EXCERPT' for x in routes),
          'external_match_status':dict(Counter(x['external_support_status'] for x in routes)),
          'verdicts':dict(Counter(x['review']['verdict'] for x in routes)),
          'master_sha256':hashfile(review.MASTER),'p450rdb_csv_sha256':hashfile(RXN),
          'routes_sha256':hashfile(dest)}
 (OUT/'P1_FORMAL_SOURCE_ROUTES_SUMMARY.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
 print(json.dumps(summary,ensure_ascii=False))

if __name__=='__main__':main()
