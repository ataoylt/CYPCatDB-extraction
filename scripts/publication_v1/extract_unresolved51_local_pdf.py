#!/usr/bin/env python3
"""Extract literal local-PDF evidence candidates for the 51 UNRES source queue.

Produces a working-layer TSV only. No Event/Claim/grade is changed until a
human-readable review confirms enzyme/substrate/product context.
"""
from __future__ import annotations
import csv,json,re,sqlite3
from pathlib import Path
from pypdf import PdfReader
ROOT=Path(__file__).resolve().parents[2];Q=ROOT/'outputs/unresolved_hold_evidence_audit_20261201/UNRESOLVED_ORIGINAL_SOURCE_EXTRACTION_QUEUE.tsv';OUT=ROOT/'outputs/unresolved51_local_pdf_extraction_20261201'
def tokens(s):
 s=(s or '').replace('α','alpha').replace('β','beta').replace('δ','delta').lower()
 return [x for x in re.findall(r'[a-z0-9]{4,}',s) if x not in {'cyp'}]
def find(page,words):
 p=page.lower();return all(w in p for w in words[:2]) if words else False
def main():
 OUT.mkdir(parents=True,exist_ok=True); rows=list(csv.DictReader(Q.open(encoding='utf-8'),delimiter='\t'));ptr=json.loads((ROOT/'data/curation/publication_v1/current.json').read_text());db=sqlite3.connect(ROOT/ptr['database']);db.row_factory=sqlite3.Row
 out=[]
 for r in rows:
  assets=list(db.execute("""select d.path,d.kind,d.identity_status from paper_event pe join paper p on p.paper_id=pe.paper_id join document_asset d on d.paper_id=p.paper_id where pe.event_id=? and d.kind like '%PDF%' and d.identity_status not like 'IDENTITY_MISMATCH%'""",(r['event_id'],)))
  best=None
  for a in assets:
   path=Path(a['path'])
   if not path.exists():continue
   try:text='\f'.join(page.extract_text() or '' for page in PdfReader(str(path)).pages)
   except Exception:continue
   for n,page in enumerate(text.split('\f'),1):
    e=find(page,tokens(r['reported_enzyme']));s=find(page,tokens(r['substrate_name']));p=find(page,tokens(r['product_name']))
    if sum((e,s,p))>=2:
     pos=min([page.lower().find(w) for ws in (tokens(r['reported_enzyme']),tokens(r['substrate_name']),tokens(r['product_name'])) for w in ws[:1] if page.lower().find(w)>=0] or [0])
     snippet=' '.join(page[max(0,pos-350):pos+900].split())
     best=(str(path),a['kind'],a['identity_status'],n,','.join(x for x,v in [('ENZYME',e),('SUBSTRATE',s),('PRODUCT',p)] if v),snippet);break
   if best:break
  status='LOCAL_PDF_TWO_OR_THREE_ENTITY_SPAN_FOUND' if best else 'NO_LOCAL_PDF_TWO_ENTITY_SPAN_FOUND'
  out.append({'event_id':r['event_id'],'pmids':r['pmids'],'enzyme':r['reported_enzyme'],'substrate':r['substrate_name'],'product':r['product_name'],'status':status,'pdf_path':best[0] if best else '','asset_kind':best[1] if best else '','identity_status':best[2] if best else '','page':best[3] if best else '','entities_found':best[4] if best else '','literal_excerpt':best[5] if best else ''})
 with (OUT/'UNRESOLVED51_LOCAL_PDF_EVIDENCE_CANDIDATES.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=out[0].keys(),delimiter='\t');w.writeheader();w.writerows(out)
 summary={'queue':len(out),'span_found':sum(x['status'].startswith('LOCAL') for x in out),'no_span':sum(x['status'].startswith('NO_') for x in out)}
 (OUT/'SUMMARY.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n');print(json.dumps(summary,ensure_ascii=False))
if __name__=='__main__':main()
