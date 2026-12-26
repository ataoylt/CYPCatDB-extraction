#!/usr/bin/env python3
"""Deterministically replay DeepSeek quotes against the local source PDF.

This is a technical gate, not a second scientific review: it verifies that the
model quote exists in the cited local PDF and that the Event belongs to the
same paper before a separate applier may append a formal decision.
"""
from __future__ import annotations
import json, re, sqlite3
from pathlib import Path
import pymupdf

ROOT=Path(__file__).resolve().parents[2]
DB=ROOT/json.loads((ROOT/'data/curation/publication_v1/current.json').read_text())['database']
SRC=ROOT/'work/deepseek_source_review'; OUT=SRC/'verified'; OUT.mkdir(exist_ok=True)
valid={'A','B','C','D','UNRESOLVED'}; axes={'enzyme_identity','source_species','substrate','product','direct_experiment'}
def norm(s): return re.sub(r'\s+',' ',s).strip().lower()
def main():
    con=sqlite3.connect(DB); con.row_factory=sqlite3.Row; summary=[]
    for path in sorted(SRC.glob('PMID_*.json')):
        r=json.loads(path.read_text()); paper=r['paper']['paper_id']; linked={x['event_id'] for x in r['linked_events']}
        pdf=ROOT/r['pdf_path']; doc=pymupdf.open(pdf); pages=[norm(p.get_text('text',sort=True)) for p in doc]; doc.close()
        rows=[]
        for item in r.get('proposal',{}).get('events',[]):
            quote=norm(str(item.get('exact_quote',''))); eid=item.get('event_id'); d=item.get('proposed_grade')
            found=[i+1 for i,t in enumerate(pages) if quote and quote in t]
            ok=eid in linked and d in valid and axes <= set(item.get('five_axes',{})) and bool(found)
            rows.append({'event_id':eid,'paper_id':paper,'proposed_grade':d,'quote_replayed':ok,'matched_pdf_pages':found,'failure_reason':'' if ok else 'EVENT_LINK_GRADE_AXES_OR_EXACT_QUOTE_FAILED','proposal':item})
        result={'source_proposal':str(path.relative_to(ROOT)),'paper_id':paper,'pdf_path':r['pdf_path'],'rows':rows,'all_rows_replayed':bool(rows) and all(x['quote_replayed'] for x in rows)}
        (OUT/path.name).write_text(json.dumps(result,ensure_ascii=False,indent=2)+'\n'); summary.extend(rows)
    (OUT/'summary.json').write_text(json.dumps({'rows':summary,'passed':sum(x['quote_replayed'] for x in summary),'failed':sum(not x['quote_replayed'] for x in summary)},ensure_ascii=False,indent=2)+'\n')
    con.close(); print(json.dumps({'proposals':len(list(SRC.glob('PMID_*.json'))),'events':len(summary),'passed':sum(x['quote_replayed'] for x in summary),'failed':sum(not x['quote_replayed'] for x in summary)}))
if __name__=='__main__': main()
