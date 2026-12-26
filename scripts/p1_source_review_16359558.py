"""Explicit AI source review of the 29 P1 rows linked to PMID 16359558."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MASTER = Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_DUAL_SMILES_2124_EVIDENCE_01/CORE_2124/P1_1907_EVENT_QUOTE_DETAIL.tsv')
PDF = ROOT / 'output/pdfs/16359558.pdf'
OUT = ROOT / 'work/P1_evidence_review_20261118/P1_BATCH02_PMID16359558_AI独立复核.jsonl'


def main():
    with MASTER.open(encoding='utf-8-sig', newline='') as f:
        rows = [r for r in csv.DictReader(f, delimiter='\t') if r['pmid_assigned'] == '16359558']
    assert len(rows) == 29 and PDF.is_file()
    pdf_sha = hashlib.sha256(PDF.read_bytes()).hexdigest()
    reviewed = []
    for r in rows:
        if r['product'].casefold() == 'p-coumaroyl-coa':
            verdict = 'MISATTRIBUTED'
            basis = 'The assayed C4H conversion in Results p.4 and Fig.2 is cinnamic acid to p-coumaric acid. p-Coumaroyl-CoA is a downstream 4CL product, not a C4H product in this paper.'
            action = 'Remove this product assignment from the C4H reaction candidate; retain the original quote for traceability.'
        else:
            verdict = 'PARTIAL'
            basis = 'The paper directly assays apple MdC4H1 in Nicotiana benthamiana leaves after cinnamic-acid infiltration and detects p-coumaric acid by HPLC versus empty-vector control. Candidate enzyme is generic C4H; bound quote is a negative Agrobacterium-control sentence, not the full ESP evidence. Fig.2 caption says AdC4H while Results names MdC4H1, requiring member-label reconciliation.'
            action = 'Retain direct conversion at paper level; reconcile MdC4H1 versus Fig.2 AdC4H label and collapse duplicate generic C4H rows before member-specific admission.'
        reviewed.append({
            'event_id': r['event_id'], 'candidate_id': r['candidate_id'], 'pmid': '16359558',
            'enzyme': r['enzyme'], 'substrate': r['substrate'], 'product': r['product'],
            'primary_quote_sha256': hashlib.sha256(r['primary_quote'].encode()).hexdigest(),
            'primary_quote_preserved_in_master': True,
            'p1_ai_review_verdict': verdict, 'p1_ai_review_basis': basis,
            'p1_ai_source_locator': 'PDF pp.3-4 Results, p.3 Fig.2 and caption',
            'p1_ai_recommended_action': action, 'p1_ai_local_pdf_sha256': pdf_sha,
            'p1_human_verdict': '', 'auto_admit': 'N', 'formal_db_written': 'N',
            'reviewer_type': 'AI_SOURCE_REVIEW',
            'review_status': 'AI_INDEPENDENT_REVIEW_PENDING_HUMAN_BATCH_ACCEPTANCE',
        })
    assert Counter(x['p1_ai_review_verdict'] for x in reviewed) == {'PARTIAL': 28, 'MISATTRIBUTED': 1}
    OUT.write_text(''.join(json.dumps(x, ensure_ascii=False) + '\n' for x in reviewed), encoding='utf-8')
    print(len(reviewed), Counter(x['p1_ai_review_verdict'] for x in reviewed))


if __name__ == '__main__':
    main()
