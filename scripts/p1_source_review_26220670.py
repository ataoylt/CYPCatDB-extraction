"""Explicit AI review of 21 candidate rows from mango expression study PMID 26220670."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MASTER = Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_DUAL_SMILES_2124_EVIDENCE_01/CORE_2124/P1_1907_EVENT_QUOTE_DETAIL.tsv')
PDF = ROOT / 'output/pdfs/26220670.pdf'
OUT = ROOT / 'work/P1_evidence_review_20261118/P1_BATCH02_PMID26220670_AI独立复核.jsonl'


def main():
    with MASTER.open(encoding='utf-8-sig', newline='') as f:
        rows = [r for r in csv.DictReader(f, delimiter='\t') if r['pmid_assigned'] == '26220670']
    assert len(rows) == 21 and PDF.is_file()
    pdf_sha = hashlib.sha256(PDF.read_bytes()).hexdigest()
    reviewed = []
    for r in rows:
        if r['enzyme'] == 'F3H':
            verdict = 'MISATTRIBUTED'
            basis = "The candidate says F3H, whereas the source pathway text says F3'H (flavonoid 3'-hydroxylase); F3H is flavanone 3-hydroxylase, a distinct enzyme class. No direct catalytic experiment was performed in this mango study."
            action = "Correct enzyme-class assignment in candidate layer; retain as a literature pathway association, not a direct mango catalytic event."
        else:
            verdict = 'SECONDARY'
            basis = "The bound quote is a general pathway description. This study sequenced mango candidate genes, measured RT-PCR expression and compared phytochemical profiles; it did not assay mango F3'H conversion of dihydrokaempferol to dihydroquercetin."
            action = 'Retain as pathway/literature association only; do not admit as directly verified mango catalysis.'
        reviewed.append({
            'event_id': r['event_id'], 'candidate_id': r['candidate_id'], 'pmid': '26220670',
            'enzyme': r['enzyme'], 'substrate': r['substrate'], 'product': r['product'],
            'primary_quote_sha256': hashlib.sha256(r['primary_quote'].encode()).hexdigest(),
            'primary_quote_preserved_in_master': True, 'p1_ai_review_verdict': verdict,
            'p1_ai_review_basis': basis,
            'p1_ai_source_locator': 'PDF p.1 abstract; p.3 Fig.1 and candidate-gene identification; pp.6-7 RT-PCR Results',
            'p1_ai_recommended_action': action, 'p1_ai_local_pdf_sha256': pdf_sha,
            'p1_human_verdict': '', 'auto_admit': 'N', 'formal_db_written': 'N',
            'reviewer_type': 'AI_SOURCE_REVIEW',
            'review_status': 'AI_INDEPENDENT_REVIEW_PENDING_HUMAN_BATCH_ACCEPTANCE',
        })
    assert Counter(x['p1_ai_review_verdict'] for x in reviewed) == {'SECONDARY': 20, 'MISATTRIBUTED': 1}
    OUT.write_text(''.join(json.dumps(x, ensure_ascii=False) + '\n' for x in reviewed), encoding='utf-8')
    print(len(reviewed), Counter(x['p1_ai_review_verdict'] for x in reviewed))


if __name__ == '__main__':
    main()
