"""Explicit source review of 11 P1 rows in five newly supplied PDFs."""

import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MASTER = Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_DUAL_SMILES_2124_EVIDENCE_01/CORE_2124/P1_1907_EVENT_QUOTE_DETAIL.tsv')
OUT = ROOT / 'work/P1_evidence_review_20261118'
IDS = {'11463295', '12228585', '14617078', '15271351', '18230623'}

JUDGMENTS = {
    '18230623': ('PARTIAL', 'Original JBC paper directly demonstrates recombinant CYP80G2 conversion of (S)-reticuline to corytuberine in yeast; product was compared to authentic material by LC-NMR and LC-MS/MS. The stored primary_quote is a later pathway/Fig.3 passage and is not the decisive passage in this PDF. Four candidate rows duplicate the same enzyme/substrate/product.', 'PDF pp.1-2 abstract/introduction, pp.6-7 product identification and Fig.5', 'Rebind source evidence to actual assay/product-identification passage; deduplicate before any formal admission.'),
    '11463295': ('SECONDARY', 'This Organic Letters article tests DoxA conversion of desacetyladriamycin to 10-hydroxydesacetyladriamycin. Its discussion refers to earlier DoxA anthracycline C13/C14 steps; the four candidate reactions were not the assayed conversions of this paper.', 'PDF pp.1-3, especially abstract and p.3 Discussion', 'Retain historical pathway citation; bind the four specific reactions to the earlier direct experimental publication if available.'),
    '12228585': ('MISATTRIBUTED', 'The 1995 paper detects tabersonine 16-hydroxylase activity in Catharanthus extracts and P450-type inhibitor dependence; it did not identify or assay the later named CYP71D12 protein. The stored quote is an affiliation block, not reaction evidence.', 'PDF p.1 abstract, pp.3-5 enzyme/product assays', 'Keep enzyme-class activity separately; find the later CYP71D12 member-specific paper before using this named candidate.'),
    '14617078': ('PARTIAL', 'Original Plant Journal Fig.4 and Table 1 show recombinant MtI3′H/MtCYP81E9 yeast microsomes converting formononetin to calycosin with empty-vector and NADPH controls. The stored primary_quote describes a different pathway text and does not occur as the direct assay evidence in this PDF; its text layer also has a broken font encoding.', 'PDF p.5 Fig.4(e,f), p.6 Table 1 and Results (visual page inspection)', 'Rebind to original Fig.4/Table 1 and source text; keep current quote mismatch explicit before VERIFIED.'),
    '15271351': ('PARTIAL', 'This paper reports nocL gene disruption eliminating the oxime-containing metabolite and cites an earlier study demonstrating recombinant NocL with nocardicin C. Current paper supplies genetic support and secondary citation, not a fresh direct C-to-A single-enzyme assay.', 'PDF p.1 introduction; pp.4-5 nocL locus/knockout; ref.19 on p.11', 'Retain functional support; retrieve and bind the cited 2002 direct NocL assay before direct-reaction verification.'),
}


def main():
    with MASTER.open(encoding='utf-8-sig', newline='') as f:
        rows = [r for r in csv.DictReader(f, delimiter='\t') if r['pmid_assigned'] in IDS]
    assert len(rows) == 11
    data = []
    for r in rows:
        pmid = r['pmid_assigned']
        verdict, basis, locator, action = JUDGMENTS[pmid]
        pdf = ROOT / 'output/pdfs' / f'{pmid}.pdf'
        assert pdf.is_file()
        data.append({
            'event_id': r['event_id'], 'candidate_id': r['candidate_id'], 'pmid': pmid,
            'enzyme': r['enzyme'], 'substrate': r['substrate'], 'product': r['product'],
            'primary_quote_sha256': hashlib.sha256(r['primary_quote'].encode()).hexdigest(),
            'primary_quote_preserved_in_master': True,
            'p1_ai_review_verdict': verdict, 'p1_ai_review_basis': basis,
            'p1_ai_source_locator': locator, 'p1_ai_recommended_action': action,
            'p1_ai_local_pdf_sha256': hashlib.sha256(pdf.read_bytes()).hexdigest(),
            'p1_human_verdict': '', 'auto_admit': 'N', 'formal_db_written': 'N',
            'reviewer_type': 'AI_SOURCE_REVIEW',
            'review_status': 'AI_INDEPENDENT_REVIEW_PENDING_HUMAN_BATCH_ACCEPTANCE',
        })
    assert Counter(r['p1_ai_review_verdict'] for r in data) == {'PARTIAL': 6, 'SECONDARY': 4, 'MISATTRIBUTED': 1}
    OUT.mkdir(exist_ok=True)
    path = OUT / 'P1_BATCH02_NEW5_PDF_11_AI独立复核.jsonl'
    path.write_text(''.join(json.dumps(r, ensure_ascii=False) + '\n' for r in data), encoding='utf-8')
    print(json.dumps({'rows': len(data), 'verdicts': dict(Counter(r['p1_ai_review_verdict'] for r in data))}))


if __name__ == '__main__':
    main()
