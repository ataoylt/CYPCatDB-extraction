"""Build a source-location inventory for the remaining P1 events.

This is a preflight, not scientific adjudication. Text matches do not imply VERIFIED.
"""

import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parents[1]
MASTER = Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_DUAL_SMILES_2124_EVIDENCE_01/CORE_2124/P1_1907_EVENT_QUOTE_DETAIL.tsv')
OUT = ROOT / 'work/P1_evidence_review_20261118'
DONE_PMIDS = {'27703160', '30472753', '28165039', '26801524', '36818367', '10681464', '22215681', '40435688', '20843794', '37186600'}
MISSING_DOI = {
    '18230623': ('10.1074/jbc.M705082200', 'https://pubmed.ncbi.nlm.nih.gov/18230623/'),
    '11463295': ('10.1021/ol015998x', 'https://pubmed.ncbi.nlm.nih.gov/11463295/'),
    '14617078': ('10.1046/j.1365-313x.2003.01893.x', 'https://pubmed.ncbi.nlm.nih.gov/14617078/'),
    '12228585': ('10.1104/pp.109.1.131', 'https://pubmed.ncbi.nlm.nih.gov/12228585/'),
    '15271351': ('10.1016/j.chembiol.2004.04.012', 'https://pubmed.ncbi.nlm.nih.gov/15271351/'),
}


def norm(s):
    return re.sub(r'\s+', ' ', s).strip().casefold()


def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def main():
    with MASTER.open(encoding='utf-8-sig', newline='') as f:
        rows = [r for r in csv.DictReader(f, delimiter='\t') if r['pmid_assigned'] not in DONE_PMIDS]
    assert len(rows) == 1705
    by_pmid = defaultdict(list)
    for r in rows:
        by_pmid[r['pmid_assigned']].append(r)
    assert len(by_pmid) == 563
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    missing = []
    paper_errors = []
    for pmid, group in sorted(by_pmid.items()):
        path = Path(group[0]['pdf_path_resolved']) if group[0]['pdf_path_resolved'] else ROOT / 'output/pdfs' / f'{pmid}.pdf'
        if not path or not path.is_file():
            doi, url = MISSING_DOI.get(pmid, ('', ''))
            missing.append({'pmid': pmid, 'doi': doi, 'doi_source_url': url,
                            'event_count': len(group), 'event_ids': [r['event_id'] for r in group],
                            'local_pdf_status': 'NOT_FOUND_IN_PROJECT'})
            for r in group:
                results.append({'event_id': r['event_id'], 'pmid': pmid, 'source_status': 'PDF_NOT_LOCAL',
                                'scientific_verdict': '', 'gap': 'Original PDF and relevant SI not locally inspected',
                                'primary_quote_sha256': hashlib.sha256(r['primary_quote'].encode()).hexdigest()})
            continue
        try:
            doc = pymupdf.open(path)
            pages = [norm(page.get_text()) for page in doc]
            pdfhash = sha(path)
            for r in group:
                q = norm(r['primary_quote'])
                exact = [i + 1 for i, p in enumerate(pages) if q and q in p]
                # The stored quote can have OCR punctuation or be truncated. This is
                # only a locator, not a substitute for reading text or figures.
                lead = q[:min(90, len(q))]
                lead_hits = [i + 1 for i, p in enumerate(pages) if len(lead) >= 25 and lead in p]
                enzyme_hits = [i + 1 for i, p in enumerate(pages) if norm(r['enzyme']) in p]
                substrate_hits = [i + 1 for i, p in enumerate(pages) if norm(r['substrate']) in p]
                product_hits = [i + 1 for i, p in enumerate(pages) if norm(r['product']) in p]
                results.append({
                    'event_id': r['event_id'], 'pmid': pmid, 'enzyme': r['enzyme'],
                    'substrate': r['substrate'], 'product': r['product'],
                    'source_status': 'LOCAL_PDF_TEXT_EXTRACTED', 'pdf_path': str(path),
                    'pdf_sha256': pdfhash, 'pdf_page_count': len(pages),
                    'primary_quote_sha256': hashlib.sha256(r['primary_quote'].encode()).hexdigest(),
                    'exact_quote_pages': exact, 'quote_lead_pages': lead_hits,
                    'enzyme_pages': enzyme_hits, 'substrate_pages': substrate_hits,
                    'product_pages': product_hits, 'reported_primary_page': r['primary_page'],
                    'scientific_verdict': '',
                    'gap': 'Source-location preflight only; experiment, identity, polarity, figure and SI require scientific adjudication',
                })
            doc.close()
        except Exception as exc:
            paper_errors.append({'pmid': pmid, 'pdf_path': str(path), 'error': repr(exc)})
            for r in group:
                results.append({'event_id': r['event_id'], 'pmid': pmid,
                                'source_status': 'PDF_READ_ERROR', 'scientific_verdict': '',
                                'gap': repr(exc), 'primary_quote_sha256': hashlib.sha256(r['primary_quote'].encode()).hexdigest()})
    assert len(results) == len({r['event_id'] for r in results}) == 1705
    with (OUT / 'P1_REMAINING1705_SOURCE_PREFLIGHT.jsonl').open('w', encoding='utf-8') as f:
        for r in results:
            f.write(json.dumps(r, ensure_ascii=False) + '\n')
    (OUT / 'P1_LOCAL_MISSING_PDF_DOI.json').write_text(json.dumps(missing, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    summary = {'remaining_events': len(results), 'remaining_pmids': len(by_pmid),
               'source_status_counts': dict(Counter(r['source_status'] for r in results)),
               'exact_quote_hits': sum(bool(r.get('exact_quote_pages')) for r in results),
               'quote_lead_hits': sum(bool(r.get('quote_lead_pages')) for r in results),
               'missing_papers': len(missing), 'paper_read_errors': paper_errors,
               'scientific_verdicts_assigned_by_preflight': 0,
               'master_sha256': sha(MASTER)}
    (OUT / 'P1_REMAINING1705_PREFLIGHT_SUMMARY.json').write_text(json.dumps(summary, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == '__main__':
    main()
