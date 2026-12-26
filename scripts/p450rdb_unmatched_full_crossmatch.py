"""Cross-link unmatched ZIP PDFs to *all* P450RDB reaction titles.

Candidates are bibliographic leads, never scientific decisions.
"""
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "work/p450rdb_newpdf_20261118"
RXN = Path("/Users/yangliantao/Desktop/p450rdb/1. Reactions.csv")
STOP = {"with", "from", "that", "this", "their", "into", "the", "and", "for", "of", "cytochrome", "p450"}


def tokens(value):
    return {w.lower() for w in re.findall(r"[A-Za-z]{4,}", value) if w.lower() not in STOP}


def main():
    manifest = json.loads((BASE / "PDF_MATCH_MANIFEST.json").read_text())["files"]
    with RXN.open(encoding="latin-1", newline="") as handle:
        rxns = list(csv.DictReader(handle))
    by_title = defaultdict(list)
    for row_number, row in enumerate(rxns, 1):
        title = row["Title"].strip()
        if title and title != "/":
            by_title[title].append((row_number, row))
    out = []
    for pdf in manifest:
        if pdf["match_status"] != "UNMATCHED":
            continue
        with pymupdf.open(pdf["pdf_path"]) as doc:
            first = doc[0].get_text().lower() if len(doc) else ""
        ranked = []
        for title, linked in by_title.items():
            words = tokens(title)
            if len(words) < 4:
                continue
            score = sum(word in first for word in words) / len(words)
            if score >= 0.7:
                ranked.append((score, title, linked))
        ranked.sort(key=lambda x: (-x[0], -len(tokens(x[1])), x[1]))
        if ranked:
            score, title, linked = ranked[0]
            out.append({
                "zip_member": pdf["zip_member"],
                "pdf_path": pdf["pdf_path"],
                "pdf_sha256": pdf["sha256"],
                "best_title_score_first_page": round(score, 3),
                "p450rdb_title": title,
                "p450rdb_source_rows": ",".join(f"P450RDB:{n}" for n, _ in linked),
                "p450rdb_pmids": ",".join(sorted({r["PMID"] for _, r in linked if r["PMID"] not in {"", "/"}})),
                "p450rdb_dois": ",".join(sorted({r["DOI"] for _, r in linked if r["DOI"] not in {"", "/"}})),
                "status": "BIBLIOGRAPHIC_CANDIDATE_VERIFY_PDF_IDENTITY",
            })
    dest = BASE / "UNMATCHED_ZIP_VS_ALL_P450RDB_TITLE_CANDIDATES.tsv"
    with dest.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(out[0]) if out else ["zip_member"], delimiter="\t")
        writer.writeheader()
        writer.writerows(out)
    print(json.dumps({"unmatched_zip_pdfs": sum(x["match_status"] == "UNMATCHED" for x in manifest), "first_page_title_candidates_at_least_0_7": len(out), "at_least_0_9": sum(x["best_title_score_first_page"] >= .9 for x in out), "output": str(dest)}))


if __name__ == "__main__":
    main()
