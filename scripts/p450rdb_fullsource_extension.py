"""Add bibliography candidates from the entire P450RDB reaction table.

This creates a separate extension layer. It does not change the original ZIP
manifest, source rows, scientific decisions, or formal database.
"""
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import pymupdf

from p450rdb_newpdf_evidence import names, norm, sha_text

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "work/p450rdb_newpdf_20261118"
RXN = Path("/Users/yangliantao/Desktop/p450rdb/1. Reactions.csv")


def main():
    leads = list(csv.DictReader((BASE / "UNMATCHED_ZIP_VS_ALL_P450RDB_TITLE_CANDIDATES.tsv").open(), delimiter="\t"))
    leads.sort(key=lambda x: -float(x["best_title_score_first_page"]))
    with RXN.open(encoding="latin-1", newline="") as handle:
        rxns = list(csv.DictReader(handle))
    old_ids = {json.loads(line)["source_id"] for line in (BASE / "P450RDB_NEWPDF_SOURCE_EVIDENCE_CANDIDATES.jsonl").open()}
    records = []
    manifest = []
    corroborating_old_ids = []
    repeated_extension_ids = []
    seen_extension = set()
    for lead in leads:
        pdf = Path(lead["pdf_path"])
        assert hashlib.sha256(pdf.read_bytes()).hexdigest() == lead["pdf_sha256"]
        key = "PDF:" + lead["pdf_sha256"][:16]
        source_ids = [s for s in lead["p450rdb_source_rows"].split(",") if s]
        selected = source_ids
        corroborating_old_ids += [s for s in source_ids if s in old_ids]
        repeated_extension_ids += [s for s in source_ids if s in seen_extension]
        seen_extension.update(selected)
        match_basis = "TITLE_FIRST_PAGE_BIBLIOGRAPHIC_CANDIDATE_REQUIRES_REVIEW"
        manifest.append({
            "zip_member": lead["zip_member"], "pdf_path": str(pdf),
            "sha256": lead["pdf_sha256"], "match_status": "UNIQUE",
            "matched_missing_keys": {key: match_basis},
            "bibliographic_title": lead["p450rdb_title"],
            "title_token_score_first_page": lead["best_title_score_first_page"],
            "source_ids": selected,
        })
        with pymupdf.open(pdf) as doc:
            blocks = [(pno, block[4].strip(), norm(block[4]))
                      for pno, page in enumerate(doc, 1) for block in page.get_text("blocks")
                      if block[4].strip()]
        for sid in selected:
            index = int(sid.split(":")[1])
            row = rxns[index - 1]
            enzymes = list(dict.fromkeys(x.strip() for x in (row["Symbol"], row["Name"]) if x.strip() not in {"", "/"}))
            substrates = names(row, "Substrate")
            products = names(row, "Product")
            found = []
            for page, text, flat in blocks:
                hits = {
                    "enzyme": [x for x in enzymes if len(norm(x)) >= 3 and norm(x) in flat],
                    "substrate": [x for x in substrates if len(norm(x)) >= 5 and norm(x) in flat],
                    "product": [x for x in products if len(norm(x)) >= 5 and norm(x) in flat],
                }
                score = 4 * bool(hits["enzyme"]) + 2 * bool(hits["substrate"]) + 2 * bool(hits["product"])
                if score:
                    found.append({"page": page, "score": score, "field_hits": hits,
                                  "verbatim_pdf_block": text, "block_sha256": sha_text(text)})
            found.sort(key=lambda x: (-x["score"], x["page"]))
            records.append({
                "document_key": key, "pmid": row["PMID"].strip().replace("/", ""),
                "doi": row["DOI"].strip().replace("/", ""), "source_id": sid,
                "bibliographic_title": lead["p450rdb_title"],
                "enzyme_names": enzymes, "substrates": substrates, "products": products,
                "pdf_path": str(pdf), "pdf_sha256": lead["pdf_sha256"],
                "match_basis": match_basis, "candidate_blocks": found[:5],
                "source_locator_status": "FIELDS_IN_PDF_BLOCKS" if any(x["score"] >= 8 for x in found)
                else "PARTIAL_FIELD_MATCH" if found else "NO_FIELD_MATCH",
                "scientific_verdict": "", "formal_admission": "N",
                "limitation": "PDF identity requires bibliographic confirmation; text blocks are search aids, not scientific verdicts.",
            })
    assert len({(r["document_key"], r["source_id"]) for r in records}) == len(records)
    (BASE / "FULL_SOURCE_EXTENSION_MANIFEST.json").write_text(json.dumps({
        "source": "P450RDB_FULL_REACTIONS_TITLE_FIRST_PAGE_MATCH",
        "papers": manifest, "corroborating_existing_source_ids": sorted(set(corroborating_old_ids)),
        "repeated_extension_source_ids": sorted(set(repeated_extension_ids)),
    }, ensure_ascii=False, indent=2) + "\n")
    (BASE / "FULL_SOURCE_EXTENSION_EVIDENCE_CANDIDATES.jsonl").write_text(
        "".join(json.dumps(r, ensure_ascii=False) + "\n" for r in records))
    print(json.dumps({"papers": len(manifest), "new_source_rows": len(records),
                      "corroborating_old_source_ids": sorted(set(corroborating_old_ids)),
                      "repeated_extension_source_ids": sorted(set(repeated_extension_ids)),
                      "locator_status": dict(Counter(r["source_locator_status"] for r in records))}, ensure_ascii=False))


if __name__ == "__main__":
    main()
