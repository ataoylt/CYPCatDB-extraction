#!/usr/bin/env python3
"""Post-extraction check: Claim text must be a contiguous substring of the source.

Usage:
  python scripts/validate_claim_quotes.py --csv path.csv --text-col supporting_sentence
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from claim_extract import contiguous_in_source, isolate_body_regions  # noqa: E402
from span_resolver import resolve_md_path  # noqa: E402


def _pmid(row: dict) -> str:
    lit = (row.get("文献ID") or "").strip()
    if "PMID:" in lit.upper():
        return lit.split(";")[0].split(":", 1)[-1].strip()
    sf = (row.get("source_file") or row.get("pdf") or "").strip()
    if sf.lower().endswith(".pdf") and Path(sf).stem.isdigit():
        return Path(sf).stem
    return (row.get("PubMed_ID") or "").strip()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", type=Path, required=True)
    ap.add_argument(
        "--text-col",
        default="supporting_sentence",
        help="column holding the Claim quote (fallback: evidence_span, claim段原文)",
    )
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    with args.csv.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
        fields = list(rows[0].keys()) if rows else []
    for col in ("claim_verbatim_ok", "claim_confidence"):
        if col not in fields:
            fields.append(col)

    n_ok = n_low = n_empty = 0
    for row in rows:
        claim = (
            (row.get(args.text_col) or "").strip()
            or (row.get("supporting_sentence") or "").strip()
            or (row.get("evidence_span") or "").strip()
            or (row.get("claim段原文") or "").strip()
        )
        if len(claim) < 20:
            row["claim_verbatim_ok"] = "0"
            row["claim_confidence"] = "empty"
            n_empty += 1
            continue
        md = resolve_md_path(
            REPO,
            str(row.get("source_file") or row.get("pdf") or row.get("PDF文件名") or ""),
            _pmid(row),
            row=row,
        )
        if md is None or not md.is_file():
            row["claim_verbatim_ok"] = "0"
            row["claim_confidence"] = "missing_source"
            n_low += 1
            continue
        text = md.read_text(encoding="utf-8", errors="ignore")
        body = isolate_body_regions(text)
        ok = contiguous_in_source(text, claim) or contiguous_in_source(body, claim)
        row["claim_verbatim_ok"] = "1" if ok else "0"
        row["claim_confidence"] = "ok" if ok else "low"
        if ok:
            n_ok += 1
        else:
            n_low += 1

    out = args.out or args.csv.with_name(args.csv.stem + "_claim_qc.csv")
    with out.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"ok={n_ok} low_confidence={n_low} empty={n_empty} → {out}")


if __name__ == "__main__":
    main()
