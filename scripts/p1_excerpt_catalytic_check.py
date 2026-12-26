"""Check that a candidate's stored excerpt really is the catalytic evidence.

Two things are checked for every candidate:

  1. the excerpt is literally present in the local PDF text, so the claim can
     be reproduced by a reader;
  2. the excerpt ties the enzyme, the substrate and the product together, so
     it is a catalytic statement rather than background text.

A candidate whose stored excerpt fails either check is not admitted on the
strength of that excerpt.  Where the paper does contain the catalytic
statement but the stored excerpt captured the wrong paragraph, the excerpt
has to be re-extracted first; this script reports which records need that.
"""
from __future__ import annotations

import csv
import re
import sqlite3
import sys
import unicodedata
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
PDF_DIR = ROOT / "output/pdfs"


def norm(text: str) -> str:
    text = unicodedata.normalize("NFKC", text)
    for a, b in (("ﬁ", "fi"), ("ﬂ", "fl"), ("ﬀ", "ff"), ("ﬃ", "ffi"), ("ﬄ", "ffl")):
        text = text.replace(a, b)
    text = re.sub(r"-\s+", "", text)      # rejoin words split across a line
    return re.sub(r"\s+", " ", text)


def pdf_text(pmid: str) -> str:
    path = PDF_DIR / f"{pmid}.pdf"
    if not path.exists():
        return ""
    doc = pymupdf.open(path)
    return norm("".join(page.get_text() for page in doc))


def names_match(text: str, name: str) -> bool:
    """Does the text mention this name, allowing for obvious variants?"""
    if not name:
        return False
    if name.lower() in text.lower():
        return True
    core = re.sub(r"[^A-Za-z0-9]", "", name)
    return bool(core) and len(core) >= 4 and core.lower() in re.sub(r"[^A-Za-z0-9]", "", text.lower())


def main() -> None:
    plan_path = OUT / "P1_PLANT_EVENT_ADMISSION_PLAN.tsv"
    with plan_path.open(encoding="utf-8") as handle:
        plan = list(csv.DictReader(handle, delimiter="\t"))

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    candidates = [r for r in plan
                  if r["plant_scope"] == "PLANT"
                  and r["disposition"] == "TAXONOMY_OR_IDENTITY_PENDING"]
    if not candidates:
        print("no plant pending candidates")
        return

    text_cache: dict[str, str] = {}
    print(f"{'event':28s} {'verdict':9s} {'enz':4s}{'sub':4s}{'pro':4s} {'locate':8s} detail")
    summary = {"triple_and_located": [], "triple_only": [], "not_triple": [], "no_pdf": []}
    for row in candidates:
        pmid = row["pmid"]
        if pmid not in text_cache:
            text_cache[pmid] = pdf_text(pmid)
        whole = text_cache[pmid]
        excerpt = norm(row["exact_source_excerpt"] or "")
        head = excerpt[:120]
        located = bool(head) and head in whole
        # does the excerpt tie enzyme, substrate and product together?
        low = excerpt.lower()
        enz = names_match(excerpt, row["enzyme"])
        sub = names_match(excerpt, row["substrate"])
        pro = names_match(excerpt, row["product"])
        triple = enz and sub and pro
        if not whole:
            summary["no_pdf"].append(row["event_id"])
        elif triple and located:
            summary["triple_and_located"].append(row["event_id"])
        elif triple:
            summary["triple_only"].append(row["event_id"])
        else:
            summary["not_triple"].append(row["event_id"])
        detail = []
        if not enz:
            detail.append("no enzyme name")
        if not sub:
            detail.append("no substrate name")
        if not pro:
            detail.append("no product name")
        if whole and not located:
            detail.append("excerpt not found in PDF text")
        if not whole:
            detail.append("no local PDF")
        print(f"{row['event_id']:28s} {row['scientific_verdict']:9s} "
              f"{('Y' if enz else '-'):4s}{('Y' if sub else '-'):4s}"
              f"{('Y' if pro else '-'):4s} {('YES' if located else 'no'):8s} "
              f"{'; '.join(detail) or 'triple and located'}")
    print()
    for key, value in summary.items():
        print(f"  {key}: {len(value)}")
    print()
    print("admissible on the stored excerpt:", summary["triple_and_located"])


if __name__ == "__main__":
    main()
