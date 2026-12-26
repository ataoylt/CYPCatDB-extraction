"""Extract the catalytic sentence from a stored excerpt.

The stored excerpt for these candidates is a broad passage that contains the
catalytic statement somewhere inside it, usually next to the figure legend or
the results sentence that names the enzyme, the substrate and the product.

This script finds the sentence that actually carries the conversion, so that
the admitted Event's claim quotes the catalytic statement rather than a
paragraph of background.  The sentence is copied from the excerpt, never
paraphrased, and it is re-checked against the local PDF afterwards.
"""
from __future__ import annotations

import csv
import json
import re
import sqlite3
import unicodedata
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
PDF_DIR = ROOT / "output/pdfs"

# A catalytic sentence states that a conversion happened, in either the
# present or the passive voice.
CATALYTIC = re.compile(
    r"\b(catalyz\w*|convert\w*|transform\w*|oxidiz\w*|hydroxylat\w*|"
    r"produ\w+|form\w*|yield\w*|synthesiz\w*|generat\w*)\b", re.I)
# Words that show the sentence is a method or statistics statement instead.
NON_CATALYTIC = re.compile(
    r"\b(transcript\w*|expression profil\w*|FPKM|collinearity|phylogenetic|"
    r"RNA-seq|database quer\w+|annotations? were annotated)\b", re.I)


def norm(text: str) -> str:
    text = unicodedata.normalize("NFKC", text)
    for a, b in (("ﬁ", "fi"), ("ﬂ", "fl"), ("ﬀ", "ff"), ("ﬃ", "ffi"), ("ﬄ", "ffl")):
        text = text.replace(a, b)
    text = re.sub(r"-\s+", "", text)
    return re.sub(r"\s+", " ", text).strip()


def sentences(text: str) -> list[str]:
    """Split a passage into sentences, keeping the ones that are whole."""
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z(\d])", text)
    return [p.strip() for p in parts if len(p.strip()) > 20]


def mentions(text: str, name: str) -> bool:
    if not name:
        return False
    if name.lower() in text.lower():
        return True
    core = re.sub(r"[^A-Za-z0-9]", "", name)
    flat = re.sub(r"[^A-Za-z0-9]", "", text.lower())
    return bool(core) and len(core) >= 4 and core.lower() in flat


def pdf_text(pmid: str) -> str:
    path = PDF_DIR / f"{pmid}.pdf"
    if not path.exists():
        return ""
    doc = pymupdf.open(path)
    return norm("".join(page.get_text() for page in doc))


def main() -> None:
    plan_path = OUT / "P1_PLANT_EVENT_ADMISSION_PLAN.tsv"
    with plan_path.open(encoding="utf-8") as handle:
        plan = {r["event_id"]: r for r in csv.DictReader(handle, delimiter="\t")}

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    claims = {r["candidate_event_id"]: dict(r)
              for r in conn.execute("SELECT * FROM p1_candidate_claim")}

    rows = []
    for event_id, row in sorted(plan.items()):
        if row["plant_scope"] != "PLANT":
            continue
        if row["disposition"] != "TAXONOMY_OR_IDENTITY_PENDING":
            continue
        claim = claims.get(event_id)
        if not claim or claim["scientific_verdict"] != "VERIFIED":
            continue
        excerpt = norm(claim["exact_source_excerpt"] or "")
        best = None
        for sentence in sentences(excerpt):
            if not CATALYTIC.search(sentence):
                continue
            if NON_CATALYTIC.search(sentence):
                continue
            if not mentions(sentence, row["enzyme"]):
                continue
            if not mentions(sentence, row["substrate"]):
                continue
            if not mentions(sentence, row["product"]):
                continue
            best = sentence
            break
        rows.append({
            "event_id": event_id,
            "pmid": row["pmid"],
            "enzyme": row["enzyme"],
            "substrate": row["substrate"],
            "product": row["product"],
            "source_species": row["source_species"],
            "catalytic_sentence": best or "",
            "found": "Y" if best else "N",
        })

    # Verify each extracted sentence against the local PDF.
    cache: dict[str, str] = {}
    for row in rows:
        if not row["catalytic_sentence"]:
            continue
        pmid = row["pmid"]
        if pmid not in cache:
            cache[pmid] = pdf_text(pmid)
        probe = row["catalytic_sentence"][:100]
        row["in_pdf"] = "Y" if probe and probe in cache[pmid] else "N"

    target = OUT / "P1_PLANT_CATALYTIC_SENTENCES.tsv"
    with target.open("w", encoding="utf-8", newline="") as handle:
        fields = ["event_id", "pmid", "enzyme", "substrate", "product",
                  "source_species", "found", "in_pdf", "catalytic_sentence"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    found = [r for r in rows if r["found"] == "Y"]
    verified = [r for r in found if r["in_pdf"] == "Y"]
    print(json.dumps({
        "candidates_examined": len(rows),
        "catalytic_sentence_found": len(found),
        "found_and_in_pdf": len(verified),
        "output": str(target),
    }, indent=2))
    print()
    for row in rows:
        mark = "OK " if row["found"] == "Y" and row["in_pdf"] == "Y" else "-- "
        print(f"{mark}{row['event_id']}  {row['enzyme']:10s} {row['pmid']}  "
              f"{row['substrate']} -> {row['product']}")
        if row["catalytic_sentence"]:
            print(f"      {row['catalytic_sentence'][:190]}")


if __name__ == "__main__":
    main()
