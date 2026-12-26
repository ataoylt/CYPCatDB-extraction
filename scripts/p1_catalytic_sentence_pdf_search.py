"""Find the catalytic sentence for a plant candidate in the paper itself.

The stored excerpt for these candidates is often a Methods or background
passage, while the catalytic statement sits at the page the record's
`source_location` names.  This script therefore searches the local PDF for a
sentence that ties the enzyme, the substrate and the product together and
states that a conversion happened.

Only a sentence that is literally present in the PDF is offered.  Nothing is
paraphrased, and a sentence that merely mentions the three names without
stating a conversion is rejected.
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

CATALYTIC = re.compile(
    r"\b(catalyz\w*|convert\w*|transform\w*|oxidiz\w*|hydroxylat\w*|"
    r"produ\w+|form\w*|yield\w*|synthesiz\w*|generat\w*|"
    r"metabolis\w*|biotransform\w*)\b", re.I)
NON_CATALYTIC = re.compile(
    r"\b(transcript\w*|expression profil\w*|FPKM|collinearity|phylogenetic|"
    r"RNA-seq|database quer\w+|were annotated|is a member of|belongs to)\b", re.I)


def norm(text: str) -> str:
    text = unicodedata.normalize("NFKC", text)
    for a, b in (("ﬁ", "fi"), ("ﬂ", "fl"), ("ﬀ", "ff"), ("ﬃ", "ffi"), ("ﬄ", "ffl")):
        text = text.replace(a, b)
    text = re.sub(r"-\s+", "", text)
    return re.sub(r"\s+", " ", text).strip()


def split_sentences(text: str) -> list[str]:
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z(\d])", text)
    return [p.strip() for p in parts if len(p.strip()) > 25]


def mentions(text: str, name: str) -> bool:
    """Is this name present, allowing for a shared gene-family root?

    `CYP726A20` and `CYP726A35` share the root `CYP726A` but are different
    enzymes, so the root alone is not accepted; the full name or an
    unambiguous prefix of it is required.
    """
    if not name:
        return False
    low = text.lower()
    target = name.lower()
    if target in low:
        return True
    core = re.sub(r"[^A-Za-z0-9]", "", name)
    flat = re.sub(r"[^A-Za-z0-9]", "", low)
    if core and len(core) >= 4 and core in flat:
        return True
    return False


def root_match(text: str, name: str) -> bool:
    """Does the text mention a different member of the same gene family?

    Used as a guard: a sentence that names only a sibling enzyme must not be
    taken as evidence for this enzyme.
    """
    if not name:
        return False
    match = re.match(r"^([A-Za-z]*?\d+)([A-Za-z]*)$", name)
    if not match:
        return False
    root = match.group(1)
    if len(root) < 4:
        return False
    siblings = set(re.findall(rf"\b{re.escape(root)}[A-Za-z]*\b", text))
    return bool(siblings - {name})


def pdf_pages(pmid: str) -> list[str]:
    path = PDF_DIR / f"{pmid}.pdf"
    if not path.exists():
        return []
    doc = pymupdf.open(path)
    return [norm(page.get_text()) for page in doc]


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
        pages = pdf_pages(row["pmid"])
        found = ""
        page_no = ""
        for index, page in enumerate(pages, start=1):
            for sentence in split_sentences(page):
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
                found = sentence
                page_no = str(index)
                break
            if found:
                break
        rows.append({
            "event_id": event_id,
            "pmid": row["pmid"],
            "enzyme": row["enzyme"],
            "substrate": row["substrate"],
            "product": row["product"],
            "source_species": row["source_species"],
            "found": "Y" if found else "N",
            "pdf_page": page_no,
            "sibling_only": "Y" if (found and root_match(found, row["enzyme"])) else "N",
            "catalytic_sentence": found,
        })

    target = OUT / "P1_PLANT_CATALYTIC_SENTENCES_PDF.tsv"
    with target.open("w", encoding="utf-8", newline="") as handle:
        fields = ["event_id", "pmid", "enzyme", "substrate", "product",
                  "source_species", "found", "pdf_page", "sibling_only",
                  "catalytic_sentence"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    found_rows = [r for r in rows if r["found"] == "Y"]
    print(json.dumps({
        "candidates_examined": len(rows),
        "catalytic_sentence_found": len(found_rows),
        "sibling_name_collision": sum(1 for r in found_rows if r["sibling_only"] == "Y"),
        "output": str(target),
    }, indent=2))
    print()
    for row in rows:
        mark = "OK " if row["found"] == "Y" else "-- "
        print(f"{mark}{row['event_id']}  {row['enzyme']:10s} p.{row['pdf_page']:>3s} "
              f"{row['substrate']} -> {row['product']}")
        if row["catalytic_sentence"]:
            print(f"      {row['catalytic_sentence'][:210]}")


if __name__ == "__main__":
    main()
