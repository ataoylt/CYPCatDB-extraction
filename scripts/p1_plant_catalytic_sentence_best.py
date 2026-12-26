"""Score the catalytic sentences for each plant candidate and pick the best.

Several candidates have more than one sentence in the paper that names the
enzyme, the substrate and the product.  Not all of them state the
conversion: some describe the assay, some name a different step, some are
fragments of a longer sentence.

This script collects every qualifying sentence, scores it, and keeps the
best one per candidate.  A sentence is only ever used if it is literally
present in the local PDF, and the same sentence is checked against the
paper's own product-identification wording so that a product confirmed by
NMR or MS is preferred over one that is merely named.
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
NEGATIVE = re.compile(
    r"\b(neither|nor|did not|does not|do not|cannot|unable to|failed to|"
    r"was not|were not|not able|not of|not detected|rather than)\b", re.I)
NON_CATALYTIC = re.compile(
    r"\b(transcript\w*|expression profil\w*|FPKM|collinearity|phylogenetic|"
    r"RNA-seq|database quer\w+|were annotated|is a member of|belongs to|"
    r"localization|localised|in silico|docking|model structure|"
    r"protein structure model)\b", re.I)
# The paper states the product was chemically identified.
PRODUCT_ID = re.compile(
    r"(NMR|LC[- ]?MS|GC[- ]?MS|HPLC|UPLC|mass spectr\w*|m/z|"
    r"retention time|co[- ]elution|co[- ]injection|authentic standard)", re.I)
# A fragment: it does not start like a sentence, or it starts in the middle of
# a figure label such as "2B), which demonstrates ...".
FRAGMENT = re.compile(r"^[^A-Z(]")
FRAGMENT_MID = re.compile(r"^\d+[A-Za-z]\)")
# The paper names a control or a comparison that rules out alternatives.
CONTROL = re.compile(
    r"(empty vector|control|without enzyme|no enzyme|inactivated|"
    r"heat[- ]inactivated|boiled|background|blank|negative control)", re.I)
CONSTRUCT = re.compile(
    r"(expressed in|heterologously|recombinant|yeast|Escherichia|E\. coli|"
    r"Sf9|insect cell|baculovirus|microsom|purified|transiently coexpressed)", re.I)


def norm(text: str) -> str:
    text = unicodedata.normalize("NFKC", text)
    for a, b in (("ﬁ", "fi"), ("ﬂ", "fl"), ("ﬀ", "ff"), ("ﬃ", "ffi"), ("ﬄ", "ffl")):
        text = text.replace(a, b)
    text = re.sub(r"-\s+", "", text)
    return re.sub(r"\s+", " ", text).strip()


def sentences(text: str) -> list[str]:
    """Split into sentences, without breaking at abbreviations.

    `Fig.`, `et al.`, `i.e.`, `vs.` and numbered references such as `(8,
    Fig. 3)` must not end a sentence, otherwise the catalytic statement gets
    cut in half.
    """
    protected = text
    for pattern in (r"\bFig\.", r"\bFigs\.", r"\bet al\.", r"\bi\.e\.", r"\be\.g\.",
                    r"\bvs\.", r"\bref\.", r"\bapprox\.", r"\bDr\.", r"\bProf\.",
                    r"\bNo\.", r"\bp\s?=\s?0\.\d+"):
        protected = re.sub(pattern, lambda m: m.group(0).replace(".", "\x00"),
                           protected)
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z(\d])", protected)
    out = []
    for part in parts:
        part = part.replace("\x00", ".").strip()
        if len(part) > 25:
            out.append(part)
    return out


def mentions(text: str, name: str) -> bool:
    if not name:
        return False
    low = text.lower()
    if name.lower() in low:
        return True
    core = re.sub(r"[^A-Za-z0-9]", "", name)
    flat = re.sub(r"[^A-Za-z0-9]", "", low)
    return bool(core) and len(core) >= 4 and core in flat


def sibling_collision(sentence: str, name: str) -> bool:
    match = re.match(r"^([A-Za-z]*?\d+)([A-Za-z]*)$", name or "")
    if not match:
        return False
    root = match.group(1)
    if len(root) < 4:
        return False
    siblings = set(re.findall(rf"\b{re.escape(root)}[A-Za-z]*\b", sentence))
    return bool(siblings - {name})


def aliases(enzyme: str, pages: list[str]) -> list[str]:
    """Other names the paper gives this enzyme, and only those.

    A paper often introduces a gene under one designation and later gives it
    a common name: `Tp8879` is renamed `TpKLS`.  A sentence that uses the
    gene designation is still evidence for the enzyme, but only when the
    paper itself states the link, as in `Tp8879 (TpKLS)` or
    `called Tp8879 kauniolide synthase (TpKLS)`.

    Nothing else is accepted.  An alias that is merely mentioned somewhere in
    the same paper would let a sentence about a different enzyme be taken as
    evidence for this one.
    """
    found = {enzyme}
    for page in pages:
        # `Name (enzyme)` -- the parenthetical form
        for match in re.finditer(r"\(([^()]{0,40})\)", page):
            inside = match.group(1).strip()
            if inside == enzyme:
                continue
        # `called X <words> (enzyme)` and `X (enzyme)`
        for match in re.finditer(
                r"([A-Za-z]{1,4}\d{2,})\s*\(\s*" + re.escape(enzyme) + r"\s*\)", page):
            found.add(match.group(1))
        for match in re.finditer(
                r"called\s+([A-Za-z]{1,4}\d{2,})\b[^.]{0,60}?\(\s*"
                + re.escape(enzyme) + r"\s*\)", page):
            found.add(match.group(1))
    return sorted(found)


def score(sentence: str, enzyme: str, substrate: str, product: str) -> int:
    """How good is this sentence as the catalytic evidence for the record?"""
    points = 0
    low = sentence.lower()
    if PRODUCT_ID.search(sentence):
        points += 4          # the product was chemically identified
    if CONTROL.search(sentence):
        points += 3          # a control rules out alternatives
    if CONSTRUCT.search(sentence):
        points += 2          # the expression system is stated
    if not FRAGMENT.match(sentence):
        points += 2          # a complete sentence
    # The enzyme should sit close to the conversion statement.
    verb = CATALYTIC.search(sentence)
    if verb:
        distance = abs(verb.start() - low.find(enzyme.lower()))
        if distance <= 120:
            points += 3
        elif distance <= 300:
            points += 1
    if low.count(substrate.lower()) and low.count(product.lower()):
        points += 2
    # A sentence that names only this enzyme is better than one that lists
    # several members of the family.
    if len(re.findall(r"\b[A-Za-z]{1,4}\d{1,3}[A-Za-z]*\b", sentence)) <= 3:
        points += 1
    return points


def main() -> None:
    with (OUT / "P1_PLANT_EVENT_ADMISSION_DECISION.tsv").open(encoding="utf-8") as handle:
        decision = {r["event_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    admitted = [r for r in decision.values() if r["decision"] == "ADMIT_RESTRICTED_EVENT"]

    cache: dict[str, list[str]] = {}
    rows = []
    for row in admitted:
        pmid = row["pmid"]
        if pmid not in cache:
            path = PDF_DIR / f"{pmid}.pdf"
            doc = pymupdf.open(path)
            cache[pmid] = [norm(p.get_text()) for p in doc]
        pages = cache[pmid]
        whole = " ".join(pages)

        scored = []
        names = aliases(row["enzyme"], pages)
        for index, page in enumerate(pages, start=1):
            for sentence in sentences(page):
                if not CATALYTIC.search(sentence):
                    continue
                if NEGATIVE.search(sentence):
                    continue
                if NON_CATALYTIC.search(sentence):
                    continue
                if FRAGMENT_MID.match(sentence):
                    continue
                if not any(mentions(sentence, n) for n in names):
                    continue
                if not mentions(sentence, row["substrate"]):
                    continue
                if not mentions(sentence, row["product"]):
                    continue
                if sibling_collision(sentence, row["enzyme"]):
                    continue
                if sentence[:100] not in whole:
                    continue
                scored.append((score(sentence, row["enzyme"], row["substrate"],
                                     row["product"]), index, sentence))
        scored.sort(key=lambda item: -item[0])
        best = scored[0] if scored else None
        rows.append({
            "event_id": row["event_id"],
            "pmid": pmid,
            "enzyme": row["enzyme"],
            "substrate": row["substrate"],
            "product": row["product"],
            "source_species": row["source_species"],
            "candidates": len(scored),
            "best_score": best[0] if best else 0,
            "pdf_page": str(best[1]) if best else "",
            "catalytic_sentence": best[2] if best else "",
            "alternatives": " || ".join(s[2] for s in scored[1:4]),
        })

    target = OUT / "P1_PLANT_CATALYTIC_SENTENCE_BEST.tsv"
    with target.open("w", encoding="utf-8", newline="") as handle:
        fields = ["event_id", "pmid", "enzyme", "substrate", "product",
                  "source_species", "candidates", "best_score", "pdf_page",
                  "catalytic_sentence", "alternatives"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(json.dumps({"admitted": len(rows),
                      "with_sentence": sum(1 for r in rows if r["catalytic_sentence"]),
                      "output": str(target)}, indent=2))
    print()
    for row in rows:
        print(f"== {row['event_id']} {row['enzyme']} ({row['candidates']} candidate "
              f"sentences, best {row['best_score']}) p.{row['pdf_page']}")
        print(f"   {row['catalytic_sentence'][:300]}")


if __name__ == "__main__":
    main()
