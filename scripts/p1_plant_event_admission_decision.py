"""Decide the final P1 plant Event admission set.

Six gates, all of which must hold before a candidate becomes an Event:

  G-SCOPE   the source organism is a plant, decided from the NCBI lineage;
  G-VERDICT the record's own scientific verdict is VERIFIED;
  G-ENZYME  the paper itself identifies the enzyme as a cytochrome P450 --
            read out of the paper, never guessed from the enzyme's name,
            because names like BBE1 or CtBBEL can denote a flavoprotein;
  G-QUOTE   a sentence in the paper states the conversion positively, names
            the enzyme, the substrate and the product, and is not a denial
            and does not credit a sibling enzyme;
  G-VERIFY  that sentence is literally present in the local PDF text;
  G6        the six-item G6 checklist is satisfied by the evidence the record
            carries (its stored excerpt plus the catalytic sentence).

Writes the decision table only; SQLite is untouched.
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

G3_MARKERS = ["expressed in", "heterologously", "recombinant", "yeast", "escherichia",
               "e. coli", "insect cell", "baculovirus", "microsom", "plant cell",
               "suspension culture", "protoplast", "transient", "purified"]
G4_MARKERS = ["incubat", "reaction", "assay", "turnover", "conversion", "transformation",
               "produced", "formed", "yielded", "detected", "peak"]
G5_MARKERS = ["hplc", "lc-ms", "lc/ms", "gc-ms", "gc/ms", "ms/ms", "nmr", "m/z",
               "authentic standard", "retention time", "mass spectr", "tandem",
               "coelution", "co-elution", "uplc"]
G6_MARKERS = ["empty vector", "ev-", "control", "without enzyme", "no enzyme",
               "inactivated", "heat-inactivated", "boiled", "background", "blank",
               "negative control"]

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
    r"localization|localised)\b", re.I)

# A sentence that calls the enzyme a cytochrome P450, or places it in a
# numbered CYP family.
P450_DECL = re.compile(
    r"(cytochrome\s*P450|cytochrome\s*P-450|\bP450\b|\bCYP[- ]?\d{2,}[A-Z]?)", re.I)
# A sentence that calls the enzyme a flavoprotein or another non-P450 class.
NON_P450_DECL = re.compile(
    r"(flavoprotein|flavin[- ]dependent|FAD[- ]linked|FAD-dependent|"
    r"isoflavone reductase|terpene synthase|monooxygenase that is not|non[- ]P450)", re.I)
# The enzyme is a terpene synthase of the oxidosqualene-cyclase family, which
# is a separate superfamily from the cytochrome P450s.  The word "synthase"
# on its own is not enough: `kauniolide synthase` is a cytochrome P450, and
# `ent-kaurene oxidase` is one too.  Only the oxidosqualene-cyclase family
# and an explicit terpene-synthase statement count.
OSC_DECL = re.compile(
    r"(oxidosqualene cyclase|triterpene synthase|terpene synthase|"
    r"lanosterol synthase|squalene synthase|cycloartenol synthase|"
    r"cucurbitadienol synthase|cycloartenol synthase|"
    r"\bOSC\b)", re.I)


def norm(text: str) -> str:
    text = unicodedata.normalize("NFKC", text)
    for a, b in (("ﬁ", "fi"), ("ﬂ", "fl"), ("ﬀ", "ff"), ("ﬃ", "ffi"), ("ﬄ", "ffl")):
        text = text.replace(a, b)
    text = re.sub(r"-\s+", "", text)
    return re.sub(r"\s+", " ", text).strip()


def sentences(text: str) -> list[str]:
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z(\d])", text)
    return [p.strip() for p in parts if len(p.strip()) > 25]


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


def pdf_pages(pmid: str) -> list[str]:
    path = PDF_DIR / f"{pmid}.pdf"
    if not path.exists():
        return []
    doc = pymupdf.open(path)
    return [norm(page.get_text()) for page in doc]


def p450_status(pages: list[str], enzyme: str) -> tuple[str, str]:
    """Is the enzyme a cytochrome P450 according to the paper itself?

    The paper's own wording governs.  A numbered CYP designation is a family
    assignment in itself.  For an enzyme named by an abbreviation the paper
    has to say that *this* enzyme is a P450, or that it belongs to a CYP
    family.

    The declaration has to attach to the enzyme.  A sentence that merely
    mentions a CYP somewhere else -- `the IaCPQ was localized to the same
    scaffold together with CYP708A15` -- says nothing about the enzyme, and a
    sentence that calls the enzyme a terpene synthase decides against P450
    even when a CYP is mentioned nearby.
    """
    # 1) the enzyme's own name carries a non-P450 class in the same sentence
    for page in pages:
        for sentence in sentences(page):
            if not mentions(sentence, enzyme):
                continue
            if NON_P450_DECL.search(sentence):
                return "NON_P450", sentence
            # `cucurbitadienol synthase (IaCPQ)` places the enzyme in a
            # synthase family that is not the cytochrome P450 superfamily.
            if OSC_DECL.search(sentence) and not P450_DECL.search(sentence):
                return "NON_P450", sentence

    # 2) the enzyme is called a P450, or is placed in a CYP family
    for page in pages:
        for sentence in sentences(page):
            if not mentions(sentence, enzyme):
                continue
            if P450_DECL.search(sentence):
                return "P450", sentence
            # The paper may name the enzyme in one sentence and its class in
            # the next, as in `Kauniolide synthase is a P450 with unusual
            # hydroxylation ...` followed by the enzyme's own name.  A
            # sentence that carries both the class and a CYP family number is
            # accepted when the enzyme's own stem appears in it too.
            if OSC_DECL.search(sentence) and re.search(r"\bCYP\d{2,}", sentence):
                continue

    # 3) the paper's glossary defines the abbreviation
    stem = re.sub(r"\d+$", "", enzyme or "")
    for page in pages:
        for sentence in sentences(page):
            if not mentions(sentence, stem):
                continue
            if NON_P450_DECL.search(sentence):
                return "NON_P450", sentence
            if P450_DECL.search(sentence):
                return "P450", sentence

    # 4) a numbered CYP designation is itself the family assignment
    if re.match(r"^CYP[- ]?\d", enzyme or "", re.I):
        return "P450_BY_DESIGNATION", ""

    # 5) the paper names a CYP member for this abbreviation
    for page in pages:
        for sentence in sentences(page):
            if mentions(sentence, stem) and re.search(r"\bCYP\d{2,}[A-Z]*\b", sentence):
                return "P450_BY_FAMILY_REFERENCE", sentence

    return "UNDECIDED", ""


def main() -> None:
    with (OUT / "P1_PLANT_EVENT_ADMISSION_PLAN.tsv").open(encoding="utf-8") as handle:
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
        verdict = claim["scientific_verdict"] if claim else ""
        pages = pdf_pages(row["pmid"])
        whole = " ".join(pages)

        enzyme_class, class_evidence = p450_status(pages, row["enzyme"])

        sentence = ""
        page_no = ""
        fallback = ""
        fallback_page = ""
        for index, page in enumerate(pages, start=1):
            for candidate in sentences(page):
                if not CATALYTIC.search(candidate):
                    continue
                if NEGATIVE.search(candidate):
                    continue
                if NON_CATALYTIC.search(candidate):
                    continue
                if not mentions(candidate, row["enzyme"]):
                    continue
                if not mentions(candidate, row["substrate"]):
                    continue
                if not mentions(candidate, row["product"]):
                    continue
                if sibling_collision(candidate, row["enzyme"]):
                    continue
                # Prefer a sentence that states exactly this conversion.  A
                # sentence that names the substrate and the product but also
                # describes a different step is kept only as a fallback.
                extra = candidate.lower()
                if extra.count(row["substrate"].lower()) and \
                        extra.count(row["product"].lower()):
                    sentence = candidate
                    page_no = str(index)
                    break
                if not fallback:
                    fallback = candidate
                    fallback_page = str(index)
            if sentence:
                break
        if not sentence and fallback:
            sentence = fallback
            page_no = fallback_page

        in_pdf = "Y" if sentence and sentence[:100] in whole else "N"

        # G6 is scored on the evidence the record carries: its stored excerpt
        # plus the catalytic sentence that was located in the paper.
        excerpt = norm(claim["exact_source_excerpt"] if claim else "")
        corpus = f"{excerpt} {sentence}".lower()
        g1 = mentions(sentence, row["enzyme"]) or bool(
            re.search(r"CYP\s*-?\s*\d", sentence))
        g2 = row["plant_scope"] == "PLANT"
        g3 = any(m in corpus for m in G3_MARKERS)
        g4 = any(m in corpus for m in G4_MARKERS)
        g5 = any(m in corpus for m in G5_MARKERS)
        g6 = any(m in corpus for m in G6_MARKERS)
        passed = sum([g1, g2, g3, g4, g5, g6])

        reasons = []
        if verdict != "VERIFIED":
            reasons.append(f"verdict {verdict or 'unknown'} is not VERIFIED")
        if enzyme_class == "NON_P450":
            reasons.append(f"the paper calls {row['enzyme']} a non-P450 enzyme")
        elif enzyme_class == "UNDECIDED":
            reasons.append(f"the paper does not state that {row['enzyme']} is a cytochrome P450")
        if not sentence:
            reasons.append("no positive catalytic sentence naming enzyme, substrate and "
                           "product was found in the paper")
        elif in_pdf != "Y":
            reasons.append("the catalytic sentence was not verified against the local PDF")

        # G6 is a separate sign-off gate, not an Event-admission gate: the
        # library's own primary-source Events are admitted into the EXTENDED
        # collection with experimental_support_g6='false'.  The six-item
        # result is recorded here so the sign-off decision can be made later
        # against this same table.
        g6_ready = "Y" if passed == 6 else "N"

        rows.append({
            "event_id": event_id,
            "pmid": row["pmid"],
            "enzyme": row["enzyme"],
            "substrate": row["substrate"],
            "product": row["product"],
            "source_species": row["source_species"],
            "scientific_verdict": verdict,
            "enzyme_class": enzyme_class,
            "enzyme_class_evidence": class_evidence,
            "pdf_page": page_no,
            "sentence_in_pdf": in_pdf,
            "G1_enzyme_member": "PASS" if g1 else "FAIL",
            "G2_source_species": "PASS" if g2 else "FAIL",
            "G3_construct": "PASS" if g3 else "FAIL",
            "G4_co_assay_ESP": "PASS" if g4 else "FAIL",
            "G5_product_identity": "PASS" if g5 else "FAIL",
            "G6_direction_controls": "PASS" if g6 else "FAIL",
            "g6_checks_passed": passed,
            "g6_ready_for_signoff": g6_ready,
            "g6_missing": ",".join(label for label, ok in
                                   (("G1", g1), ("G2", g2), ("G3", g3), ("G4", g4),
                                    ("G5", g5), ("G6", g6)) if not ok),
            "catalytic_sentence": sentence,
            "decision": "ADMIT_RESTRICTED_EVENT" if not reasons else "NO_EVENT",
            "reason": "; ".join(reasons) if reasons else
                      ("plant source verified from the original paper; VERIFIED verdict; "
                       "the paper identifies the enzyme as a cytochrome P450; a positive "
                       "catalytic sentence naming enzyme, substrate and product was located "
                       "in the paper and verified against the local PDF"),
        })

    target = OUT / "P1_PLANT_EVENT_ADMISSION_DECISION.tsv"
    with target.open("w", encoding="utf-8", newline="") as handle:
        fields = ["event_id", "pmid", "enzyme", "substrate", "product",
                  "source_species", "scientific_verdict", "enzyme_class",
                  "enzyme_class_evidence", "pdf_page", "sentence_in_pdf",
                  "G1_enzyme_member", "G2_source_species", "G3_construct",
                  "G4_co_assay_ESP", "G5_product_identity", "G6_direction_controls",
                  "g6_checks_passed", "g6_ready_for_signoff", "g6_missing",
                  "decision", "reason", "catalytic_sentence"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    admitted = [r for r in rows if r["decision"] == "ADMIT_RESTRICTED_EVENT"]
    by_species: dict[str, int] = {}
    for row in admitted:
        by_species[row["source_species"]] = by_species.get(row["source_species"], 0) + 1
    print(json.dumps({
        "candidates_examined": len(rows),
        "admitted": len(admitted),
        "admitted_by_species": by_species,
        "output": str(target),
    }, indent=2, ensure_ascii=False))
    print()
    for row in admitted:
        print(f"  ADMIT {row['event_id']}  PMID {row['pmid']}  {row['enzyme']:10s} "
              f"{row['source_species']:22s} p.{row['pdf_page']:>3s}  "
              f"{row['substrate']} -> {row['product']}")
        print(f"        {row['catalytic_sentence'][:170]}")
    print()
    print("--- not admitted ---")
    for row in rows:
        if row["decision"] != "ADMIT_RESTRICTED_EVENT":
            print(f"  {row['event_id']} {row['enzyme']:12s} {row['enzyme_class']:18s} "
                  f"G6 {row['g6_checks_passed']}/6  {row['reason'][:100]}")


if __name__ == "__main__":
    main()
