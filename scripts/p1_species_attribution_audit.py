"""Audit the primary-source species attribution for organism-source confusion.

A paper can name an organism without that organism owning the enzyme.  The
commonest confusion is a human CYP isoform assayed against a plant extract:
the plant supplies the substrate, the human supplies the enzyme.  The
resolver's title rule would attach the plant, which is wrong.

This script looks for that shape and reports every affected row so it can be
corrected by hand rather than by rule.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
RESOLUTION = OUT / "P1_PRIMARY_SOURCE_SPECIES_RESOLUTION.tsv"
LIT = ROOT / "output/literature_from_pdf"

# Vertebrate / human enzyme identifiers.  A bacterial or fungal CYP is
# numbered as CYP51, CYP105, CYP5035 and so on; these are the codes that
# name a vertebrate enzyme.
VERTEBRATE_CYP = re.compile(
    r"^CYP(?:1A2|1B1|2A6|2B6|2C8|2C9|2C19|2D6|2E1|2J2|3A4|3A5|3A7|3A43|4F12|"
    r"17A1|19A1|20A1|24A1|27A1|29A1|46A1)\b")
# Non-CYP vertebrate enzymes that a plant-extract paper would assay.
VERTEBRATE_OTHER = re.compile(
    r"^(?:HIF-?1|P-gp|ABCB1|BCRP|ABCG2|MAO[AB]|COMT|UGT[0-9]|SULT[0-9]|"
    r"ALDH[0-9]|CBR[0-9]|FMO[0-9]|NAT[0-9])$", re.I)

# Organisms that are used in this literature as the substrate/extract source
# rather than as the enzyme's own organism.
EXTRACT_SOURCE = {
    "Withania somnifera", "Paeonia lactiflora", "Centella asiatica",
    "Panax ginseng", "Glycyrrhiza glabra", "Camellia sinensis",
    "Curcuma longa", "Zingiber officinale", "Artemisia annua",
    "Silybum marianum", "Hypericum perforatum", "Ginkgo biloba",
    "Rheum palmatum", "Scutellaria baicalensis", "Coptis chinensis",
    "Uncaria tomentosa", "Tripterygium wilfordii",
}

# Words that mark the sentence as describing an extract or a compound source
# rather than an enzyme's organism.
EXTRACT_CONTEXT = re.compile(
    r"extract|isolated from|obtained from|derived from|seeds of|leaves of|"
    r"root[s]? of|bark of|fruit[s]? of|purified from|sourced from|"
    r"supplement|ayush|ashwagandha|phytochemical|constituent", re.I)

# Words that mark the sentence as describing an expression host.
HOST_CONTEXT = re.compile(
    r"expressed in|cloned in|host (?:cell|organism|system)|"
    r"recombinant (?:enzyme|protein)|in vitro|microsome|prepar", re.I)


def load_rows() -> list[dict]:
    with RESOLUTION.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def paper_text(pmid: str) -> str:
    path = LIT / f"{pmid}.md"
    if not path.exists():
        return ""
    return path.read_text(encoding="utf-8", errors="replace")


def vertebrate_enzyme(name: str) -> bool:
    name = (name or "").strip()
    return bool(VERTEBRATE_CYP.match(name) or VERTEBRATE_OTHER.match(name))


def main() -> None:
    rows = load_rows()
    findings = []
    for row in rows:
        species = row["primary_source_species"]
        if not species:
            continue
        enzyme = row["enzyme"]
        excerpt = row["primary_source_evidence_excerpt"] or ""
        reasons = []

        if vertebrate_enzyme(enzyme) and species in EXTRACT_SOURCE:
            reasons.append("VERTEBRATE_ENZYME_PLANT_EXTRACT_SOURCE")

        if EXTRACT_CONTEXT.search(excerpt) and not row["primary_source_evidence_class"] in {
                "GENE_CLONING_SOURCE"}:
            reasons.append("EXTRACT_CONTEXT_IN_EXCERPT")

        if HOST_CONTEXT.search(excerpt):
            reasons.append("HOST_CONTEXT_IN_EXCERPT")

        if reasons:
            findings.append({
                "event_id": row["event_id"],
                "candidate_id": row["candidate_id"],
                "pmid": row["pmid"],
                "enzyme": enzyme,
                "substrate": row["substrate"],
                "product": row["product"],
                "attributed_species": species,
                "evidence_class": row["primary_source_evidence_class"],
                "page": row["primary_source_evidence_page"],
                "excerpt": excerpt[:300],
                "flags": ";".join(sorted(set(reasons))),
            })

    path = OUT / "P1_SPECIES_ATTRIBUTION_AUDIT.tsv"
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "event_id", "candidate_id", "pmid", "enzyme", "substrate", "product",
            "attributed_species", "evidence_class", "page", "excerpt", "flags"],
            delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(findings)

    print(f"flagged rows: {len(findings)} of {sum(1 for r in rows if r['primary_source_species'])}")
    print(Counter(f["flags"] for f in findings))
    by_pmid = Counter(f["pmid"] for f in findings)
    print(f"distinct papers: {len(by_pmid)}")
    for f in findings:
        print(f"  {f['event_id']} {f['pmid']:>9} {f['enzyme']:<12} -> {f['attributed_species']:<28} {f['flags']}")


if __name__ == "__main__":
    main()
