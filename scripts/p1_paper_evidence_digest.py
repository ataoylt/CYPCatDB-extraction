"""Gather the per-paper evidence needed to resolve a species by hand.

For each paper in the worklist this pulls the passages that mention the
enzyme, the organism, or the standard "where the enzyme came from"
phrasing, so that the attribution can be decided by reading the paper's own
wording rather than by a rule.

The output is a reading aid, not a verdict: it prints the candidate passages
and leaves the decision to the reader.
"""
from __future__ import annotations

import csv
import re
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p1_second_pass_species_resolution import load_paper

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
RESOLUTION = OUT / "P1_PRIMARY_SOURCE_SPECIES_RESOLUTION.tsv"
SECOND = OUT / "P1_SECOND_PASS_SPECIES_RESOLUTION.tsv"
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"

# Where the enzyme is normally said to come from.
ORIGIN_CUE = re.compile(
    r"(?:clon\w+|amplif\w+|isolat\w+|express\w+|purif\w+|obtain\w+|deriv\w+|"
    r"isolated|obtained|purified|derived)\s+(?:\w+\s+){0,4}?"
    r"(?:from|of|in)\s+(?:the\s+)?([A-Z][a-z]{2,}\s+[a-z][a-z\-]{2,})", re.I)


def worklist() -> list[dict]:
    with RESOLUTION.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    resolved = {r["event_id"] for r in rows if r["primary_source_species"]}
    if SECOND.exists():
        with SECOND.open(encoding="utf-8") as handle:
            resolved |= {r["event_id"] for r in csv.DictReader(handle, delimiter="\t")
                         if r["primary_source_species"]}
    for suffix in ("", "_B", "_C"):
        path = OUT / f"P1_MANUAL_SOURCE_SPECIES_ADMISSION_AUDIT_20261122{suffix}.tsv"
        if path.exists():
            with path.open(encoding="utf-8") as handle:
                resolved |= {r["event_id"] for r in csv.DictReader(handle, delimiter="\t")
                             if r["source_species"]}
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    dispositions = {r[0]: r[1] for r in conn.execute(
        "SELECT candidate_event_id, disposition FROM p1_candidate_disposition")}
    conn.close()
    return [r for r in rows
            if r["event_id"] not in resolved
            and dispositions.get(r["event_id"]) == "TAXONOMY_OR_IDENTITY_PENDING"]


def passages_for(pmid: str, enzyme: str, species_hints: list[str]) -> list[str]:
    text = load_paper(pmid)
    if not text:
        return []
    hits: list[str] = []
    # Sentences that name the enzyme.
    for sentence in re.split(r"(?<=[.;])\s+|\n{2,}", text):
        if not re.search(rf"\b{re.escape(enzyme)}\w*\b", sentence, re.I):
            continue
        if len(sentence.strip()) < 25:
            continue
        hits.append(sentence.strip()[:420])
        if len(hits) >= 6:
            break
    # Sentences that state where something came from.
    if len(hits) < 6:
        for sentence in re.split(r"(?<=[.;])\s+|\n{2,}", text):
            if not ORIGIN_CUE.search(sentence):
                continue
            if len(sentence.strip()) < 25:
                continue
            hits.append(sentence.strip()[:420])
            if len(hits) >= 6:
                break
    return hits


def main() -> None:
    work = worklist()
    by_paper: dict[str, list[dict]] = defaultdict(list)
    for row in work:
        by_paper[row["pmid"]].append(row)

    print(f"worklist: {len(work)} rows / {len(by_paper)} papers\n")
    for pmid, rows in sorted(by_paper.items(), key=lambda kv: -len(kv[1])):
        enzymes = sorted({r["enzyme"] for r in rows})
        species = sorted({r["uniprot_organisms"] for r in rows if r["uniprot_organisms"]})
        print("=" * 100)
        print(f"PMID {pmid}  ({len(rows)} rows)  enzymes: {enzymes}")
        if species:
            print(f"  external taxa: {species[0][:160]}")
        for enzyme in enzymes:
            print(f"\n  --- {enzyme} ---")
            for passage in passages_for(pmid, enzyme, species)[:6]:
                print("   *", passage.replace("\n", " "))
        print()


if __name__ == "__main__":
    main()
