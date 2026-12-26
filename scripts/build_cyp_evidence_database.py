#!/usr/bin/env python3
"""Evidence-first CYP claim database (not the Gold E–S–P modeling view).

A row is one literature claim with a verbatim span. Substrate and/or product
may be empty. Same reaction in two papers stays two rows.

Writes:
  output/cyp_evidence_database.csv
  output/np_biosynth/evidence_db_summary.csv

The strict complete-triple table remains output/cyp_biosynthesis_reactions.csv.
"""

from __future__ import annotations

import csv
import hashlib
import re
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from enzyme_validate import is_cytochrome_p450_catalyst  # noqa: E402
from organism_validate import is_fake_garbage_organism  # noqa: E402
from biosynth_microbe_panel import is_biosynth_microbe_organism  # noqa: E402
from scripts.merge_cyp_catalytic_tables import (  # noqa: E402
    UNIFIED,
    _ASSAY,
    _MAMMALIAN_CYP,
    _PLACEHOLDER_ORG,
    _blank,
    _pmid_doi,
    from_microbe,
    from_phase2_selected,
    from_plant,
    keep_biosynthesis_row,
    pathway_family_for,
)

OUT = REPO / "output" / "cyp_evidence_database.csv"
SUMMARY = REPO / "output" / "np_biosynth" / "evidence_db_summary.csv"
MIN_SPAN = 40

EVIDENCE_FIELDS = UNIFIED + [
    "completeness",
    "span_chars",
    "gold_ready",
    "claim_id",
]

_EVENT_DIRS = (
    REPO / "output" / "np_biosynth" / "phase2",
    REPO / "output" / "np_biosynth" / "phase2b",
    REPO / "output" / "np_biosynth" / "phase3",
    REPO / "output" / "np_biosynth" / "sniper",
    REPO / "output" / "np_biosynth" / "sniper_plant",
)


def _span_of(row: dict[str, str]) -> str:
    return (row.get("claim段原文") or row.get("evidence_span") or row.get("supporting_sentence") or "").strip()


def _completeness(sub: str, prod: str) -> str:
    if sub and prod:
        return "complete_esp"
    if sub and not prod:
        return "missing_product"
    if prod and not sub:
        return "missing_substrate"
    return "enzyme_span_only"


def _claim_id(row: dict[str, str]) -> str:
    raw = "|".join(
        [
            (row.get("pmid") or "").strip(),
            (row.get("source_file") or "").strip().lower(),
            (row.get("酶") or "").strip().lower(),
            (row.get("底物") or "").strip().lower(),
            (row.get("产物") or "").strip().lower(),
            _span_of(row)[:160].lower(),
        ]
    )
    return hashlib.sha1(raw.encode("utf-8")).hexdigest()[:16]


def _humanish(org: str, enz: str) -> bool:
    blob = f"{org} {enz}".lower()
    return any(x in blob for x in ("homo sapiens", "mus musculus", "rattus norvegicus", "human liver"))


def keep_evidence_row(row: dict[str, str]) -> bool:
    enz = (row.get("酶") or "").strip()
    if not enz or not is_cytochrome_p450_catalyst(enz):
        return False
    if _MAMMALIAN_CYP.match(enz):
        return False
    org = (row.get("source_organism") or "").strip()
    if _humanish(org, enz):
        return False
    if org and (_PLACEHOLDER_ORG.match(org) or (
        is_fake_garbage_organism(org) and not is_biosynth_microbe_organism(org)
    )):
        row["source_organism"] = ""
        row["organism_role"] = "needs_review"
    span = _span_of(row)
    if len(span) < MIN_SPAN:
        return False
    row["claim段原文"] = span
    fam = pathway_family_for(enz)
    if fam:
        row["pathway_family"] = fam
    return True


def from_event_csv(path: Path, cohort: str, source_db: str) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    if not path.is_file():
        return out
    with path.open(encoding="utf-8-sig", newline="") as f:
        for src in csv.DictReader(f):
            row = _blank()
            row["cohort"] = cohort
            row["evidence_origin"] = "literature"
            row["source_db"] = source_db
            row["文献标题"] = (src.get("publication_title") or "").strip()
            row["pmid"] = (src.get("pmid") or "").strip()
            row["doi"] = (src.get("doi") or "").strip()
            row["文献ID"] = (
                f"PMID:{row['pmid']}" + (f"; DOI:{row['doi']}" if row["doi"] else "")
            )
            row["source_organism"] = (src.get("organism") or "").strip()
            row["organism_role"] = "native_producer"
            row["酶"] = (src.get("enzyme") or "").strip()
            row["基因"] = row["酶"]
            row["底物"] = (src.get("substrate") or "").strip()
            row["产物"] = (src.get("product") or "").strip()
            row["reaction_type"] = (src.get("reaction_type") or "").strip()
            tier = (src.get("evidence_tier") or "").strip().title()
            row["evidence_type"] = "In vitro" if tier == "Gold" else "In vivo"
            row["confidence"] = "High" if tier == "Gold" else "Medium"
            row["claim段原文"] = (src.get("evidence_span") or "").strip()
            row["source_file"] = f"{row['pmid']}.pdf" if row["pmid"] else ""
            row["catalytic_polarity"] = "Positive"
            row["ai_notes"] = (
                f"evidence_tier={tier}; pathway={src.get('natural_product_pathway') or ''}"
            )
            out.append(row)
    return out


def annotate(row: dict[str, str]) -> dict[str, str]:
    out = dict(row)
    sub = (out.get("底物") or "").strip()
    prod = (out.get("产物") or "").strip()
    span = _span_of(out)
    out["completeness"] = _completeness(sub, prod)
    out["span_chars"] = str(len(span))
    gold = "N"
    try:
        if keep_biosynthesis_row(dict(out)):
            gold = "Y"
    except Exception:
        gold = "N"
    out["gold_ready"] = gold
    out["claim_id"] = _claim_id(out)
    return out


def main() -> None:
    blocks: list[list[dict[str, str]]] = [
        from_plant(REPO / "output" / "reactions_from_downloaded_pdfs.csv"),
        from_plant(REPO / "output" / "reactions_cleaned.csv"),
        from_microbe(
            REPO / "output" / "biosynth_microbe" / "cyp_reactions_from_literature.csv",
            require_esp=False,
        ),
        from_microbe(
            REPO / "output" / "biosynth_microbe" / "cyp_reactions_from_databases.csv",
            require_esp=False,
        ),
        from_phase2_selected(REPO / "output" / "np_biosynth" / "phase2" / "events_merge_selected.csv"),
        from_phase2_selected(REPO / "output" / "np_biosynth" / "phase2b" / "events_merge_selected.csv"),
        from_phase2_selected(REPO / "output" / "np_biosynth" / "phase3" / "events_merge_selected.csv"),
        from_phase2_selected(REPO / "output" / "np_biosynth" / "sniper" / "events_merge_selected.csv"),
        from_phase2_selected(
            REPO / "output" / "np_biosynth" / "sniper_plant" / "events_merge_selected.csv"
        ),
    ]
    for folder in _EVENT_DIRS:
        name = folder.name
        blocks.append(from_event_csv(folder / "biosynthetic_events.csv", name, f"pdf_{name}"))

    merged: list[dict[str, str]] = []
    seen: set[str] = set()
    dropped = Counter()
    for block in blocks:
        for row in block:
            if not keep_evidence_row(row):
                dropped["rejected_gate"] += 1
                continue
            rec = annotate(row)
            cid = rec["claim_id"]
            if cid in seen:
                dropped["duplicate_claim"] += 1
                continue
            seen.add(cid)
            merged.append(rec)

    merged.sort(
        key=lambda r: (
            r.get("pmid") or "",
            r.get("酶") or "",
            r.get("底物") or "",
            r.get("产物") or "",
        )
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=EVIDENCE_FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(merged)

    comp = Counter(r["completeness"] for r in merged)
    gold_n = sum(1 for r in merged if r["gold_ready"] == "Y")
    cohort = Counter(r.get("cohort") or "" for r in merged)
    summary = [
        {"metric": "evidence_rows", "n": str(len(merged))},
        {"metric": "complete_esp", "n": str(comp.get("complete_esp", 0))},
        {"metric": "missing_substrate", "n": str(comp.get("missing_substrate", 0))},
        {"metric": "missing_product", "n": str(comp.get("missing_product", 0))},
        {"metric": "enzyme_span_only", "n": str(comp.get("enzyme_span_only", 0))},
        {"metric": "gold_ready_subset", "n": str(gold_n)},
        {"metric": "min_span_chars", "n": str(MIN_SPAN)},
        {"metric": "duplicate_claim_dropped", "n": str(dropped.get("duplicate_claim", 0))},
    ]
    for k, n in cohort.most_common():
        summary.append({"metric": f"cohort:{k or 'empty'}", "n": str(n)})
    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    with SUMMARY.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["metric", "n"])
        w.writeheader()
        w.writerows(summary)
    print(f"evidence DB {len(merged)} → {OUT}")
    print("completeness", dict(comp))
    print("gold_ready", gold_n)
    print("dropped", dict(dropped))


if __name__ == "__main__":
    main()
