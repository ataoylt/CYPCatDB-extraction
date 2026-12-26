#!/usr/bin/env python3
"""Build the NP-biosynthesis P450 knowledge base (reservoir, not ML Gold).

Incomplete E–S–P triples are allowed. Xenobiotic, hormone, and primary-
metabolism rows are excluded. L1 Gold (complete ESP) is not collapsed.

Writes:
  output/cyp_knowledge_base.csv          # NP-only delivery product
  output/cyp_evidence_database.csv       # alias
  output/np_biosynth/knowledge_base_summary.csv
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
from np_biosynth_catalog import (  # noqa: E402
    evidence_level,
    is_natural_product_event,
    metabolism_category,
)
from scripts.merge_cyp_catalytic_tables import (  # noqa: E402
    UNIFIED,
    _blank,
    _pmid_doi,
    from_microbe,
    from_phase2_selected,
    from_plant,
    keep_biosynthesis_row,
    pathway_family_for,
)

OUT = REPO / "output" / "cyp_knowledge_base.csv"
ALIAS = REPO / "output" / "cyp_evidence_database.csv"
SUMMARY = REPO / "output" / "np_biosynth" / "knowledge_base_summary.csv"

KB_FIELDS = UNIFIED + [
    "metabolism_category",
    "evidence_level",
    "completeness",
    "span_chars",
    "gold_ready",
    "ml_benchmark_eligible",
    "claim_id",
]


def _span(row: dict[str, str]) -> str:
    return (row.get("claim段原文") or "").strip()


def _completeness(sub: str, prod: str) -> str:
    if sub and prod:
        return "complete_esp"
    if sub and not prod:
        return "missing_product"
    if prod and not sub:
        return "missing_substrate"
    return "enzyme_only"


def _claim_id(row: dict[str, str]) -> str:
    raw = "|".join(
        [
            (row.get("pmid") or "").strip(),
            (row.get("source_file") or "").strip().lower(),
            (row.get("酶") or "").strip().lower(),
            (row.get("底物") or "").strip().lower(),
            (row.get("产物") or "").strip().lower(),
            _span(row)[:160].lower(),
        ]
    )
    return hashlib.sha1(raw.encode("utf-8")).hexdigest()[:16]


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
            tier = (src.get("evidence_tier") or "").strip()
            if tier == "Gold":
                row["evidence_type"] = "In vitro"
            elif tier == "Silver":
                row["evidence_type"] = "In vivo"
            else:
                row["evidence_type"] = "Pathway_inference"
            row["confidence"] = "High" if tier == "Gold" else "Medium"
            row["claim段原文"] = (src.get("evidence_span") or "").strip()
            row["source_file"] = f"{row['pmid']}.pdf" if row["pmid"] else ""
            row["catalytic_polarity"] = "Positive"
            row["ai_notes"] = (
                f"evidence_tier={tier}; pathway={src.get('natural_product_pathway') or ''}; "
                f"class={src.get('biosynthetic_class') or ''}; "
                f"level={src.get('evidence_level') or ''}"
            )
            out.append(row)
    return out


def keep_kb_row(row: dict[str, str]) -> bool:
    enz = (row.get("酶") or "").strip()
    if not enz:
        return False
    span = _span(row)
    cyp_ok = is_cytochrome_p450_catalyst(enz)
    bgc_ok = bool(
        re.search(r"(?i)p450|cytochrome", span)
        and re.match(r"^[A-Za-z][A-Za-z0-9_.-]{1,32}$", enz)
        and not re.search(r"(?i)dioxygenase|methyltransferase|halogenase", f"{enz} {span}")
    )
    if not cyp_ok and not bgc_ok:
        return False
    # Provenance: PDF/PMID, or a verbatim span. Empty both = no literature handle.
    if not _span(row) and not (row.get("source_file") or "").strip() and not (row.get("pmid") or "").strip():
        return False
    fam = pathway_family_for(enz)
    if fam:
        row["pathway_family"] = fam
    if not is_natural_product_event(
        enzyme=enz,
        pathway=row.get("ai_notes") or "",
        title=row.get("文献标题") or "",
        claim=_span(row),
        organism=row.get("source_organism") or "",
        pathway_family=row.get("pathway_family") or "",
    ):
        return False
    return True


def annotate(row: dict[str, str]) -> dict[str, str]:
    out = dict(row)
    enz = (out.get("酶") or "").strip()
    sub = (out.get("底物") or "").strip()
    prod = (out.get("产物") or "").strip()
    span = _span(out)
    out["completeness"] = _completeness(sub, prod)
    out["span_chars"] = str(len(span))
    out["metabolism_category"] = metabolism_category(
        enz,
        pathway_family=out.get("pathway_family") or "",
        title=out.get("文献标题") or "",
        claim=span,
        organism=out.get("source_organism") or "",
    )
    out["evidence_level"] = evidence_level(
        evidence_type=out.get("evidence_type") or "",
        substrate=sub,
        product=prod,
        polarity=out.get("catalytic_polarity") or "",
        notes=out.get("ai_notes") or "",
        claim=span,
    )
    gold = "N"
    try:
        if keep_biosynthesis_row(dict(out)):
            gold = "Y"
    except Exception:
        gold = "N"
    out["gold_ready"] = gold
    out["ml_benchmark_eligible"] = (
        "Y" if gold == "Y" and out["completeness"] == "complete_esp" else "N"
    )
    out["claim_id"] = _claim_id(out)
    return out


def main() -> None:
    blocks = [
        from_plant(REPO / "output" / "reactions_cleaned.csv"),
        from_plant(REPO / "output" / "reactions_from_downloaded_pdfs.csv"),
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
    for folder in (
        REPO / "output" / "np_biosynth" / "phase2",
        REPO / "output" / "np_biosynth" / "phase2b",
        REPO / "output" / "np_biosynth" / "phase3",
        REPO / "output" / "np_biosynth" / "sniper",
        REPO / "output" / "np_biosynth" / "sniper_plant",
        REPO / "output" / "np_biosynth" / "dragnet",
    ):
        blocks.append(from_event_csv(folder / "biosynthetic_events.csv", folder.name, f"pdf_{folder.name}"))
    merged: list[dict[str, str]] = []
    seen: set[str] = set()
    dropped = Counter()
    for block in blocks:
        for row in block:
            if not keep_kb_row(row):
                dropped["rejected"] += 1
                continue
            rec = annotate(row)
            if rec["metabolism_category"] != "Natural Product Biosynthesis":
                dropped["not_np_category"] += 1
                continue
            cid = rec["claim_id"]
            if cid in seen:
                dropped["duplicate"] += 1
                continue
            seen.add(cid)
            merged.append(rec)

    merged.sort(key=lambda r: (r.get("pmid") or "", r.get("酶") or "", r.get("底物") or ""))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    for dest in (OUT, ALIAS):
        with dest.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=KB_FIELDS, extrasaction="ignore")
            w.writeheader()
            w.writerows(merged)

    cat = Counter(r["metabolism_category"] for r in merged)
    lvl = Counter(r["evidence_level"] for r in merged)
    comp = Counter(r["completeness"] for r in merged)
    summary = [
        {"metric": "knowledge_base_rows", "n": str(len(merged))},
        {"metric": "gold_ready", "n": str(sum(1 for r in merged if r["gold_ready"] == "Y"))},
        {"metric": "ml_benchmark_eligible", "n": str(sum(1 for r in merged if r["ml_benchmark_eligible"] == "Y"))},
        {"metric": "duplicate_dropped", "n": str(dropped["duplicate"])},
        {"metric": "unique_pmid", "n": str(len({r["pmid"] for r in merged if r.get("pmid")}))},
    ]
    for k, n in cat.most_common():
        summary.append({"metric": f"category:{k}", "n": str(n)})
    for k, n in lvl.most_common():
        summary.append({"metric": f"level:{k}", "n": str(n)})
    for k, n in comp.most_common():
        summary.append({"metric": f"completeness:{k}", "n": str(n)})
    SUMMARY.parent.mkdir(parents=True, exist_ok=True)
    with SUMMARY.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["metric", "n"])
        w.writeheader()
        w.writerows(summary)
    print(f"knowledge base {len(merged)} → {OUT}")
    print("category", dict(cat))
    print("level", dict(lvl))
    print("completeness", dict(comp))
    print("dropped", dict(dropped))


if __name__ == "__main__":
    main()
