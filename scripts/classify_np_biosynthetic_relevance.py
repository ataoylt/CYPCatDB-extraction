#!/usr/bin/env python3
"""Phase 1: classify existing catalytic rows for natural-product biosynthesis relevance.

Does not re-extract PDFs. Writes:
  output/np_biosynth/catalytic_events_classified.csv
  output/np_biosynth/phase1_funnel.csv
  output/np_biosynth/pathway_queue_coverage.csv
  output/np_biosynth/core_species_pool.csv
"""

from __future__ import annotations

import csv
import re
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from np_biosynth_catalog import (  # noqa: E402
    CORE_SPECIES,
    PATHWAY_QUEUE,
    biosynthetic_class_from_family,
    evidence_level,
    in_core_species_pool,
    kingdom_for,
    match_named_pathway,
)
from enzyme_validate import is_cytochrome_p450_catalyst  # noqa: E402

OUT_DIR = REPO / "output" / "np_biosynth"
CLASSIFIED = OUT_DIR / "catalytic_events_classified.csv"
FUNNEL = OUT_DIR / "phase1_funnel.csv"
QUEUE_COV = OUT_DIR / "pathway_queue_coverage.csv"
SPECIES_POOL = OUT_DIR / "core_species_pool.csv"

_MAMMALIAN = re.compile(
    r"^CYP(?:1A|1B|2A|2B|2C|2D|2E|2J|3A|4A|4F|11A|17A|19A|21A)\d",
    re.I,
)


def _cyp_family(enz: str) -> str:
    m = re.search(r"(CYP\d+)", (enz or "").upper())
    return m.group(1) if m else ""


def annotate(src: dict[str, str], *, source_table: str) -> dict[str, str]:
    enz = (src.get("酶") or "").strip()
    sub = (src.get("底物") or "").strip()
    prod = (src.get("产物") or "").strip()
    org = (src.get("source_organism") or src.get("物种") or "").strip()
    title = (src.get("文献标题") or "").strip()
    claim = (src.get("claim段原文") or src.get("supporting_sentence") or "").strip()
    notes = (src.get("ai_notes") or "").strip()
    fam = (src.get("pathway_family") or "").strip()
    bclass = biosynthetic_class_from_family(fam) if fam else "other_np"
    pathway = match_named_pathway(title, enz, sub, prod, org, claim, notes)
    if not fam and pathway:
        for q in PATHWAY_QUEUE:
            if q["pathway_id"] == pathway:
                bclass = q["biosynthetic_class"]
                break
    if bclass == "not_np":
        np_related = "no"
    elif bclass in {"other_np"} and not pathway:
        np_related = "maybe"
    else:
        np_related = "yes"
    level = evidence_level(
        evidence_type=src.get("evidence_type") or src.get("证据类型") or "",
        substrate=sub,
        product=prod,
        polarity=src.get("catalytic_polarity") or "",
        notes=notes,
        claim=claim,
    )
    if not is_cytochrome_p450_catalyst(enz) or _MAMMALIAN.match(enz):
        level = "quarantine"
        np_related = "no"
    return {
        "source_table": source_table,
        "np_related": np_related,
        "evidence_level": level,
        "kingdom": kingdom_for(org),
        "in_core_species_pool": "yes" if in_core_species_pool(org) else "no",
        "biosynthetic_class": bclass,
        "biosynthetic_pathway": pathway,
        "natural_product": next(
            (q["natural_product"] for q in PATHWAY_QUEUE if q["pathway_id"] == pathway),
            "",
        ),
        "enzyme_family": _cyp_family(enz),
        "pathway_family": fam,
        "source_organism": org,
        "酶": enz,
        "基因": (src.get("基因") or "").strip(),
        "底物": sub,
        "产物": prod,
        "reaction_type": (src.get("reaction_type") or src.get("反应类型") or "").strip(),
        "evidence_type": (src.get("evidence_type") or src.get("证据类型") or "").strip(),
        "confidence": (src.get("confidence") or "").strip(),
        "catalytic_polarity": (src.get("catalytic_polarity") or "").strip(),
        "文献标题": title,
        "pmid": (src.get("pmid") or "").strip(),
        "文献ID": (src.get("文献ID") or "").strip(),
        "source_file": (src.get("source_file") or "").strip(),
        "claim段原文": claim[:800],
        "ai_notes": notes[:400],
    }


def load_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields = list(rows[0].keys())
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    focused = load_csv(REPO / "output" / "cyp_biosynthesis_reactions.csv")
    cleaned = load_csv(REPO / "output" / "reactions_cleaned.csv")

    classified = [annotate(r, source_table="cyp_biosynthesis_reactions") for r in focused]
    # Funnel from the larger cleaned extract (no re-LLM).
    raw_cyp_esp = []
    for r in cleaned:
        enz = (r.get("酶") or "").strip()
        if not is_cytochrome_p450_catalyst(enz):
            continue
        if not (r.get("底物") or "").strip() or not (r.get("产物") or "").strip():
            continue
        raw_cyp_esp.append(annotate(r, source_table="reactions_cleaned"))

    write_csv(CLASSIFIED, classified)

    gold = [r for r in classified if r["evidence_level"] == "L1_direct" and r["np_related"] == "yes"]
    silver = [r for r in classified if r["evidence_level"] == "L2_pathway" and r["np_related"] == "yes"]
    funnel = [
        {"step": "cleaned_CYP_with_E-S-P", "n": str(len(raw_cyp_esp))},
        {
            "step": "cleaned_np_related_yes",
            "n": str(sum(1 for r in raw_cyp_esp if r["np_related"] == "yes")),
        },
        {"step": "current_np_table", "n": str(len(classified))},
        {"step": "np_related_yes", "n": str(sum(1 for r in classified if r["np_related"] == "yes"))},
        {"step": "L1_direct_Gold", "n": str(len(gold))},
        {"step": "L2_pathway_Silver", "n": str(len(silver))},
        {
            "step": "L1_in_core_species_pool",
            "n": str(sum(1 for r in gold if r["in_core_species_pool"] == "yes")),
        },
        {
            "step": "L1_mapped_to_named_pathway_queue",
            "n": str(sum(1 for r in gold if r["biosynthetic_pathway"])),
        },
    ]
    write_csv(FUNNEL, funnel)

    cov = []
    for q in PATHWAY_QUEUE:
        hits = [r for r in classified if r["biosynthetic_pathway"] == q["pathway_id"]]
        l1 = [r for r in hits if r["evidence_level"] == "L1_direct"]
        kingdoms = Counter(r["kingdom"] for r in l1)
        cov.append(
            {
                "pathway_id": q["pathway_id"],
                "priority": q["priority"],
                "biosynthetic_class": q["biosynthetic_class"],
                "natural_product": q["natural_product"],
                "core_organisms": q["core_organisms"],
                "query": q["query"],
                "events_in_table": str(len(hits)),
                "L1_direct": str(len(l1)),
                "L1_plant": str(kingdoms.get("plant", 0)),
                "L1_fungi": str(kingdoms.get("fungi", 0)),
                "L1_bacteria": str(kingdoms.get("bacteria", 0)),
                "next_action": (
                    "hold_quality"
                    if len(l1) >= 8
                    else "pathway_first_literature"
                ),
            }
        )
    write_csv(QUEUE_COV, cov)

    species_rows = []
    for kingdom, names in CORE_SPECIES.items():
        for name in names:
            n = sum(
                1
                for r in gold
                if name.lower() in (r["source_organism"] or "").lower()
            )
            species_rows.append(
                {
                    "kingdom": kingdom,
                    "organism": name,
                    "L1_events": str(n),
                    "role": "core_pool",
                }
            )
    write_csv(SPECIES_POOL, species_rows)

    k = Counter(r["kingdom"] for r in gold)
    c = Counter(r["biosynthetic_class"] for r in gold)
    print(f"classified {len(classified)} → {CLASSIFIED}")
    print("funnel:", {r["step"]: r["n"] for r in funnel})
    print("L1 kingdom:", dict(k))
    print("L1 class:", dict(c))
    print(f"pathway queue coverage → {QUEUE_COV}")


if __name__ == "__main__":
    main()
