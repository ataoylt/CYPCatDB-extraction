#!/usr/bin/env python3
"""Curate Phase-2 events for the biosynthesis table.

Gold + one-step Silver (EmeO, LrgC, VenC, LigK).
CYP102A1/BM3-drimenol goes to a chassis sidecar, not gap-pathway fill.
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from scripts.merge_cyp_catalytic_tables import UNIFIED  # noqa: E402

PHASE2 = REPO / "output" / "np_biosynth" / "phase2"
EVENTS = PHASE2 / "biosynthetic_events.csv"
SELECTED = PHASE2 / "events_merge_selected.csv"
CHASSIS = PHASE2 / "events_chassis_bm3.csv"
LAYOUT_EMEO = PHASE2 / "layout_txt" / "41452202.txt"

_WS = re.compile(r"\s+")

# Enzyme + PMID allowed into the NP table.
_KEEP = {
    ("41452202", "EmeO"),
    ("40518819", "LigK"),
    ("41366128", "RosC"),
    ("39628593", "PikC"),
    ("39628593", "VenC"),
    ("35933448", "EpoK"),
    ("42095415", "LrgC1"),
    ("42095415", "LrgC2"),
}

_EME_SPAN = (
    "6 was detected as the mere product in the incubation mixture of 5 with "
    "EmeO (Figures 2C and 3 )."
)


def _norm(s: str) -> str:
    return _WS.sub(" ", s or "").strip()


def _emeo_span() -> str:
    raw = LAYOUT_EMEO.read_text(encoding="utf-8") if LAYOUT_EMEO.is_file() else ""
    blob = _norm(raw)
    needle = _norm(_EME_SPAN)
    if needle in blob:
        return needle
    m = re.search(
        r"6 was detected as the mere product in the incubation mixture of 5 with EmeO.{0,40}",
        blob,
    )
    return m.group(0).strip() if m else needle


def event_to_unified(ev: dict[str, str], *, chassis: bool = False) -> dict[str, str]:
    gold = (ev.get("evidence_tier") or "").lower() == "gold"
    enz = (ev.get("enzyme") or "").strip()
    row = {k: "" for k in UNIFIED}
    row["酶"] = "CYP102A1" if chassis or "CYP102" in enz.upper() or "BM3" in enz.upper() else enz
    row["基因"] = ev.get("enzyme") or ""
    if enz.upper() in {"VENC", "CYP183AS1"}:
        row["酶"] = "VenC"
        row["基因"] = "CYP183AS1"
    row["底物"] = (ev.get("substrate") or "").strip()
    row["产物"] = (ev.get("product") or "").strip()
    row["reaction_type"] = (ev.get("reaction_type") or "").strip()
    if gold:
        row["evidence_type"] = "In vitro"
        row["confidence"] = "High"
    else:
        row["evidence_type"] = "In vivo"
        row["confidence"] = "Medium"
    row["mutant_id"] = "F87A" if chassis else ""
    row["source_organism"] = (ev.get("organism") or "").strip()
    row["organism_role"] = "heterologous_host_background" if chassis else "native_producer"
    row["cohort"] = "chassis_bm3" if chassis else "phase2_gap_pathways"
    row["evidence_origin"] = "literature"
    row["source_db"] = "pdf_phase2"
    row["文献标题"] = (ev.get("publication_title") or "").strip()
    row["pmid"] = (ev.get("pmid") or "").strip()
    row["doi"] = (ev.get("doi") or "").strip()
    row["文献ID"] = f"PMID:{row['pmid']}" + (f"; DOI:{row['doi']}" if row["doi"] else "")
    row["claim段原文"] = (ev.get("evidence_span") or "").strip()
    row["source_file"] = f"{row['pmid']}.pdf"
    row["catalytic_polarity"] = "Positive"
    notes = [
        f"evidence_tier={ev.get('evidence_tier')}",
        f"pathway={ev.get('natural_product_pathway')}",
    ]
    if chassis:
        notes.append("chassis_benchmark_not_gap_pathway")
    row["ai_notes"] = "; ".join(notes)
    return row


def main() -> None:
    rows = list(csv.DictReader(EVENTS.open(encoding="utf-8-sig")))
    emeo_span = _emeo_span()
    for r in rows:
        if r.get("pmid") == "41452202" and r.get("enzyme") == "EmeO":
            r["substrate"] = "emestrin J (5)"
            r["product"] = "emestrin L (6)"
            r["evidence_tier"] = "Gold"
            r["evidence_span"] = emeo_span
            r["qa_flag"] = "in_vitro_span"
    with EVENTS.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    selected: list[dict[str, str]] = []
    chassis: list[dict[str, str]] = []
    for ev in rows:
        pmid, enz = ev.get("pmid") or "", (ev.get("enzyme") or "").strip()
        if "CYP102" in enz.upper() or "BM3" in enz.upper():
            chassis.append(event_to_unified(ev, chassis=True))
            continue
        if (pmid, enz) in _KEEP:
            selected.append(event_to_unified(ev, chassis=False))
            if pmid == "41452202":
                selected[-1]["evidence_type"] = "In vitro"
                selected[-1]["confidence"] = "High"
                selected[-1]["底物"] = "emestrin J (5)"
                selected[-1]["产物"] = "emestrin L (6)"
                selected[-1]["claim段原文"] = emeo_span

    for path, data in ((SELECTED, selected), (CHASSIS, chassis)):
        with path.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=UNIFIED)
            w.writeheader()
            w.writerows(data)
    print(f"selected {len(selected)} → {SELECTED}")
    print(f"chassis {len(chassis)} → {CHASSIS}")
    print("EmeO span:", emeo_span[:160])


if __name__ == "__main__":
    main()
