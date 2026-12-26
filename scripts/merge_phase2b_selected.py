#!/usr/bin/env python3
"""Curate phase2b named-enzyme events for the biosynthesis table."""

from __future__ import annotations

import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from scripts.merge_cyp_catalytic_tables import UNIFIED  # noqa: E402
from scripts.merge_phase2_selected import event_to_unified  # noqa: E402

PHASE2B = REPO / "output" / "np_biosynth" / "phase2b"
EVENTS = PHASE2B / "biosynthetic_events.csv"
SELECTED = PHASE2B / "events_merge_selected.csv"

# Skip citation-only Pyr3/Pyr9 (already declined) and off-panel CayG.
_SKIP_PMID_ENZ = {
    ("42305146", "Pyr3"),
    ("42305146", "Pyr9"),
    ("35416382", "CayG"),
}


def main() -> None:
    rows = list(csv.DictReader(EVENTS.open(encoding="utf-8-sig")))
    selected = []
    for ev in rows:
        key = ((ev.get("pmid") or ""), (ev.get("enzyme") or "").strip())
        if key in _SKIP_PMID_ENZ:
            continue
        enz = (ev.get("enzyme") or "").strip()
        if "BM3" in enz.upper() or "CYP102" in enz.upper():
            continue
        rec = event_to_unified(ev, chassis=False)
        rec["cohort"] = "phase2b_named_enzymes"
        if ev.get("pmid") == "36815048" and enz == "OxaB":
            rec["evidence_type"] = "In vitro"
            rec["confidence"] = "High"
        if ev.get("pmid") == "38183477":
            rec["evidence_type"] = "In vitro"
            rec["confidence"] = "High"
        selected.append(rec)
    with SELECTED.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=UNIFIED)
        w.writeheader()
        w.writerows(selected)
    print(f"selected {len(selected)} → {SELECTED}")
    for r in selected:
        print(f"  {r['pmid']} {r['酶']} {r['底物'][:40]} → {r['产物'][:40]} {r['evidence_type']}")


if __name__ == "__main__":
    main()
