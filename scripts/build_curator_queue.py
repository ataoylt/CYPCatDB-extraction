#!/usr/bin/env python3
"""Build prioritized curator queue from provenance SSOT."""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path


def curator_priority(row: dict[str, str]) -> float:
    tier = (row.get("gold_tier") or row.get("data_tier") or "").strip().lower()
    ev = (row.get("evidence_type") or "").strip()
    mass = (row.get("mass_check") or "").strip().lower()
    family = (row.get("cyp_family") or "").strip()

    tier_w = {"gold": 4.0, "silver": 2.0, "bronze": 1.0, "special": 1.5}.get(tier, 0.5)
    ev_w = {"In vitro": 3.0, "In vivo": 2.5, "Pathway_inference": 0.8}.get(ev, 0.5)
    rc_w = 2.0 if mass == "pass" else 1.0
    family_w = 1.5 if family and family != "Unknown" else 1.0

    status = (row.get("evidence_status") or "").strip()
    if status in ("auto_resolved", "human_curated"):
        return 0.0

    try:
        score = float(row.get("evidence_score") or 0)
    except ValueError:
        score = 0.0
    urgency = max(0.1, 1.0 - score)

    return tier_w * ev_w * rc_w * family_w * urgency


def main() -> None:
    parser = argparse.ArgumentParser(description="Build curator priority queue")
    parser.add_argument("--csv", type=Path, default=None, help="Provenance CSV (default: SSOT)")
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--limit", type=int, default=500)
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from provenance_ssot import resolve_production_csv

    csv_path = resolve_production_csv(repo, args.csv)
    with csv_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))

    queue: list[dict[str, str]] = []
    for row in rows:
        p = curator_priority(row)
        if p <= 0:
            continue
        queue.append(
            {
                **row,
                "curator_priority": f"{p:.4f}",
                "queue_reason": row.get("evidence_status") or "pending",
            }
        )

    queue.sort(key=lambda r: float(r["curator_priority"]), reverse=True)
    queue = queue[: args.limit]

    out = args.out or (repo / "output" / "provenance" / "curator_queue.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    if queue:
        with out.open("w", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(queue[0].keys()), extrasaction="ignore")
            writer.writeheader()
            writer.writerows(queue)

    report = {
        "source": str(csv_path),
        "queue_size": len(queue),
        "output": str(out),
    }
    report_path = out.with_suffix(".report.json")
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Curator queue: {len(queue)} rows → {out}")


if __name__ == "__main__":
    main()
