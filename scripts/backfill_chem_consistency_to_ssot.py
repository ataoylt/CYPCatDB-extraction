#!/usr/bin/env python3
"""回填 SSOT provenance CSV 的化学一致性字段，并可选重算 data_tier。"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

DEFAULT_INPUT = ROOT / "output/provenance/PCYPCatDB_provenance_v3.csv"


def main() -> None:
    ap = argparse.ArgumentParser(description="Backfill chemical consistency fields to SSOT CSV")
    ap.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    ap.add_argument("--output", type=Path, default=None, help="Default: overwrite --input")
    ap.add_argument(
        "--retier",
        action="store_true",
        help="Re-run assign_data_tier after chem consistency (may change Gold/Silver counts)",
    )
    args = ap.parse_args()

    from data_tier import assign_data_tier
    from reaction_chem_consistency import CHEM_CONSISTENCY_COLS, run_chem_consistency_batch

    inp = args.input
    out = args.output or inp
    with inp.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        print("empty input")
        return

    rows, stats = run_chem_consistency_batch(rows)

    tier_changes = 0
    if args.retier:
        for row in rows:
            old_tier = (row.get("data_tier") or "").strip()
            assigned = assign_data_tier(row)
            row.update(assigned)
            if (assigned.get("data_tier") or "").strip() != old_tier:
                tier_changes += 1

    fields = list(rows[0].keys())
    for col in CHEM_CONSISTENCY_COLS:
        if col not in fields:
            fields.append(col)

    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    report = {
        "input": str(inp),
        "output": str(out),
        "rows": len(rows),
        "chem_consistency_status": stats,
        "tier_changes": tier_changes if args.retier else None,
    }
    report_path = out.parent / "backfill_chem_consistency.report.json"
    report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
