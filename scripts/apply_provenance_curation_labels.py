#!/usr/bin/env python3
"""
Stamp provenance_status / provenance_failure_reason on SSOT for Queue B screened rows.

Does NOT change gold_tier or evidence_type by default — labels only.
Use --mark-rejected to set evidence_status=rejected on D1/D3 terminal rows.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Apply provenance curation labels to SSOT")
    parser.add_argument("--csv", type=Path, default=None)
    parser.add_argument("--queue-b", type=Path, default=None)
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--apply", action="store_true")
    parser.add_argument(
        "--mark-rejected",
        action="store_true",
        help="Set evidence_status=rejected on D1/D3 (not R — needs primary rebind)",
    )
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from provenance_curation import load_deepseek_reports, load_md_text, screen_row
    from provenance_ssot import republish_ssot, resolve_production_csv

    ssot_path = resolve_production_csv(repo, args.csv)
    with ssot_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
        fieldnames = list(rows[0].keys()) if rows else []
    for col in ("provenance_status", "provenance_failure_reason", "curation_queue"):
        if col not in fieldnames:
            fieldnames.append(col)

    queue_path = args.queue_b or (repo / "output" / "provenance" / "queues" / "queue_b_span_recovery.csv")
    with queue_path.open(encoding="utf-8-sig", newline="") as f:
        queue_b_ids = {(r.get("记录ID") or "").strip() for r in csv.DictReader(f)}

    ds_reports = load_deepseek_reports(repo / "output" / "provenance")
    by_id = {r.get("记录ID", ""): r for r in rows}
    changed: set[str] = set()
    stats: Counter[str] = Counter()

    for rid in queue_b_ids:
        row = by_id.get(rid)
        if row is None:
            continue
        md_text, _ = load_md_text(row, repo)
        screen = screen_row(row, md_text, ds_reports.get(rid))
        q = screen["curation_queue"]
        if not q:
            continue

        row["curation_queue"] = q
        row["provenance_status"] = screen["provenance_status"]
        row["provenance_failure_reason"] = screen["provenance_failure_reason"]
        stats[q] += 1
        changed.add(rid)

        if args.mark_rejected and q in ("D1", "D3"):
            row["evidence_status"] = "rejected"
            if (row.get("publication_status") or "") not in ("excluded",):
                row["publication_status"] = "candidate"

    report = {
        "mode": "apply" if args.apply else "dry_run",
        "queue_b_ids": len(queue_b_ids),
        "labeled": len(changed),
        "by_queue": dict(stats),
        "mark_rejected": args.mark_rejected,
    }
    out = repo / "output" / "provenance" / "apply_provenance_curation.report.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print(f"Report → {out}")

    if args.apply and changed:
        dest, manifest, validation = republish_ssot(
            repo,
            rows,
            fieldnames,
            csv_path=ssot_path,
            changed_ids=changed,
            validate=True,
            refresh_spans=False,
        )
        print(f"SSOT → {dest}")
        print(f"Manifest → {manifest}")
        print(f"Validation errors: {validation.get('error_count', 0)}")


if __name__ == "__main__":
    main()
