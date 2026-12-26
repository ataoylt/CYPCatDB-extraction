#!/usr/bin/env python3
"""
Apply section_relocator to Queue A records and republish SSOT.

Usage:
  python scripts/apply_section_relocator.py --dry-run
  python scripts/apply_section_relocator.py --apply
  python scripts/apply_section_relocator.py --apply --queue output/provenance/queues/queue_a_section_fix.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Auto-fix section_name from evidence_span offsets")
    parser.add_argument("--csv", type=Path, default=None, help="SSOT CSV (default: canonical)")
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--queue", type=Path, default=None, help="Queue A CSV (optional filter)")
    parser.add_argument("--dry-run", action="store_true", default=True)
    parser.add_argument("--apply", action="store_true", help="Write changes to SSOT + manifest")
    parser.add_argument("--json-out", type=Path, default=None)
    args = parser.parse_args()

    if args.apply:
        args.dry_run = False

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from evidence_infrastructure import attach_infrastructure_fields
    from provenance_ssot import republish_ssot, resolve_production_csv
    from section_relocator import (
        apply_pmid_singleton_rule,
        pmid_singleton_section_map,
        relocate_section_for_row,
    )
    from span_resolver import gold_span_gate, normalize_section_name

    ssot_path = resolve_production_csv(repo, args.csv)
    with ssot_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
        fieldnames = list(rows[0].keys()) if rows else []

    target_ids: set[str] | None = None
    queue_path = args.queue or (repo / "output" / "provenance" / "queues" / "queue_a_section_fix.csv")
    if queue_path.is_file():
        with queue_path.open(encoding="utf-8-sig", newline="") as f:
            target_ids = {(r.get("记录ID") or "").strip() for r in csv.DictReader(f)}

    by_id = {r.get("记录ID", ""): r for r in rows}
    candidates = [
        r
        for r in rows
        if normalize_section_name(r.get("section_name") or "") in ("Unknown", "Introduction", "Discussion")
        and (r.get("evidence_span") or "").strip()
        and (target_ids is None or (r.get("记录ID") or "") in target_ids)
    ]

    pmid_map = pmid_singleton_section_map(candidates, repo_root=repo)

    results = []
    changed_ids: set[str] = set()
    methods = Counter()
    gate_before = sum(1 for r in rows if (r.get("gold_tier") or r.get("data_tier") or "").strip().lower() == "gold" and gold_span_gate(r)[0])

    for row in candidates:
        rid = row.get("记录ID") or ""
        res = relocate_section_for_row(row, repo_root=repo)
        if not res.changed:
            singleton = apply_pmid_singleton_rule(row, pmid_map)
            if singleton is not None:
                res = singleton

        results.append(
            {
                "记录ID": rid,
                "old_section": res.old_section,
                "new_section": res.new_section,
                "method": res.method,
                "changed": res.changed,
                "gate_would_pass": res.gate_would_pass,
                "reason": res.reason,
            }
        )

        if res.changed and res.new_section in ("Results", "Materials and Methods", "Abstract", "Data Availability"):
            row["section_name"] = res.new_section
            attach_infrastructure_fields(row)
            changed_ids.add(rid)
            methods[res.method] += 1

    gate_after = sum(
        1
        for r in rows
        if (r.get("gold_tier") or r.get("data_tier") or "").strip().lower() == "gold"
        and gold_span_gate(r)[0]
    )

    report = {
        "mode": "apply" if args.apply else "dry_run",
        "candidates": len(candidates),
        "changed": len(changed_ids),
        "methods": dict(methods),
        "gold_gate_pass_before": gate_before,
        "gold_gate_pass_after": gate_after,
        "gold_gate_delta": gate_after - gate_before,
        "results": results,
    }

    print(f"Section relocator ({report['mode']})")
    print(f"  candidates: {len(candidates)}")
    print(f"  would change / changed: {len(changed_ids)}")
    print(f"  methods: {dict(methods)}")
    print(f"  Gold gate pass: {gate_before} → {gate_after} (+{gate_after - gate_before})")

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"  report → {args.json_out}")

    if args.apply and changed_ids:
        dest, manifest, validation = republish_ssot(
            repo,
            rows,
            fieldnames,
            csv_path=ssot_path,
            changed_ids=changed_ids,
            validate=True,
            refresh_spans=False,
        )
        print(f"  SSOT → {dest}")
        print(f"  manifest → {manifest}")
        print(f"  validation errors: {validation.get('error_count', 0)}")


if __name__ == "__main__":
    main()
