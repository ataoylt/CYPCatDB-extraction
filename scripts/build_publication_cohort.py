#!/usr/bin/env python3
"""
Export publication-ready cohort: Gold ∩ RC-complete ∩ evidence span validated.

With --freeze, writes immutable PCYPCatDB-PUB-v1 cohort + publication_manifest.json.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Build publication cohort CSV")
    parser.add_argument("--csv", type=Path, default=None)
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=None)
    parser.add_argument("--require-rc", action="store_true", default=True)
    parser.add_argument("--min-evidence-score", type=float, default=0.75)
    parser.add_argument("--freeze", action="store_true", help="Freeze cohort as PCYPCatDB-PUB-v1")
    parser.add_argument("--cohort-id", default="PCYPCatDB-PUB-v1")
    parser.add_argument("--new-cohort", action="store_true", help="Allow overwriting frozen cohort")
    parser.add_argument("--stamp-ssot", action="store_true", help="Write cohort_id back to SSOT rows")
    parser.add_argument("--allow-overwrite", action="store_true")
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from publication_cohort import (
        DEFAULT_COHORT_ID,
        cohort_csv_path,
        freeze_cohort,
        select_publication_rows,
        stamp_cohort_on_ssot,
    )
    from provenance_ssot import republish_ssot, resolve_production_csv

    csv_path = resolve_production_csv(repo, args.csv)
    with csv_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
        fieldnames = list(rows[0].keys()) if rows else []

    cohort = select_publication_rows(
        rows,
        require_rc=args.require_rc,
        min_evidence_score=args.min_evidence_score,
    )
    cohort_id = args.cohort_id or DEFAULT_COHORT_ID

    if args.freeze:
        try:
            manifest = freeze_cohort(
                repo,
                cohort,
                cohort_id=cohort_id,
                source_csv=csv_path,
                allow_overwrite=args.new_cohort or args.allow_overwrite,
            )
        except FileExistsError as exc:
            raise SystemExit(str(exc)) from exc
        out = cohort_csv_path(repo, cohort_id)
        print(f"Frozen cohort {cohort_id}: {manifest['record_count']} records → {out}")
        print(f"Publication manifest → {repo / 'output/provenance/publication_manifest.json'}")

        if args.stamp_ssot:
            stamped = stamp_cohort_on_ssot(rows, cohort, cohort_id)
            if "cohort_id" not in fieldnames:
                fieldnames.append("cohort_id")
            _, manifest_path, _ = republish_ssot(
                repo,
                rows,
                fieldnames,
                csv_path=csv_path,
                validate=False,
            )
            print(f"Stamped {stamped} SSOT rows with cohort_id={cohort_id}")
            print(f"SSOT manifest → {manifest_path}")
        return

    out = args.out or (repo / "output" / "provenance" / "publication_cohort_v3.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    for row in cohort:
        row["cohort_id"] = cohort_id
    if cohort:
        cols = list(cohort[0].keys())
        if "cohort_id" not in cols:
            cols.append("cohort_id")
        with out.open("w", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(cohort)

    report = {
        "cohort_id": cohort_id,
        "source": str(csv_path),
        "input_rows": len(rows),
        "cohort_size": len(cohort),
        "criteria": {
            "gold_tier": True,
            "rc_complete": args.require_rc,
            "gold_span_gate": True,
            "min_evidence_score": args.min_evidence_score,
        },
        "output": str(out),
    }
    report_path = out.with_suffix(".report.json")
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Publication cohort: {len(cohort)}/{len(rows)} → {out}")


if __name__ == "__main__":
    main()
