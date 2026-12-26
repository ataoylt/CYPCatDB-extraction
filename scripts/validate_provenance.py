#!/usr/bin/env python3
"""Pre-publish provenance validation for PCYPCatDB SSOT."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate provenance SSOT integrity")
    parser.add_argument("--csv", type=Path, default=None, help="CSV to validate (default: canonical SSOT)")
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--strict", action="store_true", help="Exit non-zero on validation errors")
    parser.add_argument("--json-out", type=Path, default=None, help="Write report JSON to path")
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from provenance_ssot import resolve_production_csv
    from provenance_validate import validate_csv

    csv_path = resolve_production_csv(repo, args.csv)
    report = validate_csv(csv_path, repo_root=repo)

    print(f"Validated: {csv_path}")
    print(f"  rows: {report['total_rows']}")
    print(f"  span coverage: {report['evidence_span_coverage']:.1%}")
    print(f"  errors: {report['error_count']}")
    print(f"  warnings: {report['warning_count']}")

    if report["errors"]:
        print("\nErrors (first 20):")
        for err in report["errors"][:20]:
            print(f"  - {err}")
    if report["warnings"]:
        print("\nWarnings (first 10):")
        for warn in report["warnings"][:10]:
            print(f"  - {warn}")

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"\nReport → {args.json_out}")

    if args.strict and not report["ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
