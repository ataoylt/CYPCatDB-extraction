#!/usr/bin/env python3
"""Publish canonical provenance SSOT from a backfilled/enriched CSV."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Publish PCYPCatDB provenance SSOT")
    parser.add_argument("--source", type=Path, required=True, help="Source CSV (e.g. backfilled provenance)")
    parser.add_argument("--repo-root", type=Path, default=None)
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from provenance_ssot import publish_provenance_csv
    from provenance_validate import validate_csv

    report = validate_csv(args.source, repo_root=repo)
    print(
        f"Pre-publish validation: errors={report['error_count']} "
        f"warnings={report['warning_count']} coverage={report['evidence_span_coverage']:.1%}"
    )
    if report["errors"]:
        print("Validation errors (first 10):")
        for err in report["errors"][:10]:
            print(f"  - {err}")

    dest, manifest = publish_provenance_csv(args.source, repo)
    print(f"Published SSOT → {dest}")
    print(f"Manifest → {manifest}")


if __name__ == "__main__":
    main()
