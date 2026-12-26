#!/usr/bin/env python3
"""
Backfill v3 evidence provenance for all extracted rows in a pipeline CSV.

Usage:
  python scripts/backfill_evidence_spans.py \\
    --csv /path/to/PlantCYP_服务器与周六合并主表.csv \\
    --repo-root /path/to/plant_cyp450_crew \\
    --out output/reactions_with_provenance.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path


def _repo_root_from_here() -> Path:
    return Path(__file__).resolve().parents[1]


def backfill_csv(
    csv_path: Path,
    repo_root: Path,
    *,
    limit: int = 0,
) -> tuple[list[dict[str, str]], dict[str, object]]:
    if str(repo_root) not in sys.path:
        sys.path.insert(0, str(repo_root))

    from span_resolver import (
        PROVENANCE_COLS,
        attach_evidence_span,
        gold_span_gate,
        is_span_resolved,
        stratified_span_report,
    )

    with csv_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))

    if limit > 0:
        rows = rows[:limit]

    method_counts: Counter[str] = Counter()
    resolved = 0
    gold_pass = 0
    gold_total = 0

    for row in rows:
        attach_evidence_span(row, repo_root=repo_root)
        method = (row.get("span_match_method") or "unresolved").strip()
        method_counts[method] += 1
        if is_span_resolved(row):
            resolved += 1
        tier = (row.get("gold_tier") or row.get("data_tier") or "").strip().lower()
        if tier == "gold":
            gold_total += 1
            if gold_span_gate(row)[0]:
                gold_pass += 1

    stratified = stratified_span_report(rows)
    report: dict[str, object] = {
        "input_csv": str(csv_path),
        "repo_root": str(repo_root),
        "total_rows": len(rows),
        "resolved_rows": resolved,
        "resolved_rate": round(resolved / len(rows), 4) if rows else 0.0,
        "span_match_method": dict(method_counts),
        "gold_rows": gold_total,
        "gold_span_pass": gold_pass,
        "gold_span_pass_rate": round(gold_pass / gold_total, 4) if gold_total else 0.0,
        "provenance_columns": list(PROVENANCE_COLS),
        **stratified,
    }
    return rows, report


def write_csv(rows: list[dict[str, str]], out_path: Path) -> None:
    if not rows:
        out_path.write_text("", encoding="utf-8")
        return
    fieldnames: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for key in row.keys():
            if key not in seen:
                seen.add(key)
                fieldnames.append(key)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_summary_md(report: dict[str, object], out_path: Path) -> None:
    lines = [
        "# Evidence Span Backfill Report",
        "",
        f"- **Total rows**: {report.get('total_rows')}",
        f"- **Resolved**: {report.get('resolved_rows')} ({float(report.get('resolved_rate', 0)):.1%})",
        f"- **Gold span pass**: {report.get('gold_span_pass')}/{report.get('gold_rows')} "
        f"({float(report.get('gold_span_pass_rate', 0)):.1%})",
        "",
        "## By tier",
        "",
        "| Tier | Total | Resolved | Rate | Gold gate pass |",
        "|------|------:|---------:|-----:|---------------:|",
    ]
    by_tier = report.get("by_tier") or {}
    for tier in sorted(by_tier.keys()):
        b = by_tier[tier]
        lines.append(
            f"| {tier} | {b['total']} | {b['resolved']} | {float(b['resolved_rate']):.1%} | {b['gold_span_pass']} |"
        )
    lines.extend(["", "## By evidence_type", "", "| Evidence | Total | Resolved | Rate | Gold gate pass |", "|----------|------:|---------:|-----:|---------------:|"])
    by_ev = report.get("by_evidence_type") or {}
    for ev in sorted(by_ev.keys()):
        b = by_ev[ev]
        lines.append(
            f"| {ev} | {b['total']} | {b['resolved']} | {float(b['resolved_rate']):.1%} | {b['gold_span_pass']} |"
        )
    failures = int(report.get("gold_span_failure_count") or 0)
    lines.extend(["", f"## Gold failures (sample of {failures})", ""])
    for item in (report.get("gold_span_failures") or [])[:20]:
        lines.append(
            f"- `{item.get('记录ID')}` {item.get('酶')} {item.get('底物')}→{item.get('产物')}: **{item.get('reason')}**"
        )
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Backfill v3 evidence spans for all extracted rows")
    parser.add_argument("--csv", type=Path, required=True, help="Input pipeline/master CSV")
    parser.add_argument("--repo-root", type=Path, default=None, help="plant_cyp450_crew root")
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Output CSV with provenance columns",
    )
    parser.add_argument("--report", type=Path, default=None, help="JSON report path")
    parser.add_argument("--summary", type=Path, default=None, help="Markdown summary path")
    parser.add_argument("--limit", type=int, default=0, help="Process first N rows only (0=all)")
    args = parser.parse_args()

    repo_root = args.repo_root or _repo_root_from_here()
    out_path = args.out or (repo_root / "output" / "reactions_with_provenance.csv")
    report_path = args.report or (repo_root / "output" / "evidence_span_backfill.report.json")
    summary_path = args.summary or (repo_root / "output" / "evidence_span_backfill.summary.md")

    rows, report = backfill_csv(args.csv, repo_root, limit=args.limit)
    write_csv(rows, out_path)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    write_summary_md(report, summary_path)

    print(f"Wrote {len(rows)} rows → {out_path}")
    print(f"Resolved: {report['resolved_rows']}/{report['total_rows']} ({report['resolved_rate']:.1%})")
    print(f"Gold span pass: {report['gold_span_pass']}/{report['gold_rows']} ({report['gold_span_pass_rate']:.1%})")
    print(f"Report → {report_path}")
    print(f"Summary → {summary_path}")


if __name__ == "__main__":
    main()
