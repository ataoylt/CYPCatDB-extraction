#!/usr/bin/env python3
"""
PCYPCatDB two-dimensional evidence model.

Dimension 1 (evidence strength, orthogonal to data quality):
  E3 direct catalytic verification   (verified span + direct/heterologous/in-vivo assay)
  E2 experimental correlation        (retrieved span pending review, expression association,
                                       or review-cited direct statement)
  E1 indirect inference              (pathway inference / review-only without span)
  E0 no supporting evidence          (unresolved / unsupported)

Dimension 2 (data completeness): data_tier (Gold/Silver/Bronze/Quarantine/Special).

Adds `evidence_level_code`, emits the Evidence Coverage Matrix (data_tier x evidence),
and writes JSON + Markdown reports. Data tier / Gold membership is never modified.
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
OUT_DIR = REPO / "output/provenance/releases"

TIERS = ("Gold", "Silver", "Bronze", "Quarantine", "Special")
E_LEVELS = ("E3", "E2", "E1", "E0")
E_DEFINITION = {
    "E3": "direct catalytic verification (verified span + direct/heterologous/in-vivo assay)",
    "E2": "experimental correlation (retrieved span pending review / expression association / review-cited)",
    "E1": "indirect inference (pathway inference / review-only)",
    "E0": "no supporting evidence (unresolved / unsupported)",
}
DIRECT_TYPES = {
    "direct_in_vitro",
    "heterologous_validation",
    "in_vivo_metabolic_validation",
}


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    cols: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for key in row:
            if key not in seen:
                seen.add(key)
                cols.append(key)
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def evidence_level_code(row: dict[str, str]) -> str:
    status = (row.get("evidence_status") or "").strip()
    curated = (row.get("curated_evidence_type") or "").strip()
    if status == "verified_span":
        if curated in DIRECT_TYPES:
            return "E3"
        return "E2"
    if status == "retrieved_span":
        return "E2"
    if curated == "expression_association":
        return "E2"
    if status == "pathway_inferred" or curated in ("pathway_inference", "review_only"):
        return "E1"
    return "E0"


def build_matrix(rows: list[dict[str, str]]) -> dict[str, Any]:
    def has_span(row: dict[str, str]) -> bool:
        return bool((row.get("evidence_span") or "").strip())

    span_matrix: dict[str, dict[str, int]] = {}
    tier_by_level: dict[str, dict[str, int]] = {}
    for tier in TIERS:
        subset = [r for r in rows if (r.get("data_tier") or "") == tier]
        with_span = sum(has_span(r) for r in subset)
        span_matrix[tier] = {
            "total": len(subset),
            "with_span": with_span,
            "without_span": len(subset) - with_span,
            "with_span_pct": round(100 * with_span / len(subset), 1) if subset else 0.0,
        }
        level_counts = Counter(r.get("evidence_level_code") for r in subset)
        tier_by_level[tier] = {lv: level_counts.get(lv, 0) for lv in E_LEVELS}

    return {
        "dataset": "PCYPCatDB-PUB-v2.1",
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "total_events": len(rows),
        "span_coverage_matrix": span_matrix,
        "tier_by_evidence_level": tier_by_level,
        "evidence_level_totals": {
            lv: sum(r.get("evidence_level_code") == lv for r in rows) for lv in E_LEVELS
        },
        "evidence_level_definition": E_DEFINITION,
    }


def write_reports(matrix: dict[str, Any]) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "PCYPCatDB-PUB-v2.1_evidence_coverage_matrix.json").write_text(
        json.dumps(matrix, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    span = matrix["span_coverage_matrix"]
    lvl = matrix["tier_by_evidence_level"]
    lines = [
        "# PCYPCatDB-PUB-v2.1 Evidence Coverage Matrix",
        "",
        f"- Generated: {matrix['generated_at']}",
        f"- Total literature-derived events: {matrix['total_events']}",
        "- Two orthogonal dimensions: evidence strength (E0-E3) x data completeness (tier).",
        "",
        "## Span coverage by tier",
        "",
        "| Data tier | Total | With span | Without span | With span % |",
        "|---|---:|---:|---:|---:|",
    ]
    for tier in TIERS:
        cell = span[tier]
        lines.append(
            f"| {tier} | {cell['total']} | {cell['with_span']} | "
            f"{cell['without_span']} | {cell['with_span_pct']} |"
        )
    lines += [
        "",
        "## Evidence level x data tier",
        "",
        "| Data tier | E3 | E2 | E1 | E0 |",
        "|---|---:|---:|---:|---:|",
    ]
    for tier in TIERS:
        cell = lvl[tier]
        lines.append(
            f"| {tier} | {cell['E3']} | {cell['E2']} | {cell['E1']} | {cell['E0']} |"
        )
    totals = matrix["evidence_level_totals"]
    lines += [
        "",
        "## Evidence level totals",
        "",
        "| Level | Count | Definition |",
        "|---|---:|---|",
    ]
    for lv in E_LEVELS:
        lines.append(f"| {lv} | {totals[lv]} | {E_DEFINITION[lv]} |")
    lines += [
        "",
        "## Interpretation",
        "",
        "- Evidence is no longer a Gold-only property: every tier now carries an explicit "
        "evidence strength code.",
        "- `Gold + E0/E1` marks records that are field-complete but evidence-weak — the true "
        "audit backlog, not a data gap.",
        "- Records are retained with uncertainty labels rather than deleted, matching an "
        "evidence-aware database design.",
        "",
    ]
    (OUT_DIR / "PCYPCatDB-PUB-v2.1_evidence_coverage_matrix.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()

    rows = load_csv(SSOT)
    for row in rows:
        row["evidence_level_code"] = evidence_level_code(row)

    matrix = build_matrix(rows)
    print(json.dumps(matrix["span_coverage_matrix"], ensure_ascii=False, indent=2))
    print(json.dumps(matrix["tier_by_evidence_level"], ensure_ascii=False, indent=2))
    print(json.dumps(matrix["evidence_level_totals"], ensure_ascii=False, indent=2))

    if not args.apply:
        print("(dry-run; add --apply to write SSOT + reports)")
        return

    backup = SSOT.with_name(
        f"{SSOT.stem}.bak_ematrix_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv"
    )
    shutil.copy2(SSOT, backup)
    write_csv(SSOT, rows)
    write_reports(matrix)
    print(f"SSOT -> {SSOT}")
    print(f"backup -> {backup}")
    print(f"reports -> {OUT_DIR}/PCYPCatDB-PUB-v2.1_evidence_coverage_matrix.*")


if __name__ == "__main__":
    main()
