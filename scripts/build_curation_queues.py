#!/usr/bin/env python3
"""
Build curation queues from SSOT Gold gate failures.

  Queue A — Section Fix:     span resolved, section needs correction (highest ROI)
  Queue B — Span Recovery:   recoverable span_pending only (excludes D1/D2/D3/R)
  Queue C — Missing Source:  no MD / no source file

D1/D2/D3/R are built separately: scripts/build_provenance_curation_queues.py
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path

HIGH_VALUE_FAMILIES = ("CYP71", "CYP75", "CYP76", "CYP98", "CYP716", "CYP72", "CYP79")


def _tier(row: dict[str, str]) -> str:
    return (row.get("gold_tier") or row.get("data_tier") or "").strip().lower()


def _has_span(row: dict[str, str]) -> bool:
    return bool((row.get("evidence_span") or "").strip())


def _bad_section(row: dict[str, str]) -> bool:
    from span_resolver import normalize_section_name

    sec = normalize_section_name(str(row.get("section_name") or row.get("text_section") or ""))
    return sec in ("Unknown", "Introduction", "Discussion")


def _md_missing(row: dict[str, str], repo: Path) -> bool:
    from span_resolver import resolve_md_path

    pmid = str(row.get("PubMed_ID") or "").strip()
    sf = str(row.get("source_file") or "").strip()
    path = resolve_md_path(repo, sf, pmid)
    return path is None or not path.is_file()


def _span_recovery_priority(row: dict[str, str]) -> float:
    ev = (row.get("evidence_type") or "").strip()
    mass = (row.get("mass_check") or "").strip().lower()
    family = (row.get("cyp_family") or "").strip()

    score = 1.0
    if ev == "In vitro":
        score *= 4.0
    elif ev == "In vivo":
        score *= 3.0
    elif ev == "Pathway_inference":
        score *= 1.0
    else:
        score *= 1.5

    if mass == "pass":
        score *= 2.5

    if any(family.startswith(f) for f in HIGH_VALUE_FAMILIES):
        score *= 2.0
    elif family and family != "Unknown":
        score *= 1.3

    return score


def _queue_row(row: dict[str, str], queue: str, reason: str, priority: float = 0.0) -> dict[str, str]:
    return {
        **row,
        "curation_queue": queue,
        "queue_reason": reason,
        "queue_priority": f"{priority:.4f}",
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Build curation queues A/B/C")
    parser.add_argument("--csv", type=Path, default=None)
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, default=None)
    parser.add_argument("--gold-only", action="store_true", default=True)
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from provenance_curation import NO_LLM_RECOVERY_STATUSES
    from provenance_ssot import resolve_production_csv
    from span_resolver import gold_span_gate, normalize_section_name

    csv_path = resolve_production_csv(repo, args.csv)
    with csv_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))

    if args.gold_only:
        pool = [r for r in rows if _tier(r) == "gold"]
    else:
        pool = rows

    queue_a: list[dict[str, str]] = []
    queue_b: list[dict[str, str]] = []
    queue_c: list[dict[str, str]] = []

    for row in pool:
        rid = row.get("记录ID") or ""

        prov_status = (row.get("provenance_status") or "").strip()
        if prov_status in NO_LLM_RECOVERY_STATUSES:
            continue

        if _md_missing(row, repo):
            if not _has_span(row):
                queue_c.append(_queue_row(row, "C", "missing_md_or_source", priority=0.5))
            continue

        # Queue A: span exists but section needs fix (includes non-gate-blocking Pathway_inference)
        if _has_span(row) and _bad_section(row):
            sec = normalize_section_name(row.get("section_name") or "")
            ev = (row.get("evidence_type") or "").strip()
            pr = 5.0 if ev in ("In vitro", "In vivo") else 3.0
            queue_a.append(_queue_row(row, "A", f"section_fix:{sec}", priority=pr))
            continue

        ok, reason = gold_span_gate(row)
        if ok:
            continue

        if not _has_span(row) or reason.startswith("evidence_status:pending"):
            pr = _span_recovery_priority(row)
            queue_b.append(
                _queue_row(
                    row,
                    "B",
                    row.get("provenance_failure_reason") or reason or "span_unresolved",
                    priority=pr,
                )
            )
            continue

        queue_c.append(_queue_row(row, "C", reason or "other", priority=0.3))

    queue_b.sort(key=lambda r: float(r["queue_priority"]), reverse=True)

    out_dir = args.out_dir or (repo / "output" / "provenance" / "queues")
    out_dir.mkdir(parents=True, exist_ok=True)

    def _write(name: str, data: list[dict[str, str]]) -> Path:
        path = out_dir / f"{name}.csv"
        if not data:
            path.write_text("", encoding="utf-8")
            return path
        with path.open("w", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(data[0].keys()), extrasaction="ignore")
            writer.writeheader()
            writer.writerows(data)
        return path

    pa = _write("queue_a_section_fix", queue_a)
    pb = _write("queue_b_span_recovery", queue_b)
    pc = _write("queue_c_missing_source", queue_c)

    # gate stats
    gold = [r for r in rows if _tier(r) == "gold"]
    pass_n = sum(1 for r in gold if gold_span_gate(r)[0])

    report = {
        "source": str(csv_path),
        "gold_total": len(gold),
        "gold_gate_pass": pass_n,
        "gold_gate_fail": len(gold) - pass_n,
        "queues": {
            "A_section_fix": {
                "count": len(queue_a),
                "by_section": dict(Counter(normalize_section_name(r.get("section_name") or "") for r in queue_a)),
                "by_evidence_type": dict(Counter(r.get("evidence_type") for r in queue_a)),
                "file": str(pa),
            },
            "B_span_recovery": {
                "count": len(queue_b),
                "in_vitro": sum(1 for r in queue_b if (r.get("evidence_type") or "") == "In vitro"),
                "rc_complete": sum(1 for r in queue_b if (r.get("mass_check") or "").lower() == "pass"),
                "file": str(pb),
            },
            "C_missing_source": {
                "count": len(queue_c),
                "file": str(pc),
            },
        },
    }
    report_path = out_dir / "curation_queues.report.json"
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"Gold gate: {pass_n}/{len(gold)} pass")
    print(f"Queue A (section fix): {len(queue_a)} → {pa}")
    print(f"Queue B (span recovery): {len(queue_b)} → {pb}")
    print(f"Queue C (missing source): {len(queue_c)} → {pc}")
    print(f"Report → {report_path}")


if __name__ == "__main__":
    main()
