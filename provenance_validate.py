"""
Provenance validation — pre-publish CI checks for SSOT dataset integrity.
"""

from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path
from typing import Any

from evidence_infrastructure import span_hash
from span_resolver import gold_span_gate, is_span_resolved, validate_span_slice

GOLD_ALLOWED_SECTIONS = frozenset({"Results", "Materials and Methods", "Abstract", "Data Availability"})


def _tier(row: dict[str, str]) -> str:
    return (row.get("gold_tier") or row.get("data_tier") or "").strip().lower()


def validate_rows(rows: list[dict[str, str]], *, repo_root: Path | None = None) -> dict[str, Any]:
    errors: list[str] = []
    warnings: list[str] = []

    ids = [((r.get("记录ID") or "").strip()) for r in rows]
    id_counts = Counter(i for i in ids if i)
    dup_ids = [i for i, c in id_counts.items() if c > 1]
    if dup_ids:
        errors.append(f"duplicate record_id: {dup_ids[:10]} (total {len(dup_ids)})")

    empty_id = sum(1 for i in ids if not i)
    if empty_id:
        errors.append(f"missing record_id on {empty_id} rows")

    resolved = 0
    gold_missing_span = 0
    for i, row in enumerate(rows):
        rid = row.get("记录ID") or f"row_{i}"
        pmid = (row.get("PubMed_ID") or "").strip()
        sf = (row.get("source_file") or "").strip()
        in_cohort = bool((row.get("cohort_id") or "").strip())

        if _tier(row) == "gold" and not (row.get("evidence_span") or "").strip():
            # Hard requirement only for frozen publication cohort; full-DB Gold is a warning.
            if in_cohort:
                errors.append(f"{rid}: gold cohort member requires evidence_span")
            else:
                gold_missing_span += 1

        if (row.get("publication_status") or "") == "publication_ready":
            status = (row.get("evidence_status") or "").strip()
            if status in ("", "pending", "rejected", "missing_source", "conflict"):
                errors.append(f"{rid}: publication_ready requires resolved evidence_status")

        if is_span_resolved(row):
            resolved += 1
            if not validate_span_slice(row):
                errors.append(f"{rid}: span_slice_mismatch")
            h = (row.get("evidence_span_hash") or "").strip()
            expected = span_hash(row.get("evidence_span") or "")
            if h and expected and h != expected:
                errors.append(f"{rid}: evidence_span_hash mismatch")

        if _tier(row) == "gold":
            ev = (row.get("evidence_type") or "").strip()
            if ev in ("In vitro", "In vivo"):
                section = (row.get("section_name") or "Unknown").strip()
                if section not in GOLD_ALLOWED_SECTIONS:
                    warnings.append(f"{rid}: gold {ev} section={section}")

        if sf and repo_root is not None:
            md = repo_root / "output" / "literature_from_pdf" / f"{Path(sf).stem}.md"
            if not md.is_file() and pmid:
                md = repo_root / "output" / "literature_from_pdf" / f"{pmid}.md"
            if not md.is_file():
                warnings.append(f"{rid}: missing MD for {sf}")

        ok, reason = gold_span_gate(row)
        if in_cohort and not ok:
            errors.append(f"{rid}: cohort member fails gold_span_gate ({reason})")

    if gold_missing_span:
        warnings.append(
            f"{gold_missing_span} non-cohort Gold records lack evidence_span "
            f"(candidates for curation; not blocking publication)"
        )

    coverage = round(resolved / len(rows), 4) if rows else 0.0
    return {
        "ok": len(errors) == 0,
        "total_rows": len(rows),
        "resolved_rows": resolved,
        "gold_missing_span": gold_missing_span,
        "evidence_span_coverage": coverage,
        "errors": errors,
        "warnings": warnings,
        "error_count": len(errors),
        "warning_count": len(warnings),
    }


def validate_csv(csv_path: Path, *, repo_root: Path | None = None) -> dict[str, Any]:
    with csv_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    report = validate_rows(rows, repo_root=repo_root)
    report["csv_path"] = str(csv_path)
    return report


def assert_valid_csv(csv_path: Path, *, repo_root: Path | None = None) -> dict[str, Any]:
    report = validate_csv(csv_path, repo_root=repo_root)
    if not report["ok"]:
        msg = "\n".join(report["errors"][:50])
        raise ValueError(f"Provenance validation failed ({report['error_count']} errors):\n{msg}")
    return report
