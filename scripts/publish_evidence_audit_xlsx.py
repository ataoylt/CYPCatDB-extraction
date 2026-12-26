#!/usr/bin/env python3
"""Publish Evidence Audit v2.1 fields, 375-row audit, and QC summary to Excel."""

from __future__ import annotations

import csv
import json
import re
import shutil
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Any

import openpyxl
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

REPO = Path(__file__).resolve().parents[1]
SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
COHORT = REPO / "output/provenance/cohorts/PCYPCatDB-PUB-v2.csv"
QUEUE = REPO / "output/provenance/queues/queue_evidence_v2_experimental.csv"
QC_JSON = REPO / "output/provenance/releases/PCYPCatDB-PUB-v2.1_QC.json"
XLSX = Path.home() / "Desktop/PCYPCatDB-PUB-v2_release_table.xlsx"

ILLEGAL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")
AUDIT_FIELDS = (
    "original_evidence_type",
    "curated_evidence_type",
    "evidence_status",
    "evidence_status_detail",
    "evidence_level",
    "retrieved_span",
    "supporting_sentence",
    "span_confidence",
    "gold_evidence_class",
    "ml_benchmark_eligible",
)


def clean(value: Any) -> Any:
    return ILLEGAL.sub("", value) if isinstance(value, str) else value


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def add_or_update_columns(
    ws: openpyxl.worksheet.worksheet.Worksheet,
    by_id: dict[str, dict[str, str]],
) -> int:
    headers = [cell.value for cell in ws[1]]
    if "record_id" not in headers:
        return 0
    rid_col = headers.index("record_id") + 1
    field_cols: dict[str, int] = {}
    for field in AUDIT_FIELDS:
        if field in headers:
            field_cols[field] = headers.index(field) + 1
        else:
            col = ws.max_column + 1
            ws.cell(1, col, field)
            ws.cell(1, col).font = Font(bold=True)
            field_cols[field] = col
            headers.append(field)

    updated = 0
    for row_idx in range(2, ws.max_row + 1):
        rid = str(ws.cell(row_idx, rid_col).value or "").strip()
        source = by_id.get(rid)
        if source is None:
            continue
        for field, col in field_cols.items():
            ws.cell(row_idx, col, clean(source.get(field, "")))
        updated += 1
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(ws.max_column)}{ws.max_row}"
    return updated


def replace_sheet(
    wb: openpyxl.Workbook,
    name: str,
    headers: list[str],
    rows: list[list[Any]],
) -> openpyxl.worksheet.worksheet.Worksheet:
    if name in wb.sheetnames:
        del wb[name]
    ws = wb.create_sheet(name)
    ws.append(headers)
    for cell in ws[1]:
        cell.font = Font(bold=True)
    for row in rows:
        ws.append([clean(value) for value in row])
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(headers))}{len(rows) + 1}"
    return ws


def full_ssot_rows(
    rows: list[dict[str, str]], cohort_ids: set[str]
) -> tuple[list[str], list[list[str]]]:
    headers = [
        "record_id",
        "PMID",
        "in_pub_v2",
        "CYP name",
        "Plant species",
        "Substrate name",
        "Product name",
        "Substrate SMILES",
        "Product SMILES",
        "Reaction type",
        "data_tier",
        "gold_tier",
        *AUDIT_FIELDS,
        "span_match_method",
        "Evidence text",
        "sequence_confidence",
        "gold_sequence_eligible",
        "rc_label_complete",
    ]
    out: list[list[str]] = []
    for row in rows:
        rid = (row.get("记录ID") or "").strip()
        evidence_text = (
            row.get("evidence_span")
            or row.get("supporting_sentence")
            or row.get("evidence_claim")
            or ""
        )
        values = [
            rid,
            row.get("PubMed_ID", ""),
            "Y" if rid in cohort_ids else "",
            row.get("酶", ""),
            row.get("accepted_organism_name") or row.get("source_organism") or "",
            row.get("底物", ""),
            row.get("产物", ""),
            row.get("substrate_smiles", ""),
            row.get("product_smiles", ""),
            row.get("reaction_type", ""),
            row.get("data_tier", ""),
            row.get("gold_tier", ""),
            *[row.get(field, "") for field in AUDIT_FIELDS],
            row.get("span_match_method", ""),
            evidence_text,
            row.get("sequence_confidence", ""),
            row.get("gold_sequence_eligible", ""),
            row.get("rc_label_complete", ""),
        ]
        out.append(values)
    return headers, out


def main() -> None:
    rows = load_csv(SSOT)
    by_id = {(row.get("记录ID") or "").strip(): row for row in rows}
    cohort_ids = {
        (row.get("记录ID") or "").strip() for row in load_csv(COHORT)
    }
    queue_ids = {
        (row.get("记录ID") or "").strip() for row in load_csv(QUEUE)
    }
    qc = json.loads(QC_JSON.read_text(encoding="utf-8"))

    backup = XLSX.with_suffix(
        f".bak_{datetime.now().strftime('%Y%m%d_%H%M%S')}.xlsx"
    )
    shutil.copy2(XLSX, backup)
    wb = openpyxl.load_workbook(XLSX)

    updated: dict[str, int] = {}
    for name in ("PCYPCatDB-PUB-v2_release_table", "new_gold_added"):
        if name in wb.sheetnames:
            updated[name] = add_or_update_columns(wb[name], by_id)

    headers, table_rows = full_ssot_rows(rows, cohort_ids)
    replace_sheet(wb, "ssot_evidence_stratified", headers, table_rows)

    audit_headers = [
        "record_id",
        "PMID",
        "CYP name",
        "Substrate name",
        "Product name",
        *AUDIT_FIELDS,
        "data_tier",
        "gold_tier",
    ]
    audit_rows: list[list[str]] = []
    for row in rows:
        rid = (row.get("记录ID") or "").strip()
        if rid not in queue_ids:
            continue
        audit_rows.append(
            [
                rid,
                row.get("PubMed_ID", ""),
                row.get("酶", ""),
                row.get("底物", ""),
                row.get("产物", ""),
                *[row.get(field, "") for field in AUDIT_FIELDS],
                row.get("data_tier", ""),
                row.get("gold_tier", ""),
            ]
        )
    audit_ws = replace_sheet(wb, "evidence_audit_375", audit_headers, audit_rows)
    status_col = audit_headers.index("evidence_status") + 1
    fills = {
        "verified_span": "C6EFCE",
        "retrieved_span": "FFF2CC",
        "pathway_inferred": "D9EAF7",
        "no_direct_evidence": "E7E6E6",
        "unresolved": "F4CCCC",
    }
    for row_idx in range(2, audit_ws.max_row + 1):
        value = str(audit_ws.cell(row_idx, status_col).value or "")
        color = fills.get(value)
        if color:
            audit_ws.cell(row_idx, status_col).fill = PatternFill(
                "solid", fgColor=color
            )

    metrics = [
        ("dataset", qc["dataset"]),
        ("generated_at", qc["generated_at"]),
        ("total_catalytic_events", qc["total_catalytic_events"]),
        ("sequence_available", qc["sequence_available"]),
        ("gold_events", qc["gold_events"]),
        ("direct_evidence_supported", qc["direct_evidence_supported"]),
        ("retrieved_span_pending_review", qc["retrieved_span_pending_review"]),
        ("pathway_inferred", qc["pathway_inferred"]),
        ("expression_association", qc["expression_association"]),
        ("review_only", qc["review_only"]),
        ("no_direct_evidence", qc["no_direct_evidence"]),
        ("unresolved", qc["unresolved"]),
        ("both_smiles_available", qc["both_smiles_available"]),
        ("reaction_center_complete", qc["reaction_center_complete"]),
        ("gold_sequence_eligible", qc["gold_sequence_eligible"]),
        ("Gold-E", qc["gold_evidence_class"].get("Gold-E", 0)),
        ("Gold-P", qc["gold_evidence_class"].get("Gold-P", 0)),
        ("Gold-U", qc["gold_evidence_class"].get("Gold-U", 0)),
        ("ml_benchmark_eligible", qc["ml_benchmark_eligible"]),
    ]
    replace_sheet(
        wb,
        "PUB-v2.1_QC_summary",
        ["metric", "count_or_value"],
        [[key, value] for key, value in metrics],
    )

    wb.save(XLSX)
    print(f"XLSX → {XLSX}")
    print(f"backup → {backup}")
    print(f"main/new Gold rows updated → {updated}")
    print(f"ssot_evidence_stratified → {len(table_rows)} rows")
    print(f"evidence_audit_375 → {len(audit_rows)} rows")


if __name__ == "__main__":
    main()
