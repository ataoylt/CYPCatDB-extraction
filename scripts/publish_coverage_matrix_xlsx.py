#!/usr/bin/env python3
"""Publish evidence_level_code + Evidence Coverage Matrix into the desktop Excel."""

from __future__ import annotations

import csv
import json
import re
import shutil
from datetime import datetime
from pathlib import Path
from typing import Any

import openpyxl
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

REPO = Path(__file__).resolve().parents[1]
SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
MATRIX_JSON = REPO / "output/provenance/releases/PCYPCatDB-PUB-v2.1_evidence_coverage_matrix.json"
XLSX = Path.home() / "Desktop/PCYPCatDB-PUB-v2_release_table.xlsx"

TIERS = ("Gold", "Silver", "Bronze", "Quarantine", "Special")
E_LEVELS = ("E3", "E2", "E1", "E0")
ILLEGAL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")
E_FILL = {"E3": "C6EFCE", "E2": "FFF2CC", "E1": "D9EAF7", "E0": "F4CCCC"}


def clean(value: Any) -> Any:
    return ILLEGAL.sub("", value) if isinstance(value, str) else value


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def add_level_col(ws, by_id: dict[str, dict[str, str]]) -> int:
    headers = [c.value for c in ws[1]]
    if "record_id" not in headers:
        return 0
    rid_col = headers.index("record_id") + 1
    if "evidence_level_code" in headers:
        col = headers.index("evidence_level_code") + 1
    else:
        col = ws.max_column + 1
        ws.cell(1, col, "evidence_level_code").font = Font(bold=True)
    updated = 0
    for row_idx in range(2, ws.max_row + 1):
        rid = str(ws.cell(row_idx, rid_col).value or "").strip()
        src = by_id.get(rid)
        if not src:
            continue
        code = src.get("evidence_level_code", "")
        cell = ws.cell(row_idx, col, code)
        if code in E_FILL:
            cell.fill = PatternFill("solid", fgColor=E_FILL[code])
        updated += 1
    ws.auto_filter.ref = f"A1:{get_column_letter(ws.max_column)}{ws.max_row}"
    return updated


def replace_sheet(wb, name, headers, rows):
    if name in wb.sheetnames:
        del wb[name]
    ws = wb.create_sheet(name)
    ws.append(headers)
    for c in ws[1]:
        c.font = Font(bold=True)
    for row in rows:
        ws.append([clean(v) for v in row])
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(headers))}{len(rows) + 1}"
    return ws


def main() -> None:
    rows = load_csv(SSOT)
    by_id = {(r.get("记录ID") or "").strip(): r for r in rows}
    matrix = json.loads(MATRIX_JSON.read_text(encoding="utf-8"))

    backup = XLSX.with_suffix(f".bak_{datetime.now().strftime('%Y%m%d_%H%M%S')}.xlsx")
    shutil.copy2(XLSX, backup)
    wb = openpyxl.load_workbook(XLSX)

    touched = {}
    for name in ("PCYPCatDB-PUB-v2_release_table", "new_gold_added",
                 "ssot_evidence_stratified", "evidence_audit_375"):
        if name in wb.sheetnames:
            touched[name] = add_level_col(wb[name], by_id)

    span = matrix["span_coverage_matrix"]
    lvl = matrix["tier_by_evidence_level"]
    headers = ["data_tier", "total", "with_span", "without_span", "with_span_pct",
               "E3", "E2", "E1", "E0"]
    body = []
    for tier in TIERS:
        s = span[tier]
        e = lvl[tier]
        body.append([tier, s["total"], s["with_span"], s["without_span"],
                     s["with_span_pct"], e["E3"], e["E2"], e["E1"], e["E0"]])
    totals = matrix["evidence_level_totals"]
    body.append(["TOTAL", matrix["total_events"],
                 sum(span[t]["with_span"] for t in TIERS),
                 sum(span[t]["without_span"] for t in TIERS), "",
                 totals["E3"], totals["E2"], totals["E1"], totals["E0"]])
    ws = replace_sheet(wb, "evidence_coverage_matrix", headers, body)
    # append definitions
    ws.append([])
    ws.append(["evidence level", "definition"])
    for code, desc in matrix["evidence_level_definition"].items():
        ws.append([code, desc])

    wb.save(XLSX)
    print(f"XLSX -> {XLSX}")
    print(f"backup -> {backup}")
    print(f"level col updated -> {touched}")


if __name__ == "__main__":
    main()
