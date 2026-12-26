#!/usr/bin/env python3
"""Create a publication snapshot without unadmitted P450RDB candidate rows.

Scope is deliberately narrow: it removes only rows whose ``数据来源层`` is
``P450RDB_UNLINKED_CANDIDATE``.  These are the 175 unadmitted candidates in
the five-tier workbook, not the Event Master rows that have source evidence.
The source workbook and SQLite working database are never modified.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
from collections import Counter
from datetime import date
from pathlib import Path

from openpyxl import load_workbook
from openpyxl.utils import get_column_letter


ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path("/Users/yangliantao/Desktop/FIVE_TIER_GRADING_V1.xlsx")
OUTDIR = ROOT / "outputs" / "five_tier_grading_v1_p450rdb_candidates_removed_20261127"
OUT_XLSX = OUTDIR / "FIVE_TIER_GRADING_V1_P450RDB_UNLINKED_REMOVED.xlsx"
AUDIT_TSV = OUTDIR / "P450RDB_UNLINKED_REMOVAL_AUDIT.tsv"
SUMMARY_JSON = OUTDIR / "P450RDB_UNLINKED_REMOVAL_SUMMARY.json"

TARGET_SOURCE = "P450RDB_UNLINKED_CANDIDATE"
DATA_SHEETS = ("All_Records", "GOLD", "SILVER", "BRONZE", "ISOLATED", "EXCLUDED")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def data_rows(ws):
    """Yield (Excel row number, tuple) below the header until the used range."""
    for row_number in range(2, ws.max_row + 1):
        values = tuple(ws.cell(row_number, c).value for c in range(1, ws.max_column + 1))
        if any(value is not None for value in values):
            yield row_number, values


def set_summary(ws, total: int, by_tier: Counter) -> None:
    """Update only the published five-tier totals and percentages."""
    expected = {"GOLD", "SILVER", "BRONZE", "ISOLATED", "EXCLUDED"}
    found = {}
    for row in range(1, ws.max_row + 1):
        label = ws.cell(row, 1).value
        if label == "总行数":
            ws.cell(row, 2).value = total
        if label in expected:
            found[label] = row
    if set(found) != expected:
        raise RuntimeError(f"Summary tier rows unavailable: {found}")
    for tier, row in found.items():
        ws.cell(row, 2).value = by_tier[tier]
        ws.cell(row, 3).value = by_tier[tier] / total
        ws.cell(row, 3).number_format = "0.0%"


def main() -> None:
    if not SOURCE.exists():
        raise FileNotFoundError(SOURCE)
    OUTDIR.mkdir(parents=True, exist_ok=True)
    shutil.copy2(SOURCE, OUT_XLSX)

    wb = load_workbook(OUT_XLSX)
    if set(DATA_SHEETS).difference(wb.sheetnames):
        raise RuntimeError("Required data sheets are missing")

    all_ws = wb["All_Records"]
    headers = [all_ws.cell(1, c).value for c in range(1, all_ws.max_column + 1)]
    if "数据来源层" not in headers:
        raise RuntimeError("Source-layer column is missing")
    source_col = headers.index("数据来源层") + 1

    original_rows = list(data_rows(all_ws))
    removed = [(row, vals) for row, vals in original_rows if vals[source_col - 1] == TARGET_SOURCE]
    if len(original_rows) != 3124 or len(removed) != 175:
        raise RuntimeError(
            f"Unexpected source workbook scope: rows={len(original_rows)}, target={len(removed)}"
        )
    tier_col = headers.index("Quality_Tier") + 1
    type_col = headers.index("记录类型") + 1
    removed_by_tier = Counter(vals[tier_col - 1] for _, vals in removed)

    # Retain an independent audit export before rows are deleted from the snapshot.
    with AUDIT_TSV.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["source_excel_row", *headers])
        for row, values in removed:
            writer.writerow([row, *values])

    deleted_by_sheet = {}
    for sheet_name in DATA_SHEETS:
        ws = wb[sheet_name]
        sheet_headers = [ws.cell(1, c).value for c in range(1, ws.max_column + 1)]
        try:
            sheet_source_col = sheet_headers.index("数据来源层") + 1
        except ValueError as error:
            raise RuntimeError(f"{sheet_name}: source-layer column is missing") from error
        to_delete = [row for row, values in data_rows(ws) if values[sheet_source_col - 1] == TARGET_SOURCE]
        for row in reversed(to_delete):
            ws.delete_rows(row, 1)
        deleted_by_sheet[sheet_name] = len(to_delete)
        if ws.auto_filter.ref:
            ws.auto_filter.ref = f"A1:{get_column_letter(ws.max_column)}{ws.max_row}"

    if deleted_by_sheet != {
        "All_Records": 175,
        "GOLD": 0,
        "SILVER": 174,
        "BRONZE": 1,
        "ISOLATED": 0,
        "EXCLUDED": 0,
    }:
        raise RuntimeError(f"Unexpected removal distribution: {deleted_by_sheet}")

    final_rows = list(data_rows(wb["All_Records"]))
    final_by_tier = Counter(values[tier_col - 1] for _, values in final_rows)
    expected_final = Counter({"GOLD": 722, "SILVER": 785, "BRONZE": 814, "ISOLATED": 467, "EXCLUDED": 161})
    if len(final_rows) != 2949 or final_by_tier != expected_final:
        raise RuntimeError(f"Unexpected final scope: rows={len(final_rows)}, tiers={final_by_tier}")
    if any(values[source_col - 1] == TARGET_SOURCE for _, values in final_rows):
        raise RuntimeError("Target candidates remain in All_Records")
    if Counter(values[source_col - 1] for _, values in final_rows) != Counter({"EVENT_MASTER": 2661, "CORE_2124_NOT_IN_DB": 288}):
        raise RuntimeError("Non-target source layers changed")

    set_summary(wb["Summary"], len(final_rows), final_by_tier)
    wb.save(OUT_XLSX)

    # Re-open the final file so the reported counts are from the persisted snapshot.
    check = load_workbook(OUT_XLSX, read_only=True, data_only=False)
    check_ws = check["All_Records"]
    check_headers = [cell.value for cell in next(check_ws.iter_rows(min_row=1, max_row=1))]
    check_source_col = check_headers.index("数据来源层")
    check_tier_col = check_headers.index("Quality_Tier")
    persisted = list(check_ws.iter_rows(min_row=2, values_only=True))
    if len(persisted) != 2949 or any(row[check_source_col] == TARGET_SOURCE for row in persisted):
        raise RuntimeError("Persisted workbook verification failed")
    persisted_tiers = Counter(row[check_tier_col] for row in persisted)
    if persisted_tiers != expected_final:
        raise RuntimeError("Persisted tier totals differ")

    summary = {
        "operation": "Removed unadmitted P450RDB candidate rows from five-tier publication snapshot",
        "scope_rule": {"数据来源层": TARGET_SOURCE},
        "source_workbook": str(SOURCE),
        "source_workbook_sha256": sha256(SOURCE),
        "output_workbook": str(OUT_XLSX),
        "output_workbook_sha256": sha256(OUT_XLSX),
        "audit_tsv": str(AUDIT_TSV),
        "audit_tsv_sha256": sha256(AUDIT_TSV),
        "rows_before": len(original_rows),
        "rows_removed": len(removed),
        "rows_after": len(persisted),
        "removed_by_quality_tier": dict(removed_by_tier),
        "remaining_by_quality_tier": dict(persisted_tiers),
        "deleted_by_sheet": deleted_by_sheet,
        "retained_source_layers": dict(Counter(row[check_source_col] for row in persisted)),
        "source_workbook_modified": False,
        "sqlite_modified": False,
        "created_on": date.today().isoformat(),
    }
    SUMMARY_JSON.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
