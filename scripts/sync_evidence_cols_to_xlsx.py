#!/usr/bin/env python3
"""
把 SSOT 的 evidence_status / evidence_level（以及刷新后的 Evidence text）
按 record_id 同步进桌面 PCYPCatDB-PUB-v2_release_table.xlsx 的数据工作表。

在 'Evidence text' 列后插入两列；主表与 new_gold_added 都处理。带时间戳备份。
"""

from __future__ import annotations

import csv
import re
import shutil
import sys
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
XLSX = Path.home() / "Desktop/PCYPCatDB-PUB-v2_release_table.xlsx"

_ILLEGAL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")
NEW_COLS = ["evidence_status", "evidence_level"]
DATA_SHEETS = ("PCYPCatDB-PUB-v2_release_table", "new_gold_added")


def _clean(v):
    return _ILLEGAL.sub("", v) if isinstance(v, str) else v


def _evidence_text(row: dict[str, str]) -> str:
    for key in ("evidence_span", "supporting_sentence", "evidence_claim", "ai_notes"):
        val = (row.get(key) or "").strip()
        if val:
            if key == "ai_notes":
                val = re.sub(r"^(ation;\s*)+", "", val, flags=re.I)
                val = re.sub(r"\s*;\s*section=unknown\s*$", "", val, flags=re.I)
                val = re.sub(r";?\s*evidence_v2:no_direct_span:.*$", "", val).strip()
            return val.strip()
    return ""


def main() -> None:
    import openpyxl

    ssot = {
        (r.get("记录ID") or "").strip(): r
        for r in csv.DictReader(SSOT.open(encoding="utf-8-sig"))
    }

    bak = XLSX.with_suffix(f".bak_{datetime.now().strftime('%Y%m%d_%H%M%S')}.xlsx")
    shutil.copy2(XLSX, bak)

    wb = openpyxl.load_workbook(XLSX)
    stats = {}
    for sheet in DATA_SHEETS:
        if sheet not in wb.sheetnames:
            continue
        ws = wb[sheet]
        header = [c.value for c in ws[1]]
        if "record_id" not in header:
            continue
        rid_idx = header.index("record_id")

        # skip if already synced
        if all(c in header for c in NEW_COLS):
            insert_at = header.index(NEW_COLS[0]) + 1
            already = True
        else:
            ev_idx = header.index("Evidence text") if "Evidence text" in header else len(header) - 1
            insert_at = ev_idx + 2  # 1-based col after Evidence text
            ws.insert_cols(insert_at, amount=len(NEW_COLS))
            for j, name in enumerate(NEW_COLS):
                ws.cell(row=1, column=insert_at + j, value=name)
            already = False

        et_col = header.index("Evidence text") + 1 if "Evidence text" in header else None
        filled = 0
        for row in ws.iter_rows(min_row=2):
            rid = str(row[rid_idx].value or "").strip()
            src = ssot.get(rid)
            if not src:
                continue
            for j, name in enumerate(NEW_COLS):
                ws.cell(row=row[0].row, column=insert_at + j, value=_clean(src.get(name, "")))
            if et_col:
                ws.cell(row=row[0].row, column=et_col, value=_clean(_evidence_text(src)))
            filled += 1
        stats[sheet] = {"rows": filled, "reused_cols": already}

    wb.save(XLSX)
    print(f"XLSX → {XLSX}")
    print(f"backup → {bak}")
    for s, v in stats.items():
        print(f"  {s}: filled {v['rows']} rows (cols_existed={v['reused_cols']})")


if __name__ == "__main__":
    main()
