#!/usr/bin/env python3
"""
向桌面 PCYPCatDB-PUB-v2_release_table.xlsx 追加/刷新全库分层工作表
'ssot_evidence_stratified'（3538 条），暴露 evidence_status / evidence_level
以及关键化学、序列、tier 字段，供筛选。带时间戳备份。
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
COHORT = REPO / "output/provenance/cohorts/PCYPCatDB-PUB-v2.csv"
XLSX = Path.home() / "Desktop/PCYPCatDB-PUB-v2_release_table.xlsx"
SHEET = "ssot_evidence_stratified"

_ILLEGAL = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def _clean(v):
    return _ILLEGAL.sub("", v) if isinstance(v, str) else v


def _fasta_len(raw: str) -> int:
    if not raw:
        return 0
    return sum(
        len(re.sub(r"[^A-Za-z*]", "", ln))
        for ln in raw.replace("\r", "").split("\n")
        if ln.strip() and not ln.strip().startswith(">")
    )


def _evidence_text(row: dict[str, str]) -> str:
    for key in ("evidence_span", "supporting_sentence", "evidence_claim", "ai_notes"):
        val = (row.get(key) or "").strip()
        if val:
            if key == "ai_notes":
                val = re.sub(r"^(ation;\s*)+", "", val, flags=re.I)
                val = re.sub(r";?\s*evidence_v2:no_direct_span:.*$", "", val).strip()
            return val.strip()
    return ""


COLS = [
    ("record_id", lambda r: r.get("记录ID", "")),
    ("PMID", lambda r: r.get("PubMed_ID", "")),
    ("in_pub_v2", None),  # filled later
    ("CYP name", lambda r: r.get("酶", "")),
    ("Plant species", lambda r: r.get("accepted_organism_name") or r.get("source_organism") or ""),
    ("Substrate name", lambda r: r.get("底物", "")),
    ("Product name", lambda r: r.get("产物", "")),
    ("Substrate SMILES", lambda r: r.get("substrate_smiles", "")),
    ("Product SMILES", lambda r: r.get("product_smiles", "")),
    ("Reaction type", lambda r: r.get("reaction_type", "")),
    ("data_tier", lambda r: r.get("data_tier", "")),
    ("gold_tier", lambda r: r.get("gold_tier", "")),
    ("evidence_type", lambda r: r.get("evidence_type", "")),
    ("evidence_status", lambda r: r.get("evidence_status", "")),
    ("evidence_level", lambda r: r.get("evidence_level", "")),
    ("span_match_method", lambda r: r.get("span_match_method", "")),
    ("Evidence text", _evidence_text),
    ("sequence_confidence", lambda r: r.get("sequence_confidence", "")),
    ("gold_sequence_eligible", lambda r: r.get("gold_sequence_eligible", "")),
    ("sequence_len_aa", lambda r: str(_fasta_len(r.get("enzyme_fasta") or ""))),
]


def main() -> None:
    import openpyxl
    from openpyxl.styles import Font

    rows = list(csv.DictReader(SSOT.open(encoding="utf-8-sig")))
    cohort = {
        (r.get("记录ID") or "").strip()
        for r in csv.DictReader(COHORT.open(encoding="utf-8-sig"))
    }

    bak = XLSX.with_suffix(f".bak_{datetime.now().strftime('%Y%m%d_%H%M%S')}.xlsx")
    shutil.copy2(XLSX, bak)

    wb = openpyxl.load_workbook(XLSX)
    if SHEET in wb.sheetnames:
        del wb[SHEET]
    ws = wb.create_sheet(SHEET)

    headers = [c[0] for c in COLS]
    ws.append(headers)
    for cell in ws[1]:
        cell.font = Font(bold=True)

    for r in rows:
        rid = (r.get("记录ID") or "").strip()
        out = []
        for name, fn in COLS:
            if name == "in_pub_v2":
                out.append("Y" if rid in cohort else "")
            else:
                out.append(_clean(fn(r)))
        ws.append(out)

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{openpyxl.utils.get_column_letter(len(headers))}{len(rows)+1}"

    wb.save(XLSX)
    print(f"XLSX → {XLSX}")
    print(f"backup → {bak}")
    print(f"sheet '{SHEET}': {len(rows)} rows, {len(headers)} cols")


if __name__ == "__main__":
    main()
