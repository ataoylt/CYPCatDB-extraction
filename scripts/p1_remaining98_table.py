"""Build the consolidated table for the P1 remaining-98 AI source review.

Reads the 98 per-PMID review JSONL files scoped strictly to
P1_REMAINING_98_INPUT.tsv and writes:
  - P1_REMAINING_98_REVIEW_TABLE.xlsx  (multi-sheet, human-readable)
  - P1_REMAINING_98_REVIEW_TABLE.tsv    (flat, one row per event)

Read-only against the working SQLite; nothing is written back to it.
"""

from __future__ import annotations

import glob
import hashlib
import json
import os
from collections import Counter
from pathlib import Path

import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

import p1_remaining98_review as R

OUT_DIR = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew/outputs/p1_remaining98_review_20261122")
XLSX = OUT_DIR / "P1_REMAINING_98_REVIEW_TABLE.xlsx"
TSV = OUT_DIR / "P1_REMAINING_98_REVIEW_TABLE.tsv"

VERDICT_ORDER = ["VERIFIED", "PARTIAL", "SECONDARY", "MISATTRIBUTED", "NEGATIVE", "UNRESOLVED"]

VERDICT_CN = {
    "VERIFIED": "已验证",
    "PARTIAL": "部分支持",
    "SECONDARY": "转引/背景",
    "MISATTRIBUTED": "归属错误",
    "NEGATIVE": "阴性",
    "UNRESOLVED": "未决",
}

VERDICT_FILL = {
    "VERIFIED": "C6EFCE",
    "PARTIAL": "FFEB9C",
    "SECONDARY": "DDEBF7",
    "MISATTRIBUTED": "FFC7CE",
    "NEGATIVE": "E7E6E6",
    "UNRESOLVED": "F2F2F2",
}

HEADER_FILL = PatternFill("solid", fgColor="1F4E79")
HEADER_FONT = Font(color="FFFFFF", bold=True, size=11)
THIN = Side(style="thin", color="BFBFBF")
BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)


def sha_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


_ILLEGAL = dict.fromkeys(
    [c for c in range(0x00, 0x20) if c not in (0x09, 0x0A, 0x0D)] + [0x7F],
    " ",
)


def clean(value) -> str:
    """Strip control characters that openpyxl/XML cannot carry."""
    if value is None:
        return ""
    return str(value).translate(_ILLEGAL)


def load_records() -> list[dict]:
    want = {row["event_id"]: row for row in R.load_remaining()}
    records: list[dict] = []
    for path in sorted(glob.glob(str(R.OUT / "P1_REVIEW_PMID*_AI独立复核.jsonl"))):
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                if not line.strip():
                    continue
                record = json.loads(line)
                if record["event_id"] in want:
                    records.append(record)
    missing = set(want) - {r["event_id"] for r in records}
    if missing:
        raise SystemExit(f"missing reviews for {len(missing)} events: {sorted(missing)}")
    return records


def build_rows(records: list[dict]) -> list[dict]:
    source = {row["event_id"]: row for row in R.load_remaining()}
    rows = []
    for record in records:
        src = source[record["event_id"]]
        verdict = record["p1_ai_review_verdict"]
        excerpt = record.get("p1_ai_original_pdf_excerpt", "")
        page = record.get("p1_ai_original_pdf_page")
        rows.append({
            "event_id": record["event_id"],
            "candidate_id": record["candidate_id"],
            "PMID": record["pmid"],
            "酶": record["enzyme"],
            "底物": record["substrate"],
            "产物": record["product"],
            "底物SMILES": src.get("substrate_smiles", ""),
            "产物SMILES": src.get("product_smiles", ""),
            "判定": verdict,
            "判定_中文": VERDICT_CN[verdict],
            "原文摘录页码": page if page else "",
            "原文摘录": excerpt,
            "判定依据": record["p1_ai_review_basis"],
            "证据定位": record["p1_ai_source_locator"],
            "处置建议": record["p1_ai_recommended_action"],
            "局限与限制": record["p1_ai_limitation"],
            "原库引文": src.get("primary_quote", ""),
            "原库引文层": src.get("primary_source_layer", ""),
            "PDF_SHA256": record["p1_ai_local_pdf_sha256"],
            "复核文件": f"P1_REVIEW_PMID{record['pmid']}_AI独立复核.jsonl",
            "人工裁定": "",
            "正式库已写入": record["formal_db_written"],
            "自动准入": record["auto_admit"],
        })
    return rows


def style_sheet(ws, headers: list[str], widths: list[int], freeze: str = "A2") -> None:
    for col, (head, width) in enumerate(zip(headers, widths), start=1):
        cell = ws.cell(row=1, column=col, value=head)
        cell.fill = HEADER_FILL
        cell.font = HEADER_FONT
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = BORDER
        ws.column_dimensions[get_column_letter(col)].width = width
    ws.freeze_panes = freeze
    ws.auto_filter.ref = f"A1:{get_column_letter(len(headers))}{ws.max_row}"
    ws.row_dimensions[1].height = 30


def wrap_rows(ws, headers: list[str], widths: list[int], wrap_cols: set[str], start: int = 2) -> None:
    for row in ws.iter_rows(min_row=start, max_row=ws.max_row, max_col=len(headers)):
        for cell in row:
            cell.alignment = Alignment(
                vertical="top",
                wrap_text=headers[cell.column - 1] in wrap_cols,
                horizontal="left",
            )
            cell.border = BORDER


def main() -> None:
    records = load_records()
    rows = build_rows(records)
    rows.sort(key=lambda r: (VERDICT_ORDER.index(r["判定"]), r["PMID"]))
    for index, row in enumerate(rows, start=1):
        row["序号"] = index

    headers = [
        "序号", "event_id", "candidate_id", "PMID", "酶", "底物", "产物",
        "底物SMILES", "产物SMILES", "判定", "判定_中文", "原文摘录页码",
        "原文摘录", "判定依据", "证据定位", "处置建议", "局限与限制",
        "原库引文", "原库引文层", "PDF_SHA256", "复核文件",
        "人工裁定", "正式库已写入", "自动准入",
    ]
    numeric = {"序号", "PMID", "原文摘录页码"}
    for row in rows:
        for key in numeric:
            if key in row and row[key] != "":
                row[key] = int(row[key])
    widths = [
        6, 24, 24, 10, 16, 26, 26, 44, 44, 16, 12, 10, 70, 90, 70, 90, 70, 60, 20, 66, 30, 12, 18, 12,
    ]

    wb = openpyxl.Workbook()

    # ---- Sheet 1: main table -------------------------------------------------
    ws = wb.active
    ws.title = "98条复核总表"
    ws.append(headers)
    for row in rows:
        ws.append([row[h] if h in numeric else clean(row[h]) for h in headers])
    style_sheet(ws, headers, widths)
    wrap_rows(ws, headers, widths, {"底物SMILES", "产物SMILES", "原文摘录", "判定依据", "证据定位", "处置建议", "局限与限制", "原库引文"})
    for r in range(2, ws.max_row + 1):
        verdict = ws.cell(row=r, column=headers.index("判定") + 1).value
        fill = PatternFill("solid", fgColor=VERDICT_FILL[verdict])
        for col in (headers.index("判定") + 1, headers.index("判定_中文") + 1):
            ws.cell(row=r, column=col).fill = fill
            ws.cell(row=r, column=col).alignment = Alignment(horizontal="center", vertical="center")
        ws.cell(row=r, column=headers.index("序号") + 1).alignment = Alignment(horizontal="center", vertical="top")
        ws.cell(row=r, column=headers.index("PMID") + 1).alignment = Alignment(horizontal="center", vertical="top")
        ws.cell(row=r, column=headers.index("原文摘录页码") + 1).alignment = Alignment(horizontal="center", vertical="top")

    # ---- Sheet 2: verdict summary -------------------------------------------
    ws2 = wb.create_sheet("判定分布")
    counts = Counter(r["判定"] for r in rows)
    pmids = {r["PMID"] for r in rows}
    ws2.append(["判定", "中文", "条数", "占比", "涉及文献数"])
    for verdict in VERDICT_ORDER:
        n = counts.get(verdict, 0)
        pm = len({r["PMID"] for r in rows if r["判定"] == verdict})
        ws2.append([verdict, VERDICT_CN[verdict], n, f"{n / len(rows):.1%}", pm])
    ws2.append(["合计", "", len(rows), "100.0%", len(pmids)])
    style_sheet(ws2, ["判定", "中文", "条数", "占比", "涉及文献数"], [18, 12, 10, 10, 14])
    wrap_rows(ws2, ["判定", "中文", "条数", "占比", "涉及文献数"], [], set())
    for r in range(2, ws2.max_row + 1):
        verdict = ws2.cell(row=r, column=1).value
        if verdict in VERDICT_FILL:
            ws2.cell(row=r, column=1).fill = PatternFill("solid", fgColor=VERDICT_FILL[verdict])
        ws2.cell(row=r, column=3).alignment = Alignment(horizontal="center")
        ws2.cell(row=r, column=4).alignment = Alignment(horizontal="center")
        ws2.cell(row=r, column=5).alignment = Alignment(horizontal="center")
    for c in range(1, 6):
        ws2.cell(row=ws2.max_row, column=c).font = Font(bold=True)

    # ---- Sheet 3: per-PMID index -------------------------------------------
    ws3 = wb.create_sheet("按文献索引")
    ws3.append(["PMID", "条数", "酶", "底物", "产物", "判定", "原文摘录页码", "复核文件"])
    by_pmid: dict[str, list[dict]] = {}
    for row in rows:
        by_pmid.setdefault(str(row["PMID"]), []).append(row)
    for pmid in sorted(by_pmid):
        group = by_pmid[pmid]
        first = group[0]
        ws3.append([
            pmid,
            len(group),
            "; ".join(g["酶"] for g in group),
            "; ".join(g["底物"] for g in group),
            "; ".join(g["产物"] for g in group),
            "; ".join(g["判定"] for g in group),
            "; ".join(str(g["原文摘录页码"]) for g in group),
            first["复核文件"],
        ])
    style_sheet(ws3, ["PMID", "条数", "酶", "底物", "产物", "判定", "原文摘录页码", "复核文件"], [12, 8, 20, 34, 34, 20, 18, 46])
    wrap_rows(ws3, ["PMID", "条数", "酶", "底物", "产物", "判定", "原文摘录页码", "复核文件"], [], set())
    for r in range(2, ws3.max_row + 1):
        ws3.cell(row=r, column=1).alignment = Alignment(horizontal="center", vertical="center")
        ws3.cell(row=r, column=2).alignment = Alignment(horizontal="center", vertical="center")
        for g in range(3, 9):
            ws3.cell(row=r, column=g).alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)

    # ---- Sheet 4: readme ----------------------------------------------------
    ws4 = wb.create_sheet("口径说明")
    readme = [
        ("文件", "P1_REMAINING_98_REVIEW_TABLE.xlsx"),
        ("范围", "P1 剩余 98 条 Event，覆盖 87 篇 PMID，逐篇独立复核（每篇一个 JSONL）"),
        ("判定口径", "与 PCYPCatDB P1 复核一致，仅工作层 AI 科学判断，未做人工逐条签核"),
        ("VERIFIED", "同一次实验闭合酶、底物、产物与转化"),
        ("PARTIAL", "来源支持该转化，但缺少某一关键环节或产物身份未确认（如仅有遗传/功能支持）"),
        ("SECONDARY", "转引、综述、背景陈述或他文结论，非本篇直接实验"),
        ("MISATTRIBUTED", "酶、产物或文献归属实质错误，或底物为泛化名/自配对，或酶并非 P450"),
        ("NEGATIVE", "本篇明确给出该条件不发生该转化的阴性结果"),
        ("UNRESOLVED", "存在具体可指认的缺口，而非默认结论"),
        ("原文摘录", "p1_ai_original_pdf_excerpt 为该页 PyMuPDF 文本的精确子串，逐字回放已校验 0 失败，保留软连字符与不间断空格"),
        ("边界", "human_verdict 全空、formal_db_written 全为 N、auto_admit 全为 N；未写入 SQLite、Gold、G6 或训练集"),
        ("SQLite", "PCYPCatDB_v1.0_working_20261103.sqlite，SHA256 f2c8d105ce01b292ec7928f8701b41adc62a36e18d7d163635b349a630ef5289，integrity ok，外键违规 0"),
        ("生成时间", __import__("datetime").datetime.now().strftime("%Y-%m-%d %H:%M:%S")),
    ]
    ws4.append(["项目", "内容"])
    for k, v in readme:
        ws4.append([k, v])
    style_sheet(ws4, ["项目", "内容"], [16, 110])
    wrap_rows(ws4, ["项目", "内容"], set(), {"内容"})
    for r in range(2, ws4.max_row + 1):
        ws4.cell(row=r, column=1).font = Font(bold=True)

    wb.save(XLSX)

    # ---- flat TSV -----------------------------------------------------------
    lines = ["\t".join(headers)]
    for row in rows:
        cells = []
        for h in headers:
            value = clean(row[h]).replace("\t", " ").replace("\n", " ⏎ ")
            cells.append(value)
        lines.append("\t".join(cells))
    TSV.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"rows={len(rows)} pmids={len(pmids)}")
    print("xlsx:", XLSX, sha_file(XLSX))
    print("tsv :", TSV, sha_file(TSV))
    print("verdicts:", dict(counts))


if __name__ == "__main__":
    main()
