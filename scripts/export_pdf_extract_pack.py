#!/usr/bin/env python3
"""Export organized PDF extraction data pack for delivery."""

from __future__ import annotations

import csv
import html
import re
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "output" / "reactions_from_downloaded_pdfs.csv"
OUT = Path("/Users/yangliantao/Desktop/程序设计报告/pdf_extracted_data")

_PMID_RE = re.compile(r"PMID:(\d+)", re.I)
_DOI_RE = re.compile(r"DOI:([^\s;]+)", re.I)

CLEAN_COLS = [
    "文献标题",
    "PubMed_ID",
    "DOI",
    "文献ID",
    "物种",
    "基因",
    "酶",
    "底物",
    "产物",
    "反应类型",
    "证据类型",
    "置信度",
    "AI备注",
    "辅因子",
    "催化方向",
    "审核标记",
    "GenBank",
    "UniProt",
    "酶分类",
    "非CYP警告",
    "原文段落",
    "来源PDF",
]

ALL_COLS = CLEAN_COLS + ["提取状态"]


def _clean_title(s: str) -> str:
    t = html.unescape(s or "")
    return re.sub(r"<[^>]+>", "", t).strip()


def _parse_ids(lit_id: str) -> tuple[str, str]:
    pmid = doi = ""
    m = _PMID_RE.search(lit_id or "")
    if m:
        pmid = m.group(1)
    m = _DOI_RE.search(lit_id or "")
    if m:
        doi = m.group(1).replace("_", "/")
    return pmid, doi


def _is_valid_row(row: dict[str, str]) -> bool:
    enzyme = (row.get("酶") or "").strip()
    sub = (row.get("底物") or "").strip()
    prod = (row.get("产物") or "").strip()
    rt = (row.get("reaction_type") or "").strip()
    if not enzyme:
        return False
    if not sub and not prod:
        return False
    return bool(rt)


def _normalize_row(row: dict[str, str], *, valid: bool) -> dict[str, str]:
    pmid, doi = _parse_ids(row.get("文献ID") or "")
    return {
        "文献标题": _clean_title(row.get("文献标题") or ""),
        "PubMed_ID": pmid,
        "DOI": doi,
        "文献ID": (row.get("文献ID") or "").strip(),
        "物种": (row.get("source_organism") or "").strip(),
        "基因": (row.get("基因") or "").strip(),
        "酶": (row.get("酶") or "").strip(),
        "底物": (row.get("底物") or "").strip(),
        "产物": (row.get("产物") or "").strip(),
        "反应类型": (row.get("reaction_type") or "").strip(),
        "证据类型": (row.get("evidence_type") or "").strip(),
        "置信度": (row.get("confidence") or "").strip(),
        "AI备注": (row.get("ai_notes") or "").strip(),
        "辅因子": (row.get("cofactor") or "").strip(),
        "催化方向": (row.get("catalytic_polarity") or "").strip(),
        "审核标记": (row.get("review_flag") or "").strip(),
        "GenBank": (row.get("genbank_id") or "").strip(),
        "UniProt": (row.get("uniprot_accession") or "").strip(),
        "酶分类": (row.get("enzyme_class") or "").strip(),
        "非CYP警告": (row.get("non_cyp_warning") or "").strip(),
        "原文段落": (row.get("text_section") or "").strip(),
        "来源PDF": (row.get("source_file") or "").strip(),
        "提取状态": "有效催化反应" if valid else "无效/占位行",
    }


def _write_csv(path: Path, rows: list[dict[str, str]], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    if not SRC.is_file():
        raise SystemExit(f"Missing source: {SRC}")

    raw_rows = list(csv.DictReader(SRC.open(encoding="utf-8-sig")))
    all_norm: list[dict[str, str]] = []
    valid_norm: list[dict[str, str]] = []

    by_pdf: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in raw_rows:
        ok = _is_valid_row(row)
        norm = _normalize_row(row, valid=ok)
        all_norm.append(norm)
        if ok:
            valid_norm.append(norm)
            pdf = norm["来源PDF"] or "unknown.pdf"
            by_pdf[pdf].append(norm)

    # Literature index
    lit_index: list[dict[str, str]] = []
    for pdf, items in sorted(by_pdf.items(), key=lambda x: (-len(x[1]), x[0])):
        first = items[0]
        lit_index.append(
            {
                "来源PDF": pdf,
                "文献标题": first["文献标题"],
                "PubMed_ID": first["PubMed_ID"],
                "DOI": first["DOI"],
                "物种": first["物种"],
                "有效反应数": str(len(items)),
                "主要反应类型": ", ".join(
                    t for t, _ in Counter(i["反应类型"] for i in items).most_common(3)
                ),
            }
        )

    OUT.mkdir(parents=True, exist_ok=True)
    _write_csv(OUT / "01_全部提取行.csv", all_norm, ALL_COLS)
    _write_csv(OUT / "02_有效催化反应.csv", valid_norm, CLEAN_COLS)
    _write_csv(
        OUT / "03_文献索引_按PDF.csv",
        lit_index,
        ["来源PDF", "文献标题", "PubMed_ID", "DOI", "物种", "有效反应数", "主要反应类型"],
    )

    rt = Counter(r["反应类型"] for r in valid_norm)
    ev = Counter(r["证据类型"] for r in valid_norm)
    conf = Counter(r["置信度"] for r in valid_norm)

    readme = f"""# PDF 文献提取数据包

生成日期：{date.today().isoformat()}
原始文件：`plant_cyp450_crew/output/reactions_from_downloaded_pdfs.csv`

## 规模概览

| 文件 | 说明 | 行数 |
|------|------|------|
| `01_全部提取行.csv` | LLM 从 PDF 抽取的全部记录（含无效占位行） | {len(all_norm)} |
| `02_有效催化反应.csv` | 酶 + 底物/产物 + 反应类型 均非空的催化反应 | {len(valid_norm)} |
| `03_文献索引_按PDF.csv` | 按来源 PDF 汇总的文献与反应计数 | {len(lit_index)} |

## 有效反应分布

**反应类型（Top 8）**

"""
    for k, v in rt.most_common(8):
        readme += f"- {k or '(空)'}: {v}\n"
    readme += "\n**证据类型**\n\n"
    for k, v in ev.most_common():
        readme += f"- {k or '(空)'}: {v}\n"
    readme += "\n**置信度**\n\n"
    for k, v in conf.most_common():
        readme += f"- {k or '(空)'}: {v}\n"
    readme += """
## 字段说明

- **有效催化反应**：至少包含酶名、底物或产物、反应类型
- **无效/占位行**：PDF 无 CYP 反应、抽取失败或仅返回空壳记录（约 3700+ 行）
- **AI备注**：LLM 抽取时的证据句与推理摘要

## 后续流水线

`02_有效催化反应.csv` → 清洗 (`reactions_cleaned.csv`) → 生信注释 → ΔMass 验证 → 四维分级 → 入库
"""
    (OUT / "README.md").write_text(readme, encoding="utf-8")

    print(f"Exported to {OUT}")
    print(f"  all={len(all_norm)} valid={len(valid_norm)} pdfs={len(lit_index)}")


if __name__ == "__main__":
    main()
