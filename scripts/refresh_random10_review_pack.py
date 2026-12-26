#!/usr/bin/env python3
"""Refresh the 10-paper review pack using layout-aware Markdown + sentence Claims."""

from __future__ import annotations

import csv
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from claim_extract import (  # noqa: E402
    contiguous_in_source,
    enzyme_is_negated,
    extract_claim_sentence,
    isolate_body_regions,
)
from enzyme_validate import is_cytochrome_p450_catalyst  # noqa: E402
from span_resolver import normalize_section_name, resolve_md_path  # noqa: E402

OUT = REPO / "output" / "review_random10_cleaned"
SRC_CSV = OUT / "random10_清晰claim提取表.csv"
PICKED = OUT / "picked_clear10.txt"


def _section_at(text: str, offset: int) -> str:
    current = "Unknown"
    for line in text[: max(0, offset)].splitlines():
        s = line.strip()
        if s.startswith("## ") and not s.startswith("## 第"):
            name = s[3:].strip()
            if name and not name.startswith("_"):
                current = normalize_section_name(name)
    return current


def _copy_assets(pdf_name: str, md: Path, pdf_src: Path) -> tuple[Path, Path]:
    pdf_dir = OUT / "pdfs"
    md_dir = OUT / "md"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    md_dir.mkdir(parents=True, exist_ok=True)
    pdf_dst = pdf_dir / pdf_name
    md_dst = md_dir / f"{Path(pdf_name).stem}.md"
    if pdf_src.is_file() and pdf_src.resolve() != pdf_dst.resolve():
        shutil.copy2(pdf_src, pdf_dst)
    elif not pdf_dst.is_file():
        fallback = REPO / "output" / "pdfs" / pdf_name
        if fallback.is_file():
            shutil.copy2(fallback, pdf_dst)
    if md.is_file() and md.resolve() != md_dst.resolve():
        shutil.copy2(md, md_dst)
    return md_dst, pdf_dst


REPLACEMENTS = ("27703160.pdf", "22170941.pdf")


def _ssot_to_review_row(src: dict[str, str], paper_no: int) -> dict[str, str]:
    sf = (src.get("source_file") or "").strip()
    return {
        "抽样论文编号": str(paper_no),
        "PDF文件名": sf,
        "文献ID": (src.get("文献ID") or "").strip(),
        "文献标题": (src.get("文献标题") or "").strip(),
        "物种": (src.get("source_organism") or "").strip(),
        "酶": (src.get("酶") or "").strip(),
        "底物": (src.get("底物") or "").strip(),
        "产物": (src.get("产物") or "").strip(),
        "反应类型": (src.get("reaction_type") or "").strip(),
        "证据类型": (src.get("evidence_type") or "").strip(),
        "置信度": (src.get("confidence") or "").strip(),
        "claim是否清晰可读": "",
        "是否已对齐原文": "",
        "原文定位方法": "",
        "原文章节": (src.get("section_name") or src.get("text_section") or "").strip(),
        "字符起点": "",
        "字符终点": "",
        "claim段长度": "",
        "claim段原文": (src.get("supporting_sentence") or src.get("evidence_span") or "").strip(),
        "对应Markdown路径": "",
        "PDF路径": str((REPO / "output" / "pdfs" / sf).resolve()),
    }


def _keep_p450_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    kept = [r for r in rows if is_cytochrome_p450_catalyst(r.get("酶") or "")]
    papers = []
    for r in kept:
        n = (r.get("PDF文件名") or "").strip()
        if n and n not in papers:
            papers.append(n)
    if len(papers) >= 10:
        keep_set = set(papers[:10])
        return [r for r in kept if r.get("PDF文件名") in keep_set]
    ssot = REPO / "output" / "reactions_cleaned.csv"
    if not ssot.is_file():
        return kept
    with ssot.open(encoding="utf-8-sig", newline="") as f:
        pool = list(csv.DictReader(f))
    used = set(papers)
    paper_no = len(papers)
    for cand in REPLACEMENTS:
        if len(used) >= 10:
            break
        if cand in used:
            continue
        hits = [
            r
            for r in pool
            if (r.get("source_file") or "") == cand
            and is_cytochrome_p450_catalyst(r.get("酶") or "")
            and (r.get("evidence_type") or "") in ("In vitro", "In vivo")
        ]
        if not hits:
            continue
        paper_no += 1
        used.add(cand)
        # at most 2 CYP rows per replacement paper
        for src in hits[:2]:
            kept.append(_ssot_to_review_row(src, paper_no))
    # renumber papers 1..n
    order: list[str] = []
    for r in kept:
        n = (r.get("PDF文件名") or "").strip()
        if n and n not in order:
            order.append(n)
    idx = {name: i + 1 for i, name in enumerate(order[:10])}
    kept = [r for r in kept if r.get("PDF文件名") in idx]
    for r in kept:
        r["抽样论文编号"] = str(idx[r["PDF文件名"]])
    return kept


def _prune_pack_assets(pdf_names: set[str]) -> None:
    for folder, suffix in ((OUT / "pdfs", ".pdf"), (OUT / "md", ".md")):
        if not folder.is_dir():
            continue
        for p in folder.iterdir():
            if p.suffix.lower() != suffix:
                continue
            stem_ok = (p.stem + ".pdf") in pdf_names
            if not stem_ok:
                p.unlink()


def main() -> None:
    with SRC_CSV.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
        fields = list(rows[0].keys()) if rows else []
    extra = [
        "claim_verbatim_ok",
        "claim_confidence",
        "claim不合格原因",
    ]
    for col in extra:
        if col not in fields:
            fields.append(col)

    rows = _keep_p450_rows(rows)
    for r in rows:
        for col in fields:
            r.setdefault(col, "")

    n_ok = n_neg = n_miss = 0
    for row in rows:
        pdf_name = (row.get("PDF文件名") or "").strip()
        md = resolve_md_path(REPO, pdf_name, row=row)
        pdf_src = REPO / "output" / "pdfs" / pdf_name
        if md is None or not md.is_file():
            row["claim是否清晰可读"] = "否"
            row["是否已对齐原文"] = "unresolved"
            row["claim_verbatim_ok"] = "0"
            row["claim_confidence"] = "missing_source"
            row["claim不合格原因"] = "找不到对应 Markdown"
            n_miss += 1
            continue
        pack_md, pack_pdf = _copy_assets(pdf_name, md, pdf_src)
        text = md.read_text(encoding="utf-8", errors="ignore")
        enz = (row.get("酶") or "").strip()
        sub = (row.get("底物") or "").strip()
        prod = (row.get("产物") or "").strip()
        hit = extract_claim_sentence(text, enz, sub, prod, require_product=False)
        body = isolate_body_regions(text)
        if hit is None:
            # keep a negative-evidence note rather than a fake positive quote
            negated = any(
                enzyme_is_negated(s, enz) and sub.lower() in s.lower()
                for s in body.split(".")
            )
            row["claim段原文"] = ""
            row["claim段长度"] = "0"
            row["字符起点"] = ""
            row["字符终点"] = ""
            row["claim是否清晰可读"] = "否"
            row["是否已对齐原文"] = "unresolved"
            row["原文定位方法"] = "natural_sentence_none"
            row["claim_verbatim_ok"] = "0"
            if negated:
                row["claim_confidence"] = "negative"
                row["claim不合格原因"] = "原文为否定/例外，不提取阳性催化 Claim"
                n_neg += 1
            else:
                row["claim_confidence"] = "low"
                row["claim不合格原因"] = "新版面正文中无连续自然句同时覆盖酶与底物"
                n_miss += 1
        else:
            claim = hit.text.strip()
            loc = text.find(claim)
            if loc < 0:
                loc = body.find(claim)
            if loc < 0:
                # whitespace-normalized fallback
                compact_c = " ".join(claim.split())
                compact_t = " ".join(text.split())
                loc = compact_t.find(compact_c)
            row["claim段原文"] = claim
            row["claim段长度"] = str(len(claim))
            row["字符起点"] = str(loc if loc >= 0 else "")
            row["字符终点"] = str(loc + len(claim) if loc >= 0 else "")
            row["原文定位方法"] = hit.method
            row["原文章节"] = _section_at(text, loc if loc >= 0 else 0)
            ok = contiguous_in_source(text, claim) or contiguous_in_source(body, claim)
            row["claim是否清晰可读"] = "是" if ok else "否"
            row["是否已对齐原文"] = "aligned" if ok else "unresolved"
            row["claim_verbatim_ok"] = "1" if ok else "0"
            row["claim_confidence"] = "ok" if ok else "low"
            row["claim不合格原因"] = "" if ok else "Claim 无法在清洗后的全文中子串匹配"
            if ok:
                n_ok += 1
            else:
                n_miss += 1
        row["对应Markdown路径"] = str(pack_md.resolve())
        row["PDF路径"] = str(pack_pdf.resolve()) if pack_pdf.is_file() else str(pdf_src)

    out_csv = OUT / "random10_清晰claim提取表.csv"
    with out_csv.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    qc = OUT / "random10_清晰claim提取表_claim_qc.csv"
    shutil.copy2(out_csv, qc)

    papers: list[str] = []
    for r in rows:
        n = (r.get("PDF文件名") or "").strip()
        if n and n not in papers:
            papers.append(n)
    _prune_pack_assets(set(papers))
    PICKED.write_text("\n".join(papers) + "\n", encoding="utf-8")
    lines = [
        "# 随机10篇 CYP/P450 催化反应核对包",
        "",
        "本包只收录**细胞色素 P450（CYP）催化反应**（酶→底物→产物）。",
        "磺基转移酶、DCS/DCE 等非 P450 已剔除；FilC/FilD 等文献确认的 P450 别名保留。",
        "正文为 PyMuPDF 分栏块；Claim 须为连续自然句。",
        "",
        f"- 反应行数：{len(rows)}",
        f"- 原文可核验 Claim：{n_ok}",
        f"- 否定/例外未出阳性 Claim：{n_neg}",
        f"- 未能句级对齐：{n_miss}",
        "",
        "## 论文清单",
        "",
    ]
    for i, name in enumerate(papers, 1):
        n = sum(1 for r in rows if r.get("PDF文件名") == name)
        ok = sum(
            1
            for r in rows
            if r.get("PDF文件名") == name and r.get("claim_confidence") == "ok"
        )
        lines.append(f"{i}. `{name}` — {n} 条反应，其中可核验 Claim {ok} 条")
    lines.extend(
        [
            "",
            "## 文件",
            "",
            "- `pdfs/` 十篇 PDF",
            "- `md/` 对应版面感知 Markdown",
            "- `random10_清晰claim提取表.csv` 提取明细（含 Claim 原文）",
            "- `picked_clear10.txt` 论文文件名清单",
            "",
            "## 使用方式",
            "",
            "1. 打开 `pdfs/` 中的 PDF，或 `md/` 中的 Markdown",
            "2. 在明细表中搜索「claim段原文」，或按字符起点/终点定位",
            "3. `claim_confidence=ok` 表示该句能在新 MD 中完整找到",
            "",
        ]
    )
    (OUT / "README_抽样说明.md").write_text("\n".join(lines), encoding="utf-8")
    (OUT / "pdf_paths_clear10.txt").write_text(
        "\n".join(str((OUT / "pdfs" / n).resolve()) for n in papers) + "\n",
        encoding="utf-8",
    )
    print(f"rows={len(rows)} ok={n_ok} negative={n_neg} miss={n_miss} → {out_csv}")


if __name__ == "__main__":
    main()
