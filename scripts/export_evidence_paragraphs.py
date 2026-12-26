#!/usr/bin/env python3
"""Export sentence- and paragraph-level source evidence for every extracted record.

For each row in the main reactions CSV:
  1. Re-run span_resolver.resolve_evidence_span → best matching **sentence**
  2. Expand to containing **paragraph**
  3. Compare with stored CSV evidence_span
  4. Write per-PDF markdown + master CSV index
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from difflib import SequenceMatcher
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from span_resolver import (  # noqa: E402
    build_document_index,
    get_document_index,
    normalize_for_match,
    normalize_section_name,
    resolve_evidence_span,
    resolve_md_path,
)

_CATALYTIC = re.compile(r"(?i)\b(convert|oxid|hydroxyl|form|synthes|cataly|produc|bioconversion)\w*")
_JUNK = re.compile(r"(?i)(\*correspondence|thisarticlewassubmittedto|specialtysection)")


def _norm_compact(text: str) -> str:
    return re.sub(r"\s+", "", normalize_for_match(text))


def _mentions(text: str, compound: str) -> bool:
    if not compound or compound in ("文中未报告", "见正文上下文（未结构化）"):
        return False
    nc = _norm_compact(compound)
    nt = _norm_compact(text)
    if not nc:
        return False
    if nc in nt:
        return True
    tokens = [t for t in normalize_for_match(compound).split() if len(t) >= 4]
    if not tokens:
        return False
    hits = sum(1 for t in tokens if t in normalize_for_match(text))
    return hits >= max(1, len(tokens) - 1)


def _paragraph_at_offset(doc, start: int | None, end: int | None) -> tuple[str, str, int | None]:
    if start is None or end is None:
        return "", "Unknown", None
    for para in doc.paragraphs:
        if para.start <= start < para.end:
            return para.text.strip(), para.section_name, para.paragraph_id
    return doc.text[start:end].strip(), "Unknown", None


def _paragraph_by_id(doc, paragraph_id: int | None) -> tuple[str, str, int | None]:
    if paragraph_id is None:
        return "", "Unknown", None
    for para in doc.paragraphs:
        if para.paragraph_id == paragraph_id:
            return para.text.strip(), para.section_name, para.paragraph_id
    return "", "Unknown", None


def _score_paragraph(para_text: str, section: str, row: dict, preferred: str) -> float:
    sub = (row.get("底物") or "").strip()
    prod = (row.get("产物") or "").strip()
    enzyme = (row.get("酶") or "").strip()
    if not _mentions(para_text, sub) or not _mentions(para_text, prod):
        return 0.0
    score = 0.55
    if _CATALYTIC.search(para_text):
        score += 0.15
    if enzyme and enzyme.lower().replace(" ", "") in para_text.lower().replace(" ", ""):
        score += 0.1
    pref = normalize_section_name(preferred)
    if pref != "Unknown" and section == pref:
        score += 0.12
    elif section == "Results":
        score += 0.08
    if _JUNK.search(para_text):
        score -= 0.4
    return score


def _best_paragraph(doc, row: dict) -> tuple[str, str, float, int | None]:
    preferred = normalize_section_name(row.get("text_section") or row.get("section_name") or "")
    best_text, best_section, best_score, best_id = "", "Unknown", 0.0, None
    for para in doc.paragraphs:
        text = para.text.strip()
        if len(text) < 40:
            continue
        score = _score_paragraph(text, para.section_name, row, preferred)
        if score > best_score:
            best_text, best_section, best_score, best_id = text, para.section_name, score, para.paragraph_id
    return best_text, best_section, best_score, best_id


def _best_sentence_in_paragraph(para, row: dict) -> tuple[str, float]:
    enzyme = (row.get("酶") or "").strip()
    sub = (row.get("底物") or "").strip()
    prod = (row.get("产物") or "").strip()
    best, best_score = "", 0.0
    for sent in para.sentences:
        text = sent.text.strip()
        if len(text) < 20:
            continue
        score = 0.0
        if _mentions(text, sub) and _mentions(text, prod):
            score += 0.5
        elif _mentions(text, sub) or _mentions(text, prod):
            score += 0.25
        if enzyme and enzyme.lower().replace(" ", "") in text.lower().replace(" ", ""):
            score += 0.15
        if _CATALYTIC.search(text):
            score += 0.15
        if _JUNK.search(text):
            score -= 0.5
        if score > best_score:
            best, best_score = text, score
    return best, best_score


def _clean(text: str, limit: int = 1500) -> str:
    text = re.sub(r"\n{3,}", "\n\n", (text or "").strip())
    if len(text) > limit:
        return text[:limit] + "\n…"
    return text


def _sim(a: str, b: str) -> float:
    if not a or not b:
        return 0.0
    return SequenceMatcher(None, _norm_compact(a), _norm_compact(b)).ratio()


@dataclass
class RecordEvidence:
    row_index: int
    source_file: str
    enzyme: str
    substrate: str
    product: str
    reaction_type: str
    evidence_type: str
    confidence: str
    text_section: str
    stored_span: str
    stored_method: str
    resolved_sentence: str
    resolved_method: str
    resolved_section: str
    resolved_paragraph: str
    paragraph_section: str
    paragraph_score: float
    sentence_id: str
    paragraph_id: str
    evidence_start: str
    evidence_end: str
    changed_from_stored: bool
    status: str  # ok | unresolved | junk_stored


def analyze_row(doc, row: dict, row_index: int) -> RecordEvidence:
    enzyme = row.get("酶") or ""
    sub = row.get("底物") or ""
    prod = row.get("产物") or ""
    stored = (row.get("evidence_span") or "").strip()
    stored_method = (row.get("span_match_method") or "").strip()

    work = dict(row)
    resolved = resolve_evidence_span(work, repo_root=REPO)
    resolved_sentence = (resolved.evidence_span or "").strip()
    resolved_method = resolved.span_match_method or "unresolved"

    para_text, para_section, para_id_resolved = _paragraph_by_id(doc, resolved.paragraph_id)
    if not para_text and resolved.evidence_start is not None:
        para_text, para_section, para_id_resolved = _paragraph_at_offset(
            doc, resolved.evidence_start, resolved.evidence_end
        )

    co_para, co_section, co_score, co_para_id = _best_paragraph(doc, row)

    # Prefer compound-co-occurrence paragraph when resolver hits junk abstract block
    use_co = False
    if _JUNK.search(resolved_sentence) and co_score >= 0.7:
        use_co = True
    elif resolved_method == "unresolved" and co_score >= 0.55:
        use_co = True
    elif co_score >= 0.75 and _sim(resolved_sentence, co_para) < 0.15 and not _JUNK.search(co_para[:200]):
        use_co = True

    if use_co and co_para:
        para_text, para_section = co_para, co_section
        para_id_resolved = co_para_id
        for para in doc.paragraphs:
            if para.paragraph_id == co_para_id:
                sent_text, sent_score = _best_sentence_in_paragraph(para, row)
                if sent_text and sent_score >= 0.4:
                    resolved_sentence = sent_text
                    resolved_method = "compound_paragraph"
                break

    if not resolved_sentence and co_para:
        para_text, para_section = co_para, co_section
        for para in doc.paragraphs:
            if para.paragraph_id == co_para_id:
                sent_text, _ = _best_sentence_in_paragraph(para, row)
                if sent_text:
                    resolved_sentence = sent_text
                    resolved_method = "compound_paragraph"
                break

    changed = bool(stored and resolved_sentence and _sim(stored, resolved_sentence) < 0.55)
    if not resolved_sentence:
        status = "unresolved"
    elif stored and _JUNK.search(stored) and not _JUNK.search(resolved_sentence):
        status = "junk_stored"
    else:
        status = "ok"

    return RecordEvidence(
        row_index=row_index,
        source_file=row.get("source_file") or "",
        enzyme=enzyme,
        substrate=sub,
        product=prod,
        reaction_type=row.get("reaction_type") or "",
        evidence_type=row.get("evidence_type") or "",
        confidence=row.get("confidence") or "",
        text_section=row.get("text_section") or row.get("section_name") or "",
        stored_span=stored,
        stored_method=stored_method,
        resolved_sentence=resolved_sentence,
        resolved_method=resolved_method,
        resolved_section=resolved.section_name or para_section,
        resolved_paragraph=para_text,
        paragraph_section=para_section,
        paragraph_score=co_score,
        sentence_id="" if resolved.sentence_id is None else str(resolved.sentence_id),
        paragraph_id="" if para_id_resolved is None else str(para_id_resolved),
        evidence_start="" if resolved.evidence_start is None else str(resolved.evidence_start),
        evidence_end="" if resolved.evidence_end is None else str(resolved.evidence_end),
        changed_from_stored=changed,
        status=status,
    )


def export_pdf_markdown(pdf_name: str, records: list[RecordEvidence], md_path: Path, out_dir: Path) -> Path:
    stem = Path(pdf_name).stem
    out_path = out_dir / f"{stem}_evidence.md"
    lines = [
        f"# {pdf_name} — 每条记录原文证据（句子 + 段落）",
        "",
        f"**Markdown 源：** `{md_path}`",
        f"**记录数：** {len(records)}",
        "",
        "> `resolved_sentence` = 重定位推荐句；`resolved_paragraph` = 该句所在段落（或底物+产物共现段落）。",
        "",
    ]
    for i, rec in enumerate(records, 1):
        lines += [
            f"## {i}. {rec.enzyme}：{rec.substrate} → {rec.product}",
            "",
            f"- 反应类型：{rec.reaction_type} | 证据：{rec.evidence_type} | 置信度：{rec.confidence}",
            f"- 标注章节：{rec.text_section} | 重定位章节：{rec.resolved_section} ({rec.paragraph_section})",
            f"- 状态：**{rec.status}** | 匹配：{rec.resolved_method} | 与旧 span 不同：{rec.changed_from_stored}",
            "",
            "### 推荐句子（resolved_sentence）",
            "",
            "```",
            _clean(rec.resolved_sentence, 900) or "（未定位）",
            "```",
            "",
            f"### 所在段落（{rec.paragraph_section}）",
            "",
            "```",
            _clean(rec.resolved_paragraph, 2000) or "（未定位）",
            "```",
            "",
            "### 原 CSV evidence_span（可能错位）",
            "",
            "```",
            _clean(rec.stored_span, 600) or "（空）",
            "```",
            "",
            "---",
            "",
        ]
    out_path.write_text("\n".join(lines), encoding="utf-8")
    return out_path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--csv", type=Path, default=REPO / "output/reactions_from_downloaded_pdfs.csv")
    parser.add_argument("--out-dir", type=Path, default=REPO / "output/evidence_paragraphs")
    parser.add_argument("--pdf", action="append", help="Limit to specific PDF filenames")
    parser.add_argument("--limit-pdfs", type=int, default=0)
    parser.add_argument("--require-span", action="store_true", help="Only rows that already have evidence_span")
    args = parser.parse_args()

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    by_pdf: dict[str, list[tuple[int, dict]]] = defaultdict(list)
    with args.csv.open(newline="", encoding="utf-8-sig") as f:
        for idx, row in enumerate(csv.DictReader(f), start=2):
            sf = (row.get("source_file") or "").strip()
            if not sf:
                continue
            if args.pdf and sf not in args.pdf:
                continue
            if args.require_span and not (row.get("evidence_span") or "").strip():
                continue
            by_pdf[sf].append((idx, row))

    pdfs = sorted(by_pdf.keys())
    if args.limit_pdfs:
        pdfs = pdfs[: args.limit_pdfs]

    master_path = out_dir / "all_records_evidence.csv"
    master_fields = [
        "excel_row",
        "source_file",
        "酶",
        "底物",
        "产物",
        "reaction_type",
        "evidence_type",
        "confidence",
        "text_section",
        "status",
        "resolved_method",
        "changed_from_stored",
        "resolved_section",
        "paragraph_section",
        "paragraph_score",
        "resolved_sentence",
        "resolved_paragraph",
        "stored_evidence_span",
        "stored_span_match_method",
        "sentence_id",
        "paragraph_id",
        "evidence_start",
        "evidence_end",
        "evidence_md_path",
    ]

    stats = {"ok": 0, "unresolved": 0, "junk_stored": 0, "changed": 0, "pdfs": 0}
    doc_cache: dict[str, object] = {}

    with master_path.open("w", newline="", encoding="utf-8-sig") as mf:
        writer = csv.DictWriter(mf, fieldnames=master_fields)
        writer.writeheader()

        for pdf in pdfs:
            md_path = resolve_md_path(REPO, pdf)
            if md_path is None:
                continue
            key = str(md_path)
            if key not in doc_cache:
                doc_cache[key] = get_document_index(md_path)
            doc = doc_cache[key]

            records: list[RecordEvidence] = []
            for row_index, row in by_pdf[pdf]:
                rec = analyze_row(doc, row, row_index)
                records.append(rec)
                stats[rec.status] = stats.get(rec.status, 0) + 1
                if rec.changed_from_stored:
                    stats["changed"] += 1

            md_out = export_pdf_markdown(pdf, records, md_path, out_dir)
            stats["pdfs"] += 1

            for rec in records:
                writer.writerow(
                    {
                        "excel_row": rec.row_index,
                        "source_file": rec.source_file,
                        "酶": rec.enzyme,
                        "底物": rec.substrate,
                        "产物": rec.product,
                        "reaction_type": rec.reaction_type,
                        "evidence_type": rec.evidence_type,
                        "confidence": rec.confidence,
                        "text_section": rec.text_section,
                        "status": rec.status,
                        "resolved_method": rec.resolved_method,
                        "changed_from_stored": rec.changed_from_stored,
                        "resolved_section": rec.resolved_section,
                        "paragraph_section": rec.paragraph_section,
                        "paragraph_score": f"{rec.paragraph_score:.3f}",
                        "resolved_sentence": rec.resolved_sentence,
                        "resolved_paragraph": rec.resolved_paragraph,
                        "stored_evidence_span": rec.stored_span,
                        "stored_span_match_method": rec.stored_method,
                        "sentence_id": rec.sentence_id,
                        "paragraph_id": rec.paragraph_id,
                        "evidence_start": rec.evidence_start,
                        "evidence_end": rec.evidence_end,
                        "evidence_md_path": str(md_out),
                    }
                )

            if stats["pdfs"] % 200 == 0:
                print(f"… {stats['pdfs']} PDFs processed", flush=True)

    summary = {
        "total_pdfs": stats["pdfs"],
        "total_rows": sum(stats[k] for k in ("ok", "unresolved", "junk_stored")),
        "ok": stats["ok"],
        "unresolved": stats["unresolved"],
        "junk_stored": stats["junk_stored"],
        "changed_from_stored": stats["changed"],
        "master_csv": str(master_path),
        "per_pdf_dir": str(out_dir),
    }
    (out_dir / "export_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    readme = f"""# 全库原文证据导出（句子 + 段落）

- **主索引 CSV：** `all_records_evidence.csv`（{summary['total_rows']} 行）
- **逐篇 Markdown：** `{{PMID}}_evidence.md`（共 {summary['total_pdfs']} 篇）
- **统计：** {json.dumps(summary, ensure_ascii=False)}

## 字段说明

| 字段 | 含义 |
|------|------|
| `resolved_sentence` | 推荐核对的原句 |
| `resolved_paragraph` | 该句所在段落（或底物+产物共现最佳段落） |
| `stored_evidence_span` | 主表原有 span（fuzzy 时可能错位） |
| `status` | ok / unresolved / junk_stored |
| `changed_from_stored` | 与原 span 差异较大时为 True |

生成命令：`python3 scripts/export_evidence_paragraphs.py`
"""
    (out_dir / "README.md").write_text(readme, encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
