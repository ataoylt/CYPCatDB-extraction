#!/usr/bin/env python3
"""Clean main reaction table: mark non-alignable placeholders; quarantine them.

Also reclassify evidence export unresolved rows into:
  - non_alignable (placeholder / empty compound names)
  - unresolved (real names, span still missing)
"""

from __future__ import annotations

import csv
import json
import shutil
from collections import Counter
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
MAIN = REPO / "output" / "reactions_from_downloaded_pdfs.csv"
EVIDENCE = REPO / "output" / "evidence_paragraphs" / "all_records_evidence.csv"
OUT_DIR = REPO / "output" / "table_clean"

PLACEHOLDER_MARKERS = (
    "文中未报告",
    "见正文",
    "未结构化",
    "未报告产物",
    "未报告",
    "needs_salvage",
    "unknown steroid",
    "unknown hydroxylated",
    "unknown",
)


def _is_placeholder(text: str) -> str:
    s = (text or "").strip()
    if not s:
        return "empty"
    low = s.lower()
    for m in PLACEHOLDER_MARKERS:
        if m.lower() in low or m in s:
            return m
    return ""


def classify_row(row: dict[str, str]) -> tuple[str, str]:
    """Return (evidence_align_status, evidence_align_reason)."""
    sub = row.get("底物") or ""
    prod = row.get("产物") or ""
    span = (row.get("evidence_span") or "").strip()
    method = (row.get("span_match_method") or "").strip()

    ph_sub = _is_placeholder(sub)
    ph_prod = _is_placeholder(prod)
    if ph_sub or ph_prod:
        reasons = []
        if ph_sub:
            reasons.append(f"substrate:{ph_sub}")
        if ph_prod:
            reasons.append(f"product:{ph_prod}")
        return "non_alignable", ";".join(reasons)

    if span and method not in ("", "unresolved"):
        return "aligned", method or "has_span"

    if span and method == "unresolved":
        return "unresolved", "span_present_but_unresolved_method"

    return "unresolved", "no_span_real_compounds"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backup = REPO / "output" / f"reactions_from_downloaded_pdfs.pre_align_clean_{stamp}.bak.csv"
    shutil.copy2(MAIN, backup)

    with MAIN.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    for col in ("evidence_align_status", "evidence_align_reason"):
        if col not in fieldnames:
            fieldnames.append(col)

    kept: list[dict[str, str]] = []
    quarantine: list[dict[str, str]] = []
    counts: Counter[str] = Counter()

    for row in rows:
        status, reason = classify_row(row)
        row["evidence_align_status"] = status
        row["evidence_align_reason"] = reason
        counts[status] += 1
        # Quarantine only clear Chinese placeholders / empty compounds
        reason_l = reason.lower()
        hard = any(
            x in reason_l
            for x in (
                "substrate:empty",
                "product:empty",
                "substrate:文中未报告",
                "product:文中未报告",
                "substrate:见正文",
                "product:见正文",
                "substrate:未结构化",
                "product:未结构化",
                "substrate:未报告",
                "product:未报告",
            )
        )
        if status == "non_alignable" and hard:
            quarantine.append(row)
        else:
            kept.append(row)

    # Write annotated full table (all rows + flags) then replace main with kept
    annotated_path = OUT_DIR / "reactions_annotated_align_status.csv"
    with annotated_path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    q_path = OUT_DIR / "quarantine_non_alignable_placeholders.csv"
    with q_path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(quarantine)

    with MAIN.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(kept)

    # Reclassify evidence export index
    ev_stats: Counter[str] = Counter()
    if EVIDENCE.exists():
        with EVIDENCE.open(encoding="utf-8-sig", newline="") as f:
            ev_rows = list(csv.DictReader(f))
            ev_fields = list(ev_rows[0].keys()) if ev_rows else []
        for col in ("evidence_align_status", "evidence_align_reason", "status_refined"):
            if col not in ev_fields:
                ev_fields.append(col)
        for er in ev_rows:
            # mirror classify using stored fields
            fake = {
                "底物": er.get("底物") or "",
                "产物": er.get("产物") or "",
                "evidence_span": er.get("stored_evidence_span") or er.get("resolved_sentence") or "",
                "span_match_method": er.get("resolved_method") or er.get("stored_span_match_method") or "",
            }
            # Prefer export status + placeholder on compounds
            ph = _is_placeholder(er.get("底物") or "") or _is_placeholder(er.get("产物") or "")
            old = (er.get("status") or "").strip()
            if ph:
                refined = "non_alignable"
                reason = f"placeholder:{ph}"
            elif old == "ok":
                refined = "aligned"
                reason = er.get("resolved_method") or "ok"
            elif old == "junk_stored":
                refined = "aligned_after_repair"
                reason = "junk_stored_repaired"
            else:
                refined = "unresolved"
                reason = "no_usable_sentence"
            er["evidence_align_status"] = refined if refined != "aligned_after_repair" else "aligned"
            er["evidence_align_reason"] = reason
            er["status_refined"] = refined
            ev_stats[refined] += 1
        with EVIDENCE.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=ev_fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(ev_rows)

        readme = REPO / "output" / "evidence_paragraphs" / "README.md"
        text = f"""# 全库原文证据导出（句子 + 段落）

- **主索引 CSV：** `all_records_evidence.csv`
- **逐篇 Markdown：** `{{PMID}}_evidence.md`
- **主表清洗后口径：** `status_refined` / `evidence_align_status`

## 重分类统计（清洗后）

| status_refined | 条数 | 含义 |
|----------------|------|------|
| aligned | {ev_stats.get('aligned', 0)} | 已定位到句子/段落 |
| aligned_after_repair | {ev_stats.get('aligned_after_repair', 0)} | 旧 span 错位但已重定位 |
| unresolved | {ev_stats.get('unresolved', 0)} | 化合物名真实，但仍对不上句 |
| non_alignable | {ev_stats.get('non_alignable', 0)} | 占位符底物/产物，**不应算「未定位」** |

生成：`python3 scripts/export_evidence_paragraphs.py`  
清洗：`python3 scripts/clean_align_status.py`
"""
        readme.write_text(text, encoding="utf-8")

    summary = {
        "backup": str(backup),
        "main_before": len(rows),
        "main_after": len(kept),
        "quarantined": len(quarantine),
        "align_status_counts_before_quarantine": dict(counts),
        "evidence_status_refined": dict(ev_stats),
        "annotated_full": str(annotated_path),
        "quarantine_csv": str(q_path),
        "pipeline_fix": "row_to_standard now preserves quote_hint/supporting_sentence",
    }
    (OUT_DIR / "clean_align_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
