#!/usr/bin/env python3
"""
Import reactions_xlsx_audit row verdicts into candidate-layer filter flags.

Flag ≠ Delete. Raw extraction is preserved; audit becomes disposition signals.

Usage:
  python scripts/import_xlsx_audit_flags.py
"""

from __future__ import annotations

import csv
import json
from collections import Counter
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ROW_AUDIT = ROOT / "output/reactions_xlsx_audit/row_audit.csv"
SUMMARY = ROOT / "output/reactions_xlsx_audit/summary.json"
OUT_DIR = ROOT / "output/post_extract_dryrun"
OUT_TSV = OUT_DIR / "raw_extraction_audit_flags.tsv"
OUT_REPORT = OUT_DIR / "raw_extraction_audit_import.json"

# Map auditor Chinese verdicts → machine flags + disposition
VERDICT_MAP = {
    "自动核验通过": {
        "filter_flag_audit_pass": "Y",
        "filter_flag_audit_error": "N",
        "filter_flag_audit_review": "N",
        "filter_flag_audit_placeholder": "N",
        "audit_disposition": "KEEP_CANDIDATE",
    },
    "疑似错误": {
        "filter_flag_audit_pass": "N",
        "filter_flag_audit_error": "Y",
        "filter_flag_audit_review": "Y",
        "filter_flag_audit_placeholder": "N",
        "audit_disposition": "REVIEW",
    },
    "需人工复核": {
        "filter_flag_audit_pass": "N",
        "filter_flag_audit_error": "N",
        "filter_flag_audit_review": "Y",
        "filter_flag_audit_placeholder": "N",
        "audit_disposition": "REVIEW",
    },
    "无效占位": {
        "filter_flag_audit_pass": "N",
        "filter_flag_audit_error": "N",
        "filter_flag_audit_review": "N",
        "filter_flag_audit_placeholder": "Y",
        "audit_disposition": "PLACEHOLDER",
    },
}


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(ROW_AUDIT.open(encoding="utf-8-sig")))
    out: list[dict[str, str]] = []
    for r in rows:
        verdict = (r.get("审计结论") or "").strip()
        flags = VERDICT_MAP.get(
            verdict,
            {
                "filter_flag_audit_pass": "N",
                "filter_flag_audit_error": "N",
                "filter_flag_audit_review": "Y",
                "filter_flag_audit_placeholder": "N",
                "audit_disposition": "REVIEW",
            },
        )
        issues = r.get("问题") or ""
        out.append(
            {
                "excel_row": r.get("Excel行号") or "",
                "source_pdf": r.get("来源PDF") or "",
                "literature_id": r.get("文献ID") or "",
                "enzyme": r.get("酶") or "",
                "substrate": r.get("底物") or "",
                "product": r.get("产物") or "",
                "evidence_type": r.get("证据类型") or "",
                "confidence_raw": r.get("原置信度") or "",
                "audit_verdict": verdict,
                "audit_issues": issues,
                "filter_flag_pathway_high_conf": "Y" if "推断证据却标为高置信" in issues else "N",
                "filter_flag_ai_notes_truncated": "Y" if "AI备注疑似截断" in issues else "N",
                "filter_flag_entity_not_in_text": "Y"
                if any(
                    x in issues
                    for x in (
                        "酶/基因名未在原文文本命中",
                        "底物名未在原文文本命中",
                        "产物名未在原文文本命中",
                    )
                )
                else "N",
                **flags,
                # Promotion gate: only auto-pass may enter high-priority enrichment queues
                "enrichment_priority": "high"
                if verdict == "自动核验通过"
                else ("skip_placeholder" if verdict == "无效占位" else "low"),
            }
        )

    fields = list(out[0].keys()) if out else []
    with OUT_TSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(out)

    summary = json.loads(SUMMARY.read_text(encoding="utf-8")) if SUMMARY.exists() else {}
    report = {
        "date": date.today().isoformat(),
        "principle": "Flag != Delete; raw extraction is NOT curated truth",
        "imported_rows": len(out),
        "verdict_counts": dict(Counter(r["audit_verdict"] for r in out)),
        "enrichment_priority": dict(Counter(r["enrichment_priority"] for r in out)),
        "workbook_summary": summary,
        "outputs": {"flags_tsv": str(OUT_TSV)},
        "gates": {
            "may_promote_without_manual_review": "filter_flag_audit_pass=Y AND chem KEEP only",
            "must_not_treat_as_complete": "uncovered_pdfs=6535 / downloaded=10368",
            "source_file_duplicate": "already fixed on reactions_from_downloaded_pdfs.csv (2026-08-29)",
        },
    }
    OUT_REPORT.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    # Append note to curation layers doc if present
    note_path = ROOT / "docs/extraction_audit_status.md"
    note_path.write_text(
        f"""# Extraction Audit Status (2026-08-29)

**结论：当前 `reactions_from_downloaded_pdfs` 不能认定为「提取正确且完整」。**

| 审计结论 | 行数 | 占比 |
|----------|-----:|-----:|
| 自动核验通过 | 3784 | 22.9% |
| 疑似错误 | 3004 | 18.2% |
| 需人工复核 | 6614 | 40.0% |
| 无效占位 | 3116 | 18.9% |

## Coverage

- 抽取覆盖 PDF：**3833**
- 下载目录 PDF：**10368**
- **未覆盖：6535（63.0%）** → 提取不完整
- 疑似漏提文献：**1085**（见审计工作簿「疑似漏提候选」）

## Known quality issues

- Pathway_inference 标 High：**1341**
- ai_notes 疑似截断：**11130**
- 双 `source_file` 列：已在 CSV 修复（逐行一致后删末列）

## Policy

```text
Raw Extraction = high-recall evidence records (keep)
        ↓ audit flags (Flag ≠ Delete)
Candidate queue: 自动核验通过 → high priority enrichment
                 疑似错误/需复核 → human review queue
                 无效占位 → placeholder (not events)
        ↓
SSOT promotion only with explicit --promote + audit_pass ∩ chem KEEP
```

Artifacts:

- Workbook: `output/reactions_xlsx_audit/reactions_from_downloaded_pdfs_audit.xlsx`
- Flags: `{OUT_TSV}`
- Import report: `{OUT_REPORT}`
""",
        encoding="utf-8",
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
