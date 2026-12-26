#!/usr/bin/env python3
"""Compare PDF reaction extraction: DeepSeek vs OpenAI on the same 5 papers."""

from __future__ import annotations

import csv
import json
import os
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from dotenv import load_dotenv

load_dotenv(REPO / ".env")

from literature_pipeline import fetch_record_by_pmid
from pdf_corpus_extract import extract_one_pdf

TEST_PMIDS = [
    "11135113",
    "22875608",
    "26166409",
    "27688619",
    "28008473",
]

OUT_DIR = REPO / "output" / "llm_extract_compare_5papers"
OUT_CSV = OUT_DIR / "comparison_detail.csv"
OUT_JSON = OUT_DIR / "comparison_full.json"
OUT_MD = OUT_DIR / "comparison_summary.md"


def _build_llm_for_backend(backend: str):
    os.environ["LLM_BACKEND"] = backend
    from importlib import reload
    import p450_data_crew

    reload(p450_data_crew)
    return p450_data_crew.build_llm()


def _row_signature(row: dict[str, str]) -> str:
    parts = [
        row.get("酶", ""),
        row.get("底物", ""),
        row.get("产物", ""),
        row.get("evidence_type", ""),
        row.get("reaction_type", ""),
    ]
    return " | ".join(p.strip() for p in parts if p.strip())


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    pdf_dir = REPO / "output" / "pdfs"
    max_chars = (os.environ.get("P450_PDF_EXTRACT_MAX_CHARS") or "20000").strip()
    os.environ["P450_PDF_EXTRACT_MAX_CHARS"] = max_chars

    backends = ["deepseek", "openai"]
    all_results: list[dict] = []
    detail_rows: list[dict[str, str]] = []

    for pmid in TEST_PMIDS:
        pdf = pdf_dir / f"{pmid}.pdf"
        if not pdf.is_file():
            print(f"SKIP missing {pdf.name}")
            continue
        hit = fetch_record_by_pmid(pmid)
        title = str((hit or {}).get("title") or pmid)

        for backend in backends:
            print(f"\n=== {backend} | {pmid} ===", flush=True)
            t0 = time.time()
            error = ""
            rows: list[dict[str, str]] = []
            try:
                llm = _build_llm_for_backend(backend)
                rows = extract_one_pdf(pdf, REPO, llm)
            except Exception as e:
                error = str(e)[:500]
            elapsed = time.time() - t0

            rec = {
                "pmid": pmid,
                "title": title,
                "backend": backend,
                "model": os.environ.get("DEEPSEEK_MODEL" if backend == "deepseek" else "OPENAI_MODEL", ""),
                "row_count": len(rows),
                "elapsed_sec": round(elapsed, 1),
                "error": error,
                "rows": rows,
            }
            all_results.append(rec)

            for i, row in enumerate(rows, 1):
                detail_rows.append(
                    {
                        "pmid": pmid,
                        "backend": backend,
                        "row_idx": str(i),
                        "酶": row.get("酶", ""),
                        "底物": row.get("底物", ""),
                        "产物": row.get("产物", ""),
                        "reaction_type": row.get("reaction_type", ""),
                        "evidence_type": row.get("evidence_type", ""),
                        "confidence": row.get("confidence", ""),
                        "ai_notes": (row.get("ai_notes", "") or "")[:200],
                    }
                )
            if not rows:
                detail_rows.append(
                    {
                        "pmid": pmid,
                        "backend": backend,
                        "row_idx": "0",
                        "酶": "",
                        "底物": "",
                        "产物": "",
                        "reaction_type": "",
                        "evidence_type": "",
                        "confidence": "",
                        "ai_notes": error or "no_rows",
                    }
                )
            print(f"  -> {len(rows)} rows in {elapsed:.1f}s", flush=True)

    with OUT_JSON.open("w", encoding="utf-8") as f:
        json.dump(
            [{k: v for k, v in r.items() if k != "rows"} | {"rows": r["rows"]} for r in all_results],
            f,
            ensure_ascii=False,
            indent=2,
        )

    fields = [
        "pmid",
        "backend",
        "row_idx",
        "酶",
        "底物",
        "产物",
        "reaction_type",
        "evidence_type",
        "confidence",
        "ai_notes",
    ]
    with OUT_CSV.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(detail_rows)

    lines = [
        "# DeepSeek vs OpenAI · 5 篇 PDF 抽取对比",
        "",
        f"- 统一 `P450_PDF_EXTRACT_MAX_CHARS={max_chars}`",
        f"- DeepSeek: `{os.getenv('DEEPSEEK_MODEL', 'deepseek-chat')}` @ `{os.getenv('DEEPSEEK_API_BASE', '')}`",
        f"- OpenAI: `{os.getenv('OPENAI_MODEL', '')}` @ `{os.getenv('OPENAI_API_BASE', '')}`",
        "",
        "## 汇总",
        "",
        "| PMID | 标题 | DeepSeek 行数 | OpenAI 行数 | DS 耗时(s) | OAI 耗时(s) |",
        "|------|------|---------------|-------------|------------|-------------|",
    ]

    by_pmid: dict[str, dict[str, dict]] = {}
    for r in all_results:
        by_pmid.setdefault(r["pmid"], {})[r["backend"]] = r

    for pmid in TEST_PMIDS:
        if pmid not in by_pmid:
            continue
        ds = by_pmid[pmid].get("deepseek", {})
        oa = by_pmid[pmid].get("openai", {})
        title = (ds.get("title") or oa.get("title") or pmid)[:50].replace("|", "/")
        lines.append(
            f"| {pmid} | {title} | {ds.get('row_count', '-')} | {oa.get('row_count', '-')} "
            f"| {ds.get('elapsed_sec', '-')} | {oa.get('elapsed_sec', '-')} |"
        )

    lines += ["", "## 逐篇反应签名对比", ""]
    for pmid in TEST_PMIDS:
        if pmid not in by_pmid:
            continue
        lines.append(f"### PMID {pmid}")
        for backend in backends:
            r = by_pmid[pmid].get(backend, {})
            lines.append(f"**{backend}** ({r.get('row_count', 0)} rows, {r.get('error', '')})")
            for row in r.get("rows", []):
                lines.append(f"- {_row_signature(row)}")
        ds_sigs = {_row_signature(x) for x in by_pmid[pmid].get("deepseek", {}).get("rows", [])}
        oa_sigs = {_row_signature(x) for x in by_pmid[pmid].get("openai", {}).get("rows", [])}
        both = ds_sigs & oa_sigs
        lines.append(f"- 交集: {len(both)} | 仅 DeepSeek: {len(ds_sigs - oa_sigs)} | 仅 OpenAI: {len(oa_sigs - ds_sigs)}")
        lines.append("")

    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_MD}")
    print(f"Wrote {OUT_CSV}")


if __name__ == "__main__":
    main()
