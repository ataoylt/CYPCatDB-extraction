#!/usr/bin/env python3
"""
Re-extract from literature MD/PDF and compare with original extraction rows.

Stratified sample by audit verdict. Does not modify SSOT or raw CSV.

Usage:
  python scripts/reextract_verify_sample.py
  python scripts/reextract_verify_sample.py --per-class 5 --seed 42
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import random
import re
import sys
import time
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

_RE_CYP = re.compile(r"CYP\d{1,3}[A-Z]?\d*", re.I)


def _norm(s: str) -> str:
    s = (s or "").strip().lower()
    s = re.sub(r"\s+", " ", s)
    return s.replace("−", "-").replace("–", "-")


def _enz(s: str) -> str:
    m = _RE_CYP.search(s or "")
    return m.group(0).upper() if m else _norm(s).upper()


def _event_key(enzyme: str, substrate: str, product: str) -> str:
    return "|".join([_enz(enzyme), _norm(substrate), _norm(product)])


def _load_env() -> None:
    env = ROOT / ".env"
    if not env.is_file():
        return
    for line in env.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        k, v = k.strip(), v.strip().strip('"').strip("'")
        if k and k not in os.environ:
            os.environ[k] = v


def _soft_match(a: str, b: str) -> bool:
    na, nb = _norm(a), _norm(b)
    if not na or not nb:
        return False
    if na == nb:
        return True
    if na in nb or nb in na:
        return True
    # CYP family-level soft
    ea, eb = _enz(a), _enz(b)
    return bool(ea and eb and ea == eb and (na[:8] == nb[:8] or na in nb or nb in na))


def match_events(
    original: list[dict[str, str]],
    reextracted: list[dict[str, str]],
) -> dict:
    orig_keys = [_event_key(r.get("酶") or "", r.get("底物") or "", r.get("产物") or "") for r in original]
    new_keys = [_event_key(r.get("酶") or "", r.get("底物") or "", r.get("产物") or "") for r in reextracted]
    orig_set = set(k for k in orig_keys if k != "||")
    new_set = set(k for k in new_keys if k != "||")
    exact = orig_set & new_set

    # soft recall: original event found in reextract by soft enzyme+sub+prod
    soft_hit = 0
    soft_miss_examples = []
    for r in original:
        o_e, o_s, o_p = r.get("酶") or "", r.get("底物") or "", r.get("产物") or ""
        if not (o_e or o_s or o_p):
            continue
        found = False
        for n in reextracted:
            if (
                _soft_match(o_e, n.get("酶") or "")
                and _soft_match(o_s, n.get("底物") or "")
                and _soft_match(o_p, n.get("产物") or "")
            ):
                found = True
                break
            # enzyme+substrate enough if product empty on one side
            if _soft_match(o_e, n.get("酶") or "") and _soft_match(o_s, n.get("底物") or "") and (
                not _norm(o_p) or not _norm(n.get("产物") or "") or _soft_match(o_p, n.get("产物") or "")
            ):
                found = True
                break
        if found:
            soft_hit += 1
        else:
            if len(soft_miss_examples) < 3:
                soft_miss_examples.append(f"{o_e} | {o_s} → {o_p}")

    nonempty_orig = sum(1 for r in original if (r.get("酶") or r.get("底物") or r.get("产物") or "").strip())
    return {
        "original_rows": len(original),
        "reextract_rows": len(reextracted),
        "exact_event_overlap": len(exact),
        "orig_unique_events": len(orig_set),
        "new_unique_events": len(new_set),
        "exact_recall_of_orig_events": round(len(exact) / len(orig_set), 4) if orig_set else None,
        "soft_recovered_orig_rows": soft_hit,
        "soft_recall_of_orig_rows": round(soft_hit / nonempty_orig, 4) if nonempty_orig else None,
        "soft_miss_examples": soft_miss_examples,
        "new_only_events": len(new_set - orig_set),
        "lost_events": len(orig_set - new_set),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-class", type=int, default=4, help="PDFs per audit verdict class")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/reextract_verify",
    )
    ap.add_argument("--classes", type=str, default="自动核验通过,疑似错误,需人工复核")
    args = ap.parse_args()

    _load_env()
    from p450_data_crew import build_llm
    from pdf_corpus_extract import extract_one_pdf

    audit = list(
        csv.DictReader((ROOT / "output/reactions_xlsx_audit/row_audit.csv").open(encoding="utf-8-sig"))
    )
    raw = list(
        csv.DictReader((ROOT / "output/reactions_from_downloaded_pdfs.csv").open(encoding="utf-8-sig"))
    )
    by_pdf: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in raw:
        sf = (r.get("source_file") or "").strip()
        if sf:
            by_pdf[sf].append(r)

    # pick dominant audit verdict per PDF
    pdf_verdict: dict[str, Counter] = defaultdict(Counter)
    for r in audit:
        sf = (r.get("来源PDF") or "").strip()
        v = (r.get("审计结论") or "").strip()
        if sf and v:
            pdf_verdict[sf][v] += 1

    pdf_main = {sf: c.most_common(1)[0][0] for sf, c in pdf_verdict.items()}
    classes = [c.strip() for c in args.classes.split(",") if c.strip()]
    rng = random.Random(args.seed)

    selected: list[tuple[str, str]] = []
    for cls in classes:
        pool = [sf for sf, v in pdf_main.items() if v == cls and sf in by_pdf]
        # prefer PDFs that still exist
        pool = [sf for sf in pool if (ROOT / "output/pdfs" / sf).is_file()]
        rng.shuffle(pool)
        for sf in pool[: args.per_class]:
            selected.append((sf, cls))

    args.out_dir.mkdir(parents=True, exist_ok=True)
    llm = build_llm()
    print(f"[reextract] sample PDFs: {len(selected)}", flush=True)

    detail_rows: list[dict] = []
    per_class_stats: dict[str, list] = defaultdict(list)

    for i, (sf, cls) in enumerate(selected, 1):
        pdf_path = ROOT / "output/pdfs" / sf
        original = by_pdf.get(sf, [])
        t0 = time.time()
        print(f"  [{i}/{len(selected)}] {cls} | {sf} | orig_rows={len(original)} …", flush=True)
        try:
            new_rows = extract_one_pdf(pdf_path, ROOT, llm)
        except Exception as exc:
            new_rows = []
            err = str(exc)[:200]
            print(f"    ERROR {err}", flush=True)
        else:
            err = ""
        elapsed = round(time.time() - t0, 1)
        m = match_events(original, new_rows)
        m.update(
            {
                "source_pdf": sf,
                "audit_class": cls,
                "elapsed_sec": elapsed,
                "error": err,
            }
        )
        detail_rows.append(m)
        per_class_stats[cls].append(m)
        print(
            f"    reextract={m['reextract_rows']} exact_recall={m['exact_recall_of_orig_events']} "
            f"soft_recall={m['soft_recall_of_orig_rows']} ({elapsed}s)",
            flush=True,
        )

        # save side-by-side sample
        side = args.out_dir / f"side_by_side_{pdf_path.stem}.json"
        side.write_text(
            json.dumps(
                {
                    "source_pdf": sf,
                    "audit_class": cls,
                    "match": m,
                    "original": [
                        {
                            "酶": r.get("酶"),
                            "底物": r.get("底物"),
                            "产物": r.get("产物"),
                            "reaction_type": r.get("reaction_type"),
                            "evidence_type": r.get("evidence_type"),
                        }
                        for r in original
                    ],
                    "reextract": [
                        {
                            "酶": r.get("酶"),
                            "底物": r.get("底物"),
                            "产物": r.get("产物"),
                            "reaction_type": r.get("reaction_type"),
                            "evidence_type": r.get("evidence_type"),
                        }
                        for r in new_rows
                    ],
                },
                indent=2,
                ensure_ascii=False,
            ),
            encoding="utf-8",
        )

    def _avg(vals):
        vals = [v for v in vals if v is not None]
        return round(sum(vals) / len(vals), 4) if vals else None

    summary = {
        "date": date.today().isoformat(),
        "seed": args.seed,
        "per_class": args.per_class,
        "n_pdfs": len(selected),
        "overall": {
            "mean_exact_recall": _avg([d["exact_recall_of_orig_events"] for d in detail_rows]),
            "mean_soft_recall": _avg([d["soft_recall_of_orig_rows"] for d in detail_rows]),
            "pdfs_with_any_reextract": sum(1 for d in detail_rows if d["reextract_rows"] > 0),
            "pdfs_with_zero_reextract": sum(1 for d in detail_rows if d["reextract_rows"] == 0),
            "pdfs_exact_recall_ge_0.5": sum(
                1 for d in detail_rows if (d["exact_recall_of_orig_events"] or 0) >= 0.5
            ),
            "pdfs_soft_recall_ge_0.5": sum(
                1 for d in detail_rows if (d["soft_recall_of_orig_rows"] or 0) >= 0.5
            ),
        },
        "by_audit_class": {},
        "details": detail_rows,
    }
    for cls, items in per_class_stats.items():
        summary["by_audit_class"][cls] = {
            "n": len(items),
            "mean_exact_recall": _avg([d["exact_recall_of_orig_events"] for d in items]),
            "mean_soft_recall": _avg([d["soft_recall_of_orig_rows"] for d in items]),
            "zero_reextract": sum(1 for d in items if d["reextract_rows"] == 0),
        }

    out_json = args.out_dir / "reextract_verify_report.json"
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    md = [
        "# Re-extraction verification (stratified sample)",
        "",
        f"Date: {summary['date']}",
        f"Sample: {summary['n_pdfs']} PDFs ({args.per_class} per class), seed={args.seed}",
        "",
        "## Overall",
        "",
        f"- mean exact event recall: **{summary['overall']['mean_exact_recall']}**",
        f"- mean soft recall (orig rows recovered): **{summary['overall']['mean_soft_recall']}**",
        f"- PDFs with any re-extract rows: {summary['overall']['pdfs_with_any_reextract']} / {summary['n_pdfs']}",
        f"- PDFs soft_recall ≥ 0.5: {summary['overall']['pdfs_soft_recall_ge_0.5']}",
        "",
        "## By audit class",
        "",
        "| class | n | mean exact recall | mean soft recall | zero reextract |",
        "|-------|--:|------------------:|-----------------:|---------------:|",
    ]
    for cls, st in summary["by_audit_class"].items():
        md.append(
            f"| {cls} | {st['n']} | {st['mean_exact_recall']} | {st['mean_soft_recall']} | {st['zero_reextract']} |"
        )
    md += [
        "",
        "## Interpretation",
        "",
        "- Soft recall high → 原文仍含对应催化信息，可再次抽出（允许名称变体）。",
        "- Exact recall low / soft high → 内容在，但表述不稳定（非确定性 LLM）。",
        "- Both low → 原抽取可能不稳或依赖图表/SI，正文重抽困难。",
        "",
        f"Full report: `{out_json}`",
    ]
    out_md = args.out_dir / "reextract_verify_summary.md"
    out_md.write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))
    print(f"\nReport → {out_json}")


if __name__ == "__main__":
    main()
