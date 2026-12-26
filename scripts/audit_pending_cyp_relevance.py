#!/usr/bin/env python3
"""
Audit pending literature for plant CYP catalysis relevance.

Examples:
  python scripts/audit_pending_cyp_relevance.py
  python scripts/audit_pending_cyp_relevance.py --strategy strategy3
  python scripts/audit_pending_cyp_relevance.py --input output/foo.csv --label strategy3
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import time
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from literature_pipeline import fetch_record_by_doi, fetch_record_by_pmid
from literature_search_strategy import (
    _FUNCTIONAL_IN_TEXT,
    hit_text_blob,
    is_blacklisted_hit,
    is_genome_only_water,
)

STRATEGY_FILES = {
    "strategy12": "literature_manual_download_pending_strategy12",
    "strategy3": "literature_manual_download_pending_strategy3",
}

_CYP_GENE_ID = re.compile(r"\bCYP\d{2,4}[A-Z0-9]*\b", re.I)
_CYP = re.compile(
    r"cytochrome\s+p450|\bcyp\d|\bp450\b|p450\s+monooxygenase|p450\s+reductase|cyp716|cyp72|cyp80|cyp88|cyp98|cyp73",
    re.I,
)
_PLANT = re.compile(
    r"\bplant(s)?\b|arabidopsis|tobacco|yeast.*biosynth|saccharomyces|nicotiana|"
    r"medicinal\s+plant|camptotheca|artemisia|panax|ginseng|stephania|catharanthus|"
    r"hordeum|barley|citrus|tomato|prunus|isodon|pueraria|hedera|melia|glycyrrh|"
    r"sorghum|berberis|catharanthus|papaver|artemisia|glycyrrhiza|ipomoea|zea\s+mays",
    re.I,
)
_CATALYSIS = re.compile(
    r"cataly|hydroxylation|oxidation|conversion|in\s+vitro|heterologous\s+expression|"
    r"functional\s+(character|identif|assay)|biochemical\s+character|substrate|microsome|"
    r"de\s+novo\s+biosynth|biosynthetic\s+pathway|enzyme\s+activity|purification\s+and\s+properties",
    re.I,
)
_INSECT_CYP_PRIMARY = re.compile(
    r"\bCYP6[A-Z]{1,3}\d|\bCYP9[A-Z]\d[a-z]?\b|"
    r"insect\s+cytochrome\s+p450\s+database|"
    r"(spodoptera|plutella|pagio|fruit\s+borer|specialist\s+herbivore).{0,80}cytochrome\s+p450|"
    r"cytochrome\s+p450.{0,80}(spodoptera|plutella|pagio|fruit\s+borer|specialist\s+herbivore)|"
    r"pyrethroid\s+resistance|esfenvalerate\s+resistance",
    re.I,
)
_NON_PLANT_ANIMAL = re.compile(
    r"\bhuman\b|\bclinical\b|\bcancer\b|aldosterone|cyp11b|rat\s+brain|"
    r"debrisoquine|drug\s+metabolism|morphine\s+analgesia",
    re.I,
)
_ANIMAL_MICROSOME = re.compile(
    r"liver\s+microsome|hepatic\s+cytochrome|rat\s+liver|bacillus\s+megaterium|"
    r"p450\s+bm3|pigments?\s+of\s+rat\s+liver",
    re.I,
)
_NO_CYP_FOCUS = re.compile(
    r"chalcone\s+synthase|abc\s+transporter|photoreceptor|myb\s+transcription|"
    r"hepatoprotect|antioxidant\s+capacity|knockdown\s+of.*chsl|psnchs7|"
    r"non-p450\s+hydroxylase|squalene\s+epoxidase(?!\s+and\s+cyp)|"
    r"microtubule|chloroplast\s+transformation|codon\s+choice|ribulose\s+diphosphate",
    re.I,
)
_REVIEW = re.compile(r"\breview\b|\brecent\s+advances\b|\bdeciphering\b.*pathway\s+elucidation", re.I)
_FUNGAL_PRIMARY = re.compile(r"fungal\s+(indole\s+)?alkaloid|streptomyces|marine-derived", re.I)
_CORAL = re.compile(r"\bcoral\b", re.I)


def _strip_html(text: str) -> str:
    return re.sub(r"<[^>]+>", " ", text)


def classify(text: str) -> tuple[str, str, list[str]]:
    """Return (verdict, tier, reasons)."""
    title_only = text.split("\n", 1)[0]
    abstract_part = text.split("\n", 1)[1] if "\n" in text else ""
    t = text.lower()

    if is_blacklisted_hit({"title": title_only, "abstractText": abstract_part}):
        return "not_relevant", "exclude", ["blacklist_hit"]

    if _NON_PLANT_ANIMAL.search(title_only) and not _PLANT.search(text):
        return "not_relevant", "exclude", ["human_or_clinical_cyp"]

    if _INSECT_CYP_PRIMARY.search(text):
        return "not_relevant", "exclude", ["insect_cyp_focus"]

    if _CORAL.search(text):
        return "not_relevant", "exclude", ["coral_not_plant_cyp"]

    if _ANIMAL_MICROSOME.search(text) and not _PLANT.search(text):
        return "not_relevant", "exclude", ["animal_microsome_p450"]

    has_cyp = bool(_CYP.search(text) or _CYP_GENE_ID.search(text))
    has_plant = bool(_PLANT.search(text))
    has_catalysis = bool(_CATALYSIS.search(text))
    genome_water = is_genome_only_water({"title": text, "abstractText": text})
    functional = bool(_FUNCTIONAL_IN_TEXT.search(text))

    if _NO_CYP_FOCUS.search(title_only) and not _CYP_GENE_ID.search(text):
        return "not_relevant", "exclude", ["no_plant_cyp_focus"]

    if not has_cyp:
        if _NO_CYP_FOCUS.search(text):
            return "not_relevant", "exclude", ["no_plant_cyp_focus"]
        if has_catalysis and has_plant:
            return "marginal", "review", ["plant_pathway_but_cyp_not_in_text"]
        return "not_relevant", "exclude", ["no_cyp_mention"]

    if _NO_CYP_FOCUS.search(text) and not has_catalysis:
        return "marginal", "review", ["cyp_adjacent_not_catalytic_core"]

    if _FUNGAL_PRIMARY.search(text) and not has_plant:
        return "marginal", "review", ["fungal_primary_may_have_plant_homolog"]

    if genome_water and not functional:
        return "weak_omics", "low", ["genome_transcriptome_without_functional_cyp"]

    if has_cyp and has_catalysis and (has_plant or "yeast" in t or "saccharomyces" in t):
        if _REVIEW.search(text) and not re.search(r"characteri[sz]", text, re.I):
            return "relevant_pathway", "medium", ["review_or_methods_with_cyp_context"]
        return "relevant_catalysis", "high", ["plant_cyp_with_catalytic_or_functional_evidence"]

    if has_cyp and has_plant:
        return "relevant_pathway", "medium", ["plant_cyp_pathway_engineering"]

    if has_cyp:
        return "marginal", "review", ["cyp_mention_needs_manual_check"]

    return "not_relevant", "exclude", ["fallback_not_relevant"]


def _confident_title_only(verdict: str, tier: str) -> bool:
    if tier == "exclude" and verdict == "not_relevant":
        return True
    if verdict in ("relevant_catalysis", "relevant_pathway") and tier in ("high", "medium"):
        return True
    if verdict == "weak_omics":
        return True
    return False


def audit_rows(
    rows: list[dict[str, str]],
    *,
    fetch_abstracts: str = "auto",
) -> list[dict[str, str]]:
    """fetch_abstracts: always | never | auto (title-first, fetch if uncertain)."""
    audit_rows_out: list[dict[str, str]] = []
    fetched = 0

    for i, row in enumerate(rows, 1):
        title = _strip_html(str(row.get("title") or ""))
        pmid = str(row.get("pmid") or "").strip()
        doi = str(row.get("doi") or "").strip()

        title_verdict, title_tier, _ = classify(title)
        hit = None
        text_source = "title_only"

        need_fetch = fetch_abstracts == "always"
        if fetch_abstracts == "auto" and not _confident_title_only(title_verdict, title_tier):
            need_fetch = True

        if need_fetch:
            if pmid:
                hit = fetch_record_by_pmid(pmid)
            elif doi:
                hit = fetch_record_by_doi(doi)
            if hit:
                fetched += 1
                text_source = "title+abstract"

        text = hit_text_blob(hit) if hit else title
        verdict, tier, reasons = classify(text)
        audit_rows_out.append(
            {
                **row,
                "cyp_relevance_verdict": verdict,
                "cyp_relevance_tier": tier,
                "cyp_relevance_reasons": "; ".join(reasons),
                "audit_text_source": text_source,
            }
        )
        if i % 50 == 0:
            print(f"  [{i}/{len(rows)}] abstracts_fetched={fetched}", flush=True)
            time.sleep(0.15)

    return audit_rows_out


def write_audit_outputs(
    audit_rows_out: list[dict[str, str]],
    *,
    in_csv: Path,
    out_audit: Path,
    out_relevant: Path,
    out_summary: Path,
) -> None:
    if not audit_rows_out:
        raise SystemExit("No rows to write")

    fields = list(audit_rows_out[0].keys())
    with out_audit.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(audit_rows_out)

    relevant = [
        r
        for r in audit_rows_out
        if r["cyp_relevance_verdict"] in ("relevant_catalysis", "relevant_pathway")
    ]
    with out_relevant.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(relevant)

    vc = Counter(r["cyp_relevance_verdict"] for r in audit_rows_out)
    tc = Counter(r["cyp_relevance_tier"] for r in audit_rows_out)
    excluded = [r for r in audit_rows_out if r["cyp_relevance_tier"] == "exclude"]
    weak = [r for r in audit_rows_out if r["cyp_relevance_verdict"] == "weak_omics"]
    marginal = [r for r in audit_rows_out if r["cyp_relevance_verdict"] == "marginal"]

    lines = [
        f"input={in_csv.name}",
        f"total={len(audit_rows_out)}",
        f"relevant_catalysis={vc.get('relevant_catalysis', 0)}",
        f"relevant_pathway={vc.get('relevant_pathway', 0)}",
        f"relevant_total={len(relevant)}",
        f"weak_omics={vc.get('weak_omics', 0)}",
        f"marginal={vc.get('marginal', 0)}",
        f"not_relevant={vc.get('not_relevant', 0)}",
        f"tier_high={tc.get('high', 0)} tier_medium={tc.get('medium', 0)} tier_low={tc.get('low', 0)} tier_exclude={tc.get('exclude', 0)}",
        "",
        "判定标准（PCYPCatDB 植物 CYP 催化反应导向）:",
        "- relevant_catalysis: 植物 CYP + 催化/功能验证（in vitro、异源表达、羟基化等）",
        "- relevant_pathway: 植物 P450 代谢通路工程/异源合成，含明确 CYP 步骤",
        "- weak_omics: 组学/基因组鉴定为主，缺乏功能验证表述",
        "- marginal: 边界条目，建议人工复核",
        "- not_relevant: 与植物 CYP 催化无关（昆虫/人类/非 CYP 核心等）",
        "",
        f"建议优先下载: {out_relevant.name} ({len(relevant)} 条)",
        f"完整审计: {out_audit.name}",
        "",
        "== 建议排除 (not_relevant) 前50条 ==",
    ]
    for r in excluded[:50]:
        lines.append(
            f"- [{r.get('pmid') or r.get('doi')}] {r.get('title', '')[:100]} | {r['cyp_relevance_reasons']}"
        )
    if len(excluded) > 50:
        lines.append(f"... 另有 {len(excluded) - 50} 条，见 CSV")
    lines += ["", "== 建议人工复核 (marginal) 前30条 =="]
    for r in marginal[:30]:
        lines.append(
            f"- [{r.get('pmid') or r.get('doi')}] {r.get('title', '')[:100]} | {r['cyp_relevance_reasons']}"
        )
    if len(marginal) > 30:
        lines.append(f"... 另有 {len(marginal) - 30} 条，见 CSV")
    lines += ["", "== 组学为主 (weak_omics) 前20条 =="]
    for r in weak[:20]:
        lines.append(
            f"- [{r.get('pmid') or r.get('doi')}] {r.get('title', '')[:100]} | {r['cyp_relevance_reasons']}"
        )
    if len(weak) > 20:
        lines.append(f"... 另有 {len(weak) - 20} 条，见 CSV")

    out_summary.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print("\n=== CYP 相关性核对完成 ===")
    print(f"高相关 catalysis: {vc.get('relevant_catalysis', 0)}")
    print(f"中相关 pathway:   {vc.get('relevant_pathway', 0)}")
    print(f"建议下载合计:     {len(relevant)}")
    print(f"组学为主(弱):     {vc.get('weak_omics', 0)}")
    print(f"边界待复核:       {vc.get('marginal', 0)}")
    print(f"建议排除:         {vc.get('not_relevant', 0)}")
    print(f"审计表: {out_audit}")
    print(f"相关清单: {out_relevant}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--strategy",
        choices=sorted(STRATEGY_FILES),
        default="strategy12",
        help="Preset input/output basename (default: strategy12)",
    )
    parser.add_argument("--input", help="Override input CSV path")
    parser.add_argument("--label", help="Override output basename prefix under output/")
    parser.add_argument(
        "--fetch-abstracts",
        choices=("auto", "always", "never"),
        default="auto",
        help="auto=仅对边界条目拉摘要; always=全部拉摘要; never=仅标题",
    )
    args = parser.parse_args()

    prefix = args.label or STRATEGY_FILES[args.strategy]
    out_dir = REPO / "output"
    in_csv = Path(args.input).expanduser() if args.input else out_dir / f"{prefix}.csv"
    if not in_csv.is_absolute():
        in_csv = REPO / in_csv

    out_audit = out_dir / f"{prefix}_cyp_audit.csv"
    out_relevant = out_dir / f"{prefix}_cyp_relevant.csv"
    out_summary = out_dir / f"{prefix}_cyp_audit.txt"

    if not in_csv.is_file():
        raise SystemExit(f"Missing input: {in_csv}")

    rows = list(csv.DictReader(in_csv.open(encoding="utf-8-sig")))
    print(f"Auditing {len(rows)} records from {in_csv.name} …")
    audited = audit_rows(rows, fetch_abstracts=args.fetch_abstracts)
    write_audit_outputs(
        audited,
        in_csv=in_csv,
        out_audit=out_audit,
        out_relevant=out_relevant,
        out_summary=out_summary,
    )


if __name__ == "__main__":
    main()
