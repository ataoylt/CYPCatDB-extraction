#!/usr/bin/env python3
"""Fill missing substrate/product on incomplete ESP rows from local papers.

The 264 incomplete triples are not ChemDraw/SMILES work and are not empty-span
Gold recovery. This script only asks the paper for a direct catalytic step.
Does not run recover_claims_strict. Does not write into the 1466 gold table.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

from dotenv import load_dotenv

load_dotenv(REPO / ".env", override=False)

from backfill_missing_spans_from_local_lit import (  # noqa: E402
    KB,
    _index_literature,
    _keys_for_row,
    _load_text,
    chem_name_ok,
    is_complete_esp,
)
from recover_empty_spans_alias_llm import (  # noqa: E402
    _parse_json_object,
    _quote_in_text,
    enzyme_needles,
)

REPORT = REPO / "output" / "np_biosynth" / "incomplete_esp_from_lit_report.json"
DICT_PATH = REPO / "output" / "np_biosynth" / "compound_smiles_dictionary.csv"

_GENERIC = re.compile(
    r"(?i)^(polyketide|macrolide|alkaloid|terpenoid|natural product|cluster|"
    r"pathway|intermediate|metabolite|substrate|product|pks|aglycone|"
    r"cytochrome p450|p450)$"
)
_PATHWAY_ONLY = re.compile(
    r"(?i)\b(biosynthetic gene cluster|BGC|putative cytochrome|encode[sd]? putative)\b"
)


def _completeness(sub: str, prod: str) -> str:
    if chem_name_ok(sub) and chem_name_ok(prod):
        return "complete_esp"
    if chem_name_ok(sub) and not chem_name_ok(prod):
        return "missing_product"
    if chem_name_ok(prod) and not chem_name_ok(sub):
        return "missing_substrate"
    return "enzyme_only"


def _acceptable_chem(name: str, article: str) -> bool:
    n = (name or "").strip()
    if not chem_name_ok(n) or _GENERIC.match(n):
        return False
    if len(n) < 4:
        return False
    if n.lower() not in article.lower() and n not in article:
        return False
    return True


def _row_key(row: dict[str, str]) -> str:
    return "|".join(
        [
            (row.get("pmid") or "").strip(),
            (row.get("酶") or "").strip(),
            (row.get("基因") or "").strip(),
            (row.get("completeness") or "").strip(),
        ]
    )


def _payload(row: dict[str, str], key: str) -> dict[str, str]:
    return {
        "key": key,
        "pmid": row.get("pmid") or "",
        "organism": row.get("source_organism") or "",
        "enzyme": row.get("酶") or "",
        "gene": row.get("基因") or "",
        "current_substrate": row.get("底物") or "",
        "current_product": row.get("产物") or "",
        "pathway_family": row.get("pathway_family") or "",
        "evidence_level": row.get("evidence_level") or "",
        "enzyme_aliases": "; ".join(enzyme_needles(row.get("酶") or "", row.get("基因") or "")[:8]),
    }


def _prompt(events: list[dict[str, str]], article_text: str, filename: str) -> list[dict[str, str]]:
    system = (
        "你是天然产物生物合成 P450 文献抽取助手。只根据全文，不要编造。"
        "只输出合法 JSON。"
    )
    user = (
        "下列记录酶名已有，但底物和/或产物缺失（不完整三元组）。"
        "请只在全文里找该酶的直接催化步骤。\n"
        "规则：\n"
        "1. 仅当原文明确写该酶转化/羟基化/氧化 某底物 → 某产物 时才 found=true；\n"
        "2. substrate、product 必须是全文出现的化合物名，禁止用整条通路终产物"
        "（如 stambomycin、erythromycin）冒充直接底物，除非原文明说该酶作用于该分子；\n"
        "3. BGC 里只有“putative P450 / post-PKS hydroxylation”、没有中间体名称 → found=false；\n"
        "4. supporting_sentence 必须是全文连续原句；\n"
        "5. 一侧能确定、另一侧不能，可只填一侧，另一侧留空，found 仍可为 true。\n\n"
        "输出 JSON：\n"
        '{"items":[{"key":"","found":true,"substrate":"","product":"",'
        '"reaction_type":"","supporting_sentence":"","missing_reason":""}]}\n\n'
        f"事件：\n{json.dumps(events, ensure_ascii=False)}\n\n"
        f"文件：{filename}\n\n全文：\n{article_text}\n"
    )
    return [{"role": "system", "content": system}, {"role": "user", "content": user}]


def _load_smiles_dict() -> dict[str, dict[str, str]]:
    if not DICT_PATH.is_file():
        return {}
    out: dict[str, dict[str, str]] = {}
    with DICT_PATH.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            name = (r.get("name") or "").strip()
            smi = (r.get("smiles") or "").strip()
            if name and smi:
                out[name.lower()] = {"smiles": smi, "source": r.get("source") or "dictionary"}
    return out


def _apply_chem(row: dict[str, str], side: str, name: str, smiles_map: dict[str, dict[str, str]]) -> None:
    col = "底物" if side == "substrate" else "产物"
    smi_col = "substrate_smiles" if side == "substrate" else "product_smiles"
    src_col = "substrate_smiles_source" if side == "substrate" else "product_smiles_source"
    st_col = "substrate_structure_status" if side == "substrate" else "product_structure_status"
    row[col] = name
    hit = smiles_map.get(name.lower())
    if hit:
        row[smi_col] = hit["smiles"]
        row[src_col] = hit["source"]
        row[st_col] = "resolved"
    else:
        row[smi_col] = row.get(smi_col) or ""
        row[src_col] = row.get(src_col) or ""
        row[st_col] = "pending" if name else "empty"


def _refresh_pair(row: dict[str, str]) -> None:
    sub = (row.get("底物") or "").strip()
    prod = (row.get("产物") or "").strip()
    row["completeness"] = _completeness(sub, prod)
    ss = row.get("substrate_structure_status") or ""
    ps = row.get("product_structure_status") or ""
    if not chem_name_ok(sub) or not chem_name_ok(prod):
        row["pair_structure_status"] = "incomplete_esp"
        row["gold_ready"] = "N"
        row["ml_benchmark_eligible"] = row.get("ml_benchmark_eligible") or "N"
        return
    if ss == "resolved" and ps == "resolved":
        row["pair_structure_status"] = "both_resolved"
    elif "pending" in (ss, ps):
        row["pair_structure_status"] = "pending_chemdraw"
    else:
        row["pair_structure_status"] = "partial"


def _article(row: dict[str, str], index: dict[str, dict[str, Path]]) -> tuple[str, str]:
    paths: dict[str, Path] = {}
    for k in _keys_for_row(row):
        if k in index:
            paths.update(index[k])
    if not paths:
        return "", ""
    return _load_text(paths)


def main() -> None:
    parser = argparse.ArgumentParser(description="Recover missing S/P for incomplete ESP from local literature")
    parser.add_argument("--limit-papers", type=int, default=0)
    parser.add_argument("--delay-sec", type=float, default=0.3)
    parser.add_argument("--max-chars", type=int, default=50000)
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    with KB.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
        fields = list(rows[0].keys()) if rows else []

    targets = [(i, r) for i, r in enumerate(rows) if not is_complete_esp(r)]
    stats: Counter[str] = Counter()
    stats["incomplete_before"] = len(targets)
    index = _index_literature()
    smiles_map = _load_smiles_dict()

    from llm_retry import llm_call_with_retry
    from p450_data_crew import build_llm

    llm = build_llm()
    by_pmid: dict[str, list[tuple[int, dict[str, str]]]] = defaultdict(list)
    for i, row in targets:
        pmid = (row.get("pmid") or "").strip() or f"nopmid:{i}"
        by_pmid[pmid].append((i, row))
    papers = list(by_pmid.items())
    if args.limit_papers > 0:
        papers = papers[: args.limit_papers]

    filled_log: list[dict[str, Any]] = []
    for pi, (pmid, items) in enumerate(papers, start=1):
        sample = items[0][1]
        body, kind = _article(sample, index)
        if len(body) < 200:
            stats["no_text"] += len(items)
            continue
        text = body[: args.max_chars]
        uniq: dict[str, list[dict[str, str]]] = defaultdict(list)
        for _i, row in items:
            uniq[_row_key(row)].append(row)
        events = [_payload(grp[0], key) for key, grp in uniq.items()]
        print(f"[incomplete ESP {pi}/{len(papers)}] PMID={pmid} n={len(events)} src={kind}", flush=True)
        try:
            raw = llm_call_with_retry(llm, _prompt(events, text, kind or "article"))
            proposal = _parse_json_object(raw)
        except Exception as exc:
            stats["llm_error"] += 1
            print(f"  llm_error: {exc}", flush=True)
            continue
        by_key = {
            str(it.get("key")): it
            for it in (proposal.get("items") or [])
            if isinstance(it, dict) and it.get("key")
        }
        for key, grp in uniq.items():
            item = by_key.get(key) or {}
            if not item.get("found"):
                stats["not_in_paper"] += len(grp)
                continue
            sent = str(item.get("supporting_sentence") or "").strip()
            snapped = _quote_in_text(body, sent, str(item.get("quote_hint") or ""))
            if not snapped:
                stats["quote_miss"] += len(grp)
                continue
            if _PATHWAY_ONLY.search(snapped) and not re.search(
                r"(?i)\b(convert|hydroxylat|oxidiz|cataly[sz]e|incubated)\b", snapped
            ):
                stats["bgc_only_span"] += len(grp)
                continue
            sub = str(item.get("substrate") or "").strip()
            prod = str(item.get("product") or "").strip()
            ok_sub = _acceptable_chem(sub, body) if sub else False
            ok_prod = _acceptable_chem(prod, body) if prod else False
            if not ok_sub and not ok_prod:
                stats["names_not_in_text"] += len(grp)
                continue
            for row in grp:
                changed = []
                if ok_sub and not chem_name_ok(row.get("底物") or ""):
                    _apply_chem(row, "substrate", sub, smiles_map)
                    changed.append("substrate")
                if ok_prod and not chem_name_ok(row.get("产物") or ""):
                    _apply_chem(row, "product", prod, smiles_map)
                    changed.append("product")
                rt = str(item.get("reaction_type") or "").strip()
                if rt and not (row.get("reaction_type") or "").strip():
                    row["reaction_type"] = rt
                if snapped and not (row.get("claim段原文") or "").strip():
                    row["claim段原文"] = snapped[:800]
                elif snapped and chem_name_ok(sub or "") and chem_name_ok(prod or ""):
                    row["claim段原文"] = snapped[:800]
                note = "esp_from_lit:" + "+".join(changed or ["none"])
                old = (row.get("ai_notes") or "").strip()
                row["ai_notes"] = f"{old}; {note}".strip("; ") if old else note
                _refresh_pair(row)
                if changed:
                    stats["filled_rows"] += 1
                    if row["completeness"] == "complete_esp":
                        stats["now_complete_esp"] += 1
                    filled_log.append(
                        {
                            "pmid": pmid,
                            "enzyme": row.get("酶"),
                            "substrate": row.get("底物"),
                            "product": row.get("产物"),
                            "completeness": row["completeness"],
                        }
                    )
                else:
                    stats["no_change"] += 1
        time.sleep(args.delay_sec)

    stats["incomplete_after"] = sum(1 for r in rows if not is_complete_esp(r))
    if not args.dry_run:
        with KB.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        alias = REPO / "output" / "cyp_evidence_database.csv"
        if alias.is_file():
            with alias.open("w", encoding="utf-8-sig", newline="") as f:
                w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
                w.writeheader()
                w.writerows(rows)

    report = {"stats": dict(stats), "papers": len(papers), "filled_examples": filled_log[:80]}
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"stats": dict(stats), "papers": len(papers), "report": str(REPORT)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
