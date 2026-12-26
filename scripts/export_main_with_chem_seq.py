#!/usr/bin/env python3
"""Export main reactions table joined with SMILES and enzyme sequences."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

MAIN_DEFAULT = REPO / "output/reactions_from_downloaded_pdfs.csv"
SSOT_DEFAULT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
PUBCHEM_CACHE = REPO / "output/cache/pubchem_smiles.json"
MULTI_CACHE = REPO / "output/cache/smiles_multi_method.json"

ADD_COLS = [
    "substrate_smiles",
    "substrate_smiles_isomeric",
    "product_smiles",
    "product_smiles_isomeric",
    "enzyme_fasta",
    "protein_sequence",
    "substrate_smiles_source",
    "product_smiles_source",
    "sequence_source",
    "sequence_accession",
    "sequence_confidence",
    "chem_seq_match_method",
]

EN2CN = {
    "文献标题": "文献标题",
    "文献ID": "文献ID",
    "source_organism": "来源物种",
    "基因": "基因",
    "酶": "酶",
    "底物": "底物",
    "产物": "产物",
    "reaction_type": "反应类型",
    "evidence_type": "证据类型",
    "confidence": "置信度",
    "ai_notes": "AI备注",
    "cofactor": "辅因子",
    "catalytic_polarity": "催化极性",
    "review_flag": "复核标记",
    "genbank_id": "GenBank登录号",
    "uniprot_accession": "UniProt登录号",
    "enzyme_class": "酶分类",
    "non_cyp_warning": "非CYP警告",
    "text_section": "文本章节",
    "source_file": "来源PDF文件",
    "evidence_span": "证据原文片段",
    "evidence_start": "证据起始位置",
    "evidence_end": "证据结束位置",
    "section_name": "章节名称",
    "paragraph_id": "段落编号",
    "sentence_id": "句子编号",
    "source_sha256": "来源文件SHA256",
    "source_artifact_path": "来源Markdown路径",
    "span_match_method": "片段匹配方法",
    "segmentation_version": "分段版本",
    "evidence_status": "证据状态",
    "evidence_span_hash": "证据片段哈希",
    "evidence_score": "证据得分",
    "evidence_claim": "证据断言",
    "quote_hint": "引用提示句",
    "supporting_sentence": "支撑原文句",
    "extraction_confidence": "抽取置信度",
    "entity_aliases": "实体别名JSON",
    "publication_status": "发布状态",
    "dataset_version": "数据集版本",
    "provenance_version": "出处版本",
    "evidence_align_status": "证据对齐状态",
    "evidence_align_reason": "证据对齐原因",
    "span_literal_match": "片段字面回贴",
    "span_semantic_check": "片段语义核对",
    "substrate_smiles": "底物SMILES",
    "substrate_smiles_isomeric": "底物SMILES异构",
    "product_smiles": "产物SMILES",
    "product_smiles_isomeric": "产物SMILES异构",
    "enzyme_fasta": "酶FASTA",
    "protein_sequence": "酶蛋白序列",
    "substrate_smiles_source": "底物SMILES来源",
    "product_smiles_source": "产物SMILES来源",
    "sequence_source": "序列来源",
    "sequence_accession": "序列登录号",
    "sequence_confidence": "序列置信度",
    "chem_seq_match_method": "化学序列匹配方式",
    "sequence_available": "序列是否可用",
    "sequence_retrieval_method": "序列获取方法",
    "sequence_length": "序列长度",
    "gold_sequence_eligible": "Gold序列合格",
    "enzyme_name_resolved_from": "酶名解析来源",
    "enzyme_resolve_quote": "酶名解析原文依据",
}


def _norm(s: str) -> str:
    return (s or "").strip().lower()


def _pmid(row: dict[str, str]) -> str:
    lit = (row.get("文献ID") or "").strip()
    if "PMID:" in lit.upper():
        return lit.split(";")[0].split(":")[-1].strip()
    if lit.isdigit():
        return lit
    sf = (row.get("source_file") or "").strip()
    if sf.lower().endswith(".pdf"):
        return Path(sf).stem
    return ""


def _event_key(row: dict[str, str]) -> tuple[str, str, str, str]:
    return (
        _pmid(row),
        _norm(row.get("酶")),
        _norm(row.get("底物")),
        _norm(row.get("产物")),
    )


def _pick_smiles(rec: dict) -> tuple[str, str]:
    if not isinstance(rec, dict):
        return "", ""
    iso = (rec.get("isomeric_smiles") or rec.get("smiles_used") or "").strip()
    can = (rec.get("canonical_smiles") or rec.get("smiles_used") or iso).strip()
    return can, iso or can


def _plain_seq(fasta: str) -> str:
    from sequence_provenance import fasta_sequence

    return fasta_sequence(fasta)


def _load_cache(path: Path) -> dict[str, dict]:
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return {}
    return data if isinstance(data, dict) else {}


def _compound_keys(name: str) -> list[str]:
    from bio_enrich import normalize_compound_name

    keys: list[str] = []
    raw = (name or "").strip()
    if not raw:
        return keys
    keys.append(_norm(raw))
    norm = normalize_compound_name(raw)
    if norm:
        keys.append(_norm(norm))
    # parenthetical English fragment
    if "(" in raw and ")" in raw:
        inner = raw.split("(", 1)[1].rsplit(")", 1)[0].strip()
        if inner:
            keys.append(_norm(inner))
    out: list[str] = []
    seen: set[str] = set()
    for k in keys:
        if k and k not in seen:
            seen.add(k)
            out.append(k)
    return out


def _best_value(values: set[str]) -> str:
    if not values:
        return ""
    # prefer longest non-empty (usually more specific isomeric)
    return max(values, key=len)


def _build_ssot_indexes(ssot_rows: list[dict[str, str]]):
    exact: dict[tuple[str, str, str, str], dict[str, str]] = {}
    sub_map: dict[str, set[str]] = defaultdict(set)
    sub_iso_map: dict[str, set[str]] = defaultdict(set)
    prod_map: dict[str, set[str]] = defaultdict(set)
    prod_iso_map: dict[str, set[str]] = defaultdict(set)
    enz_map: dict[str, list[dict[str, str]]] = defaultdict(list)

    for r in ssot_rows:
        exact[_event_key(r)] = r
        sub = (r.get("substrate_smiles") or "").strip()
        sub_iso = (r.get("substrate_smiles_isomeric") or sub).strip()
        prod = (r.get("product_smiles") or "").strip()
        prod_iso = (r.get("product_smiles_isomeric") or prod).strip()
        for k in _compound_keys(r.get("底物") or ""):
            if sub:
                sub_map[k].add(sub)
            if sub_iso:
                sub_iso_map[k].add(sub_iso)
        for k in _compound_keys(r.get("产物") or ""):
            if prod:
                prod_map[k].add(prod)
            if prod_iso:
                prod_iso_map[k].add(prod_iso)
        enz = _norm(r.get("酶"))
        if enz:
            enz_map[enz].append(r)

    return exact, sub_map, sub_iso_map, prod_map, prod_iso_map, enz_map


def _lookup_compound(
    name: str,
    ssot_map: dict[str, set[str]],
    ssot_iso_map: dict[str, set[str]],
    pubchem: dict[str, dict],
    multi: dict[str, dict],
) -> tuple[str, str, str]:
    for k in _compound_keys(name):
        if k in ssot_map:
            smi = _best_value(ssot_map[k])
            iso = _best_value(ssot_iso_map.get(k, set())) or smi
            return smi, iso, "ssot_name"
        if k in multi:
            can, iso = _pick_smiles(multi[k])
            if can:
                return can, iso, "cache_multi_method"
        if k in pubchem:
            can, iso = _pick_smiles(pubchem[k])
            if can:
                return can, iso, "cache_pubchem"
    return "", "", ""


def _lookup_sequence(
    row: dict[str, str],
    enz_map: dict[str, list[dict[str, str]]],
) -> tuple[str, str, str, str]:
    enz = _norm(row.get("酶"))
    pmid = _pmid(row)
    cands = enz_map.get(enz) or []
    if not cands:
        return "", "", "", ""
    # same PMID first
    for c in cands:
        if _pmid(c) == pmid and (c.get("enzyme_fasta") or "").strip():
            return (
                (c.get("enzyme_fasta") or "").strip(),
                (c.get("sequence_source") or "").strip(),
                (c.get("sequence_accession") or "").strip(),
                (c.get("sequence_confidence") or "").strip(),
            )
    # longest sequence wins among same enzyme name
    best = max(cands, key=lambda c: len(_plain_seq(c.get("enzyme_fasta") or "")))
    fa = (best.get("enzyme_fasta") or "").strip()
    if not fa:
        return "", "", "", ""
    return (
        fa,
        (best.get("sequence_source") or "").strip(),
        (best.get("sequence_accession") or "").strip(),
        (best.get("sequence_confidence") or "").strip(),
    )


def _merge_row(
    row: dict[str, str],
    exact: dict[tuple[str, str, str, str], dict[str, str]],
    sub_map,
    sub_iso_map,
    prod_map,
    prod_iso_map,
    enz_map,
    pubchem,
    multi,
) -> dict[str, str]:
    out = dict(row)
    hit = exact.get(_event_key(row))
    methods: list[str] = []

    # Prefer sequences already recovered on main table
    main_fa = (out.get("enzyme_fasta") or "").strip()
    main_seq = (out.get("protein_sequence") or "").strip()
    if main_fa or main_seq:
        if main_fa:
            out["enzyme_fasta"] = main_fa
        elif main_seq:
            out["enzyme_fasta"] = f">{out.get('酶') or 'seq'}\n{main_seq}"
        out["protein_sequence"] = _plain_seq(out.get("enzyme_fasta") or main_seq)
        if (out.get("sequence_source") or "").strip():
            methods.append("main_recovered")

    if hit:
        out["substrate_smiles"] = (hit.get("substrate_smiles") or "").strip()
        out["substrate_smiles_isomeric"] = (
            hit.get("substrate_smiles_isomeric") or out["substrate_smiles"]
        ).strip()
        out["product_smiles"] = (hit.get("product_smiles") or "").strip()
        out["product_smiles_isomeric"] = (
            hit.get("product_smiles_isomeric") or out["product_smiles"]
        ).strip()
        out["substrate_smiles_source"] = (hit.get("substrate_smiles_source") or "ssot_exact").strip()
        out["product_smiles_source"] = (hit.get("product_smiles_source") or "ssot_exact").strip()
        if not (out.get("enzyme_fasta") or out.get("protein_sequence")):
            out["enzyme_fasta"] = (hit.get("enzyme_fasta") or "").strip()
            out["sequence_source"] = (hit.get("sequence_source") or "").strip()
            out["sequence_accession"] = (hit.get("sequence_accession") or "").strip()
            out["sequence_confidence"] = (hit.get("sequence_confidence") or "").strip()
            methods.append("ssot_exact")
        elif "main_recovered" not in methods:
            methods.append("ssot_exact")
    else:
        sub, sub_iso, sub_src = _lookup_compound(
            row.get("底物") or "", sub_map, sub_iso_map, pubchem, multi
        )
        prod, prod_iso, prod_src = _lookup_compound(
            row.get("产物") or "", prod_map, prod_iso_map, pubchem, multi
        )
        out["substrate_smiles"] = sub
        out["substrate_smiles_isomeric"] = sub_iso or sub
        out["product_smiles"] = prod
        out["product_smiles_isomeric"] = prod_iso or prod
        out["substrate_smiles_source"] = sub_src
        out["product_smiles_source"] = prod_src
        if sub_src:
            methods.append(sub_src)
        if prod_src and prod_src not in methods:
            methods.append(prod_src)
        if not (out.get("enzyme_fasta") or out.get("protein_sequence")):
            fa, seq_src, seq_acc, seq_conf = _lookup_sequence(row, enz_map)
            out["enzyme_fasta"] = fa
            out["sequence_source"] = seq_src
            out["sequence_accession"] = seq_acc
            out["sequence_confidence"] = seq_conf
            if fa:
                methods.append("enzyme_name")

    out["protein_sequence"] = _plain_seq(out.get("enzyme_fasta") or "")
    out["chem_seq_match_method"] = "+".join(methods) if methods else "none"
    return out


def _write_csv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--main", type=Path, default=MAIN_DEFAULT)
    ap.add_argument("--ssot", type=Path, default=SSOT_DEFAULT)
    ap.add_argument(
        "--out",
        type=Path,
        default=REPO / "output/reactions_from_downloaded_pdfs_with_chem_seq.csv",
    )
    ap.add_argument("--desktop", action="store_true", default=True)
    args = ap.parse_args()

    with args.main.open(encoding="utf-8-sig", newline="") as f:
        main_rows = list(csv.DictReader(f))
        main_fields = list(main_rows[0].keys()) if main_rows else []

    with args.ssot.open(encoding="utf-8-sig", newline="") as f:
        ssot_rows = list(csv.DictReader(f))

    pubchem = _load_cache(PUBCHEM_CACHE)
    multi = _load_cache(MULTI_CACHE)
    exact, sub_map, sub_iso_map, prod_map, prod_iso_map, enz_map = _build_ssot_indexes(ssot_rows)

    merged = [
        _merge_row(r, exact, sub_map, sub_iso_map, prod_map, prod_iso_map, enz_map, pubchem, multi)
        for r in main_rows
    ]

    out_fields = main_fields + [c for c in ADD_COLS if c not in main_fields]
    _write_csv(args.out, out_fields, merged)

    cn_fields = []
    seen_cn: set[str] = set()
    for c in main_fields:
        cn = EN2CN.get(c, c)
        if cn in seen_cn:
            cn = f"{cn}_2"
        seen_cn.add(cn)
        cn_fields.append(cn)
    for c in ADD_COLS:
        if c not in main_fields:
            cn_fields.append(EN2CN.get(c, c))

    cn_out = args.out.with_name(args.out.stem + "_中文表头.csv")
    cn_rows = []
    for r in merged:
        row_cn = {}
        for en, cn in zip(out_fields, cn_fields):
            row_cn[cn] = r.get(en, "")
        cn_rows.append(row_cn)
    _write_csv(cn_out, cn_fields, cn_rows)

    if args.desktop:
        desk = Path.home() / "Desktop" / args.out.name
        desk_cn = Path.home() / "Desktop" / cn_out.name
        shutil.copy2(args.out, desk)
        shutil.copy2(cn_out, desk_cn)

    n = len(merged)
    summary = {
        "rows": n,
        "substrate_smiles": sum(1 for r in merged if (r.get("substrate_smiles") or "").strip()),
        "product_smiles": sum(1 for r in merged if (r.get("product_smiles") or "").strip()),
        "both_smiles": sum(
            1
            for r in merged
            if (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
        ),
        "protein_sequence": sum(1 for r in merged if (r.get("protein_sequence") or "").strip()),
        "full_chem_seq": sum(
            1
            for r in merged
            if (r.get("substrate_smiles") or "").strip()
            and (r.get("product_smiles") or "").strip()
            and (r.get("protein_sequence") or "").strip()
        ),
        "match_method": dict(Counter(r.get("chem_seq_match_method") or "none" for r in merged)),
    }
    report = REPO / "output/table_clean" / f"main_chem_seq_merge_{datetime.now():%Y%m%d_%H%M%S}.json"
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"CSV → {args.out}")
    print(f"中文表头 → {cn_out}")
    print(f"Report → {report}")


if __name__ == "__main__":
    main()
