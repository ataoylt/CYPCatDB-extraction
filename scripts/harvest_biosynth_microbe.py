#!/usr/bin/env python3
"""Harvest biosynthesis-oriented microbial CYP rows into two tables.

  文献提取 → output/biosynth_microbe/cyp_reactions_from_literature.csv
  无文献（MIBiG BGC 上下文）→ output/biosynth_microbe/cyp_reactions_from_databases.csv

Does not dump a pan-species CYPome. Only panel genera + P450s sitting in
characterized BGCs, plus literature extracts that already have E–S–P.
"""

from __future__ import annotations

import csv
import json
import re
import tarfile
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
MIBIG_URL = "https://dl.secondarymetabolites.org/mibig/mibig_json_4.0.tar.gz"
MIBIG_DIR = REPO / "data" / "mibig" / "mibig_json_4.0"
OUT_DIR = REPO / "output" / "biosynth_microbe"

LIT_FIELDS = [
    "evidence_origin",
    "source_db",
    "source_organism",
    "organism_role",
    "collection_purpose",
    "基因",
    "酶",
    "底物",
    "产物",
    "reaction_type",
    "pathway_end_product",
    "compound_class",
    "bgc_id",
    "genbank_id",
    "uniprot_accession",
    "pmid",
    "doi",
    "文献ID",
    "文献标题",
    "evidence_type",
    "confidence",
    "self_sufficient",
    "mutant_id",
    "claim段原文",
    "source_file",
    "ai_notes",
]


def _ensure_mibig() -> Path:
    if MIBIG_DIR.is_dir() and any(MIBIG_DIR.glob("BGC*.json")):
        return MIBIG_DIR
    MIBIG_DIR.parent.mkdir(parents=True, exist_ok=True)
    tgz = MIBIG_DIR.parent / "mibig_json_4.0.tar.gz"
    if not tgz.is_file():
        print(f"download {MIBIG_URL}", flush=True)
        urllib.request.urlretrieve(MIBIG_URL, tgz)
    with tarfile.open(tgz, "r:gz") as tf:
        tf.extractall(MIBIG_DIR.parent)
    return MIBIG_DIR


_PUBMED_RE = re.compile(r"(?:pubmed:|pmid[:\s]*)(\d{5,9})", re.I)
_DOI_RE = re.compile(r"10\.\d{4,9}/[-._;()/:A-Z0-9]+", re.I)


def _walk_ref_strings(obj, out: list[str]) -> None:
    if isinstance(obj, str):
        out.append(obj)
        return
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k.lower() in {"pubmed_id", "pmid", "pubmed"} and v:
                out.append(f"pubmed:{v}")
            elif k.lower() == "doi" and v:
                out.append(str(v))
            else:
                _walk_ref_strings(v, out)
        return
    if isinstance(obj, list):
        for item in obj:
            _walk_ref_strings(item, out)


def collect_reference_ids(data: dict) -> tuple[list[str], list[str]]:
    blobs: list[str] = []
    _walk_ref_strings(data.get("legacy_references"), blobs)
    _walk_ref_strings(data.get("references"), blobs)
    pmids: list[str] = []
    dois: list[str] = []
    seen_p: set[str] = set()
    seen_d: set[str] = set()
    for blob in blobs:
        for m in _PUBMED_RE.finditer(blob or ""):
            pid = m.group(1)
            if pid not in seen_p:
                seen_p.add(pid)
                pmids.append(pid)
        for m in _DOI_RE.finditer(blob or ""):
            d = m.group(0).rstrip(").,;")
            if d not in seen_d:
                seen_d.add(d)
                dois.append(d)
    return pmids, dois


def write_wanted_pmid_lists() -> dict[str, Path]:
    """Turn empty-substrate MIBiG rows into a downloadable PMID wanted list."""
    from collections import OrderedDict

    by_bgc: OrderedDict[str, list[str]] = OrderedDict()
    for path in sorted(_ensure_mibig().glob("BGC*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        from biosynth_microbe_panel import is_p450_gene_annotation, panel_genus

        tax = (data.get("taxonomy") or {}).get("name") or ""
        if not panel_genus(tax):
            continue
        anns = (data.get("genes") or {}).get("annotations") or []
        if not any(
            is_p450_gene_annotation(str(a.get("name") or ""), str(a.get("product") or ""))
            for a in anns
            if isinstance(a, dict)
        ):
            continue
        pmids, _ = collect_reference_ids(data)
        if pmids:
            by_bgc[str(data.get("accession") or path.stem)] = pmids

    all_ids: list[str] = []
    seen: set[str] = set()
    priority: list[str] = []
    for pmids in by_bgc.values():
        for pid in pmids[:3]:
            if pid not in seen:
                seen.add(pid)
                priority.append(pid)
        for pid in pmids:
            if pid not in seen:
                seen.add(pid)
                all_ids.append(pid)
            elif pid not in priority and pid not in all_ids:
                all_ids.append(pid)
    # unique full list in first-seen order
    full: list[str] = []
    seen_f: set[str] = set()
    for pmids in by_bgc.values():
        for pid in pmids:
            if pid not in seen_f:
                seen_f.add(pid)
                full.append(pid)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    full_path = OUT_DIR / "mibig_wanted_pmids.txt"
    prio_path = OUT_DIR / "mibig_wanted_pmids_priority.txt"
    bm3_path = OUT_DIR / "bm3_wanted_pmids.txt"
    from biosynth_microbe_panel import BM3_SEED_PMIDS

    full_path.write_text("\n".join(full) + ("\n" if full else ""), encoding="utf-8")
    prio_path.write_text("\n".join(priority) + ("\n" if priority else ""), encoding="utf-8")
    bm3_path.write_text("\n".join(BM3_SEED_PMIDS) + "\n", encoding="utf-8")
    combined = OUT_DIR / "wanted_pmids_download.txt"
    combo: list[str] = []
    seen_c: set[str] = set()
    for pid in priority + list(BM3_SEED_PMIDS):
        if pid not in seen_c:
            seen_c.add(pid)
            combo.append(pid)
    combined.write_text("\n".join(combo) + "\n", encoding="utf-8")
    return {
        "full": full_path,
        "priority": prio_path,
        "bm3": bm3_path,
        "download": combined,
        "n_full": len(full),  # type: ignore
        "n_priority": len(priority),
        "n_bgc": len(by_bgc),
    }


def _blank() -> dict[str, str]:
    return {k: "" for k in LIT_FIELDS}


def harvest_mibig() -> list[dict[str, str]]:
    from biosynth_microbe_panel import (
        PANEL_GENERA,
        is_p450_gene_annotation,
        organism_role_for,
        panel_genus,
    )

    rows: list[dict[str, str]] = []
    for path in sorted(_ensure_mibig().glob("BGC*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        tax = (data.get("taxonomy") or {}).get("name") or ""
        genus = panel_genus(tax)
        if not genus:
            continue
        compounds = data.get("compounds") or []
        end_prod = "; ".join(
            c.get("name") for c in compounds if isinstance(c, dict) and c.get("name")
        )[:240]
        classes = (data.get("biosynthesis") or {}).get("classes") or []
        compound_class = "; ".join(
            str(c.get("class") or "") for c in classes if isinstance(c, dict) and c.get("class")
        )
        pmids, dois = collect_reference_ids(data)
        pmid = pmids[0] if pmids else ""
        doi = dois[0] if dois else ""
        anns = (data.get("genes") or {}).get("annotations") or []
        for ann in anns:
            if not isinstance(ann, dict):
                continue
            name = str(ann.get("name") or "").strip()
            product = str(ann.get("product") or "").strip()
            if not is_p450_gene_annotation(name, product):
                continue
            row = _blank()
            row["evidence_origin"] = "database"
            row["source_db"] = "mibig"
            row["source_organism"] = tax
            row["organism_role"] = organism_role_for(tax)
            row["collection_purpose"] = PANEL_GENERA.get(genus, {}).get("collect", "")
            row["基因"] = name
            row["酶"] = name or product
            row["pathway_end_product"] = end_prod
            row["compound_class"] = compound_class
            row["bgc_id"] = str(data.get("accession") or path.stem)
            row["genbank_id"] = str(ann.get("id") or "")
            row["pmid"] = pmid
            row["doi"] = doi
            row["evidence_type"] = "Pathway_inference"
            row["confidence"] = "Low"
            note = (
                "MIBiG BGC 中的 P450 基因；底物→产物一步尚未从文献映射，"
                "pathway_end_product 为簇化合物。禁止当作已表征催化行训练正样本。"
            )
            if pmids:
                note = f"{note} cluster_pmids={';'.join(pmids[:40])}"
            row["ai_notes"] = note
            rows.append(row)
    return rows


def harvest_literature() -> list[dict[str, str]]:
    from biosynth_microbe_panel import (
        PANEL_GENERA,
        is_biosynth_microbe_extraction_row,
        organism_role_for,
        panel_genus,
        salvage_panel_organism,
    )
    from enzyme_validate import is_cytochrome_p450_catalyst

    rows: list[dict[str, str]] = []
    seen: set[tuple[str, str, str, str]] = set()
    sources = [
        REPO / "output" / "review_random10_cleaned" / "random10_清晰claim提取表.csv",
    ]
    extra = REPO / "output" / "biosynth_microbe" / "incoming_literature.csv"
    if extra.is_file():
        sources.append(extra)
    wanted_x = REPO / "output" / "biosynth_microbe" / "reactions_from_wanted_pdfs.csv"
    if wanted_x.is_file():
        sources.append(wanted_x)
    qc_x = REPO / "output" / "biosynth_microbe" / "reactions_from_wanted_pdfs_claim_qc.csv"
    if qc_x.is_file():
        sources.append(qc_x)
    for path in sources:
        if not path.is_file():
            continue
        with path.open(encoding="utf-8-sig", newline="") as f:
            for src in csv.DictReader(f):
                conf = (src.get("claim_confidence") or src.get("置信度") or "").strip().lower()
                if conf == "negative":
                    continue
                org = (src.get("物种") or src.get("source_organism") or "").strip()
                title = (src.get("文献标题") or "").strip()
                enz = (src.get("酶") or "").strip()
                claim = (src.get("claim段原文") or src.get("supporting_sentence") or "").strip()
                if not is_cytochrome_p450_catalyst(enz):
                    continue
                if not is_biosynth_microbe_extraction_row(org, title, enz, claim):
                    continue
                key = (
                    enz,
                    src.get("底物") or "",
                    src.get("产物") or "",
                    src.get("PDF文件名") or src.get("source_file") or "",
                )
                if key in seen:
                    continue
                seen.add(key)
                producer = salvage_panel_organism(org, title, enz)
                blob = f"{producer} {title} {enz}"
                row = _blank()
                row["evidence_origin"] = "literature"
                row["source_db"] = "pdf"
                row["source_organism"] = producer
                row["organism_role"] = organism_role_for(blob)
                g = panel_genus(blob)
                row["collection_purpose"] = PANEL_GENERA.get(g, {}).get("collect", "")
                row["基因"] = (src.get("基因") or enz).strip()
                row["酶"] = enz
                row["底物"] = (src.get("底物") or "").strip()
                row["产物"] = (src.get("产物") or "").strip()
                row["reaction_type"] = (src.get("反应类型") or src.get("reaction_type") or "").strip()
                lit_id = (src.get("文献ID") or "").strip()
                row["文献ID"] = lit_id
                m_pmid = re.search(r"PMID[:\s]*(\d+)", lit_id, re.I)
                row["pmid"] = m_pmid.group(1) if m_pmid else ""
                m_doi = re.search(r"DOI[:\s]*(\S+)", lit_id, re.I)
                row["doi"] = m_doi.group(1).rstrip(";") if m_doi else ""
                row["文献标题"] = title
                row["evidence_type"] = (src.get("证据类型") or src.get("evidence_type") or "").strip()
                row["confidence"] = (src.get("置信度") or src.get("confidence") or "").strip()
                row["claim段原文"] = claim
                row["source_file"] = (src.get("PDF文件名") or src.get("source_file") or "").strip()
                mid = (src.get("mutant_id") or "").strip()
                if not mid:
                    m_mut = re.search(r"mutant_id:([^\s;]+)", src.get("ai_notes") or "")
                    mid = m_mut.group(1) if m_mut else ""
                row["mutant_id"] = mid
                if re.search(r"cyp102a1|\bbm-?3\b", enz, re.I):
                    row["self_sufficient"] = "yes"
                rows.append(row)
    return rows


def harvest_curated_benchmarks() -> list[dict[str, str]]:
    """Canonical E–S–P used as ML/BGC anchors; no PDF claim in this repo yet."""
    from biosynth_microbe_panel import PANEL_GENERA, organism_role_for, panel_genus

    seeds = [
        # CYP102A1 / EryF / EpoK 通路种子已从金标表与知识库删除：
        # 无 PDF 抽取、PMID 不可靠或仅为 MIBiG 占位。文献支持的 EpoK/BM3 行仍保留。
        {
            "source_organism": "Saccharomyces cerevisiae",
            "酶": "CYP51",
            "基因": "ERG11",
            "底物": "lanosterol",
            "产物": "4,4-dimethyl-cholesta-8,14,24-trienol",
            "reaction_type": "Demethylation",
            "compound_class": "sterol",
            "uniprot_accession": "P10614",
            "organism_role": "heterologous_host_background",
            "ai_notes": "底盘内源 CYP51，用于扣除酵母背景；植物异源酶仍留植物主表。",
        },
    ]
    out = []
    for seed in seeds:
        row = _blank()
        row["evidence_origin"] = "database"
        row["source_db"] = "curated_pathway"
        row["confidence"] = "Medium"
        row["evidence_type"] = "Pathway_inference"
        row.update({k: str(v) for k, v in seed.items()})
        if not row.get("organism_role"):
            row["organism_role"] = organism_role_for(row["source_organism"])
        g = panel_genus(row["source_organism"])
        row["collection_purpose"] = PANEL_GENERA.get(g, {}).get("collect", "")
        out.append(row)
    return out


def write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=LIT_FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    lit = harvest_literature()
    db = harvest_mibig() + harvest_curated_benchmarks()
    lit_path = OUT_DIR / "cyp_reactions_from_literature.csv"
    db_path = OUT_DIR / "cyp_reactions_from_databases.csv"
    write_csv(lit_path, lit)
    write_csv(db_path, db)
    readme = OUT_DIR / "README.md"
    readme.write_text(
        "\n".join(
            [
                "# 生物合成导向微生物 CYP 扩充（非泛物种库）",
                "",
                "只收指定生产者 / 底盘里、与次生代谢或基准酶相关的 CYP，不收全基因组 CYP 清单。",
                "",
                f"- 文献提取（酶-底物-产物已从论文抽出）：`{lit_path.name}`  **{len(lit)}** 行",
                f"- 无文献逐步映射（MIBiG BGC 内的 P450 基因，簇化合物已知、一步底物常缺）：`{db_path.name}`  **{len(db)}** 行",
                "",
                "每个物种继续收的是：",
                "1. 天然生产者拉丁名（不是酵母/大肠表达宿主）",
                "2. CYP 编号或 BGC 基因名（epoK、eryF、filC、CYP102A1）",
                "3. **一步**底物→产物 + 反应类型（羟化/环氧化/脱甲基…）",
                "4. 该酶的 UniProt/GenBank，而不是整条染色体",
                "5. MIBiG BGC ID 与簇终产物（补全步骤映射前可空底物）",
                "6. 文献 PMID/DOI；没有论文的进数据库表，不要混进文献表",
                "7. 酵母/毕赤：只收内源 CYP51 作底盘背景，植物酶仍留在植物主表",
                "8. BM3：要突变体编号 + 实测底物，作为 ML 基准，不要整株芽孢杆菌 CYPome",
                "",
                "下一步按物种继续收（同一套字段，不要改成泛基因组下载）：",
                "- Streptomyces：CYP105/107 及 filC/filD 的一步底物；优先 S. coelicolor / avermitilis / filipinensis",
                "- Sorangium：EpoK 同源物 + 多环底物；MIBiG BGC0000990 常缺 genes 块，靠文献补",
                "- Actinoplanes / Saccharopolyspora：脱甲基、芳环羟化；EryF 已作锚点",
                "- Aspergillus / Penicillium / Fusarium：有产物名的毒素/他汀/赤霉素 P450",
                "- Mycobacterium tuberculosis：已测活的脂质/甾醇 CYP",
                "",
                "不要收：NCBI 该物种全部 CYP ORF、无底物的预测基因、人/鼠药代 CYP。",
                "",
                "BRENDA SOAP 需账号，本轮未拉取；有密钥后按同一字段写入数据库表 `source_db=brenda`。",
                "抽取微生物 PDF 时设 `P450_ORGANISM_SCOPE=biosynth_microbe`（或 both），以免被植物过滤器丢掉。",
                "",
            ]
        ),
        encoding="utf-8",
    )
    wanted = write_wanted_pmid_lists()
    print(
        f"wanted PMIDs: full={wanted.get('n_full')} priority={wanted.get('n_priority')} "
        f"bgc={wanted.get('n_bgc')} → {wanted['download']}"
    )


if __name__ == "__main__":
    import sys

    sys.path.insert(0, str(REPO))
    main()
