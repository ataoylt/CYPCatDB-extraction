#!/usr/bin/env python3
"""Merge server Legacy export bundles with Saturday pipeline CSV into one master table."""

from __future__ import annotations

import csv
import re
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SATURDAY_CSV = ROOT / "output" / "reactions_mass_validated.csv"
SERVER_CURATED = ROOT / "plant_cyp_db" / "core" / "static" / "core" / "downloads" / "plantcyp_curated_corpus_v2026_06.csv"
SERVER_QUAR = ROOT / "plant_cyp_db" / "core" / "static" / "core" / "downloads" / "plantcyp_quarantine_log_v2026_06.csv"
OUT_DIR = Path("/Users/yangliantao/Desktop/程序设计报告/merged_plantcyp_data")

_PMID_RE = re.compile(r"PMID:(\d+)", re.I)
_DOI_RE = re.compile(r"DOI:([^\s;]+)", re.I)

MERGE_META = [
    "记录ID",
    "已在服务器",
    "服务器包类型",
    "合并状态",
    "数据来源说明",
]

# Saturday CSV columns (Chinese + pipeline fields) — keep original order
SAT_COLS = [
    "文献标题",
    "文献ID",
    "source_organism",
    "基因",
    "酶",
    "底物",
    "产物",
    "reaction_type",
    "evidence_type",
    "confidence",
    "ai_notes",
    "cofactor",
    "catalytic_polarity",
    "review_flag",
    "genbank_id",
    "uniprot_accession",
    "enzyme_class",
    "non_cyp_warning",
    "text_section",
    "source_file",
    "substrate_smiles",
    "substrate_smiles_isomeric",
    "substrate_has_stereo",
    "product_smiles",
    "product_smiles_isomeric",
    "product_has_stereo",
    "enzyme_fasta",
    "uniprot_organism",
    "uniprot_query_mode",
    "uniprot_species_warning",
    "sequence_source",
    "local_sequence_id",
    "substrate_smiles_source",
    "product_smiles_source",
    "mass_delta_da",
    "mass_expected_da",
    "mass_check",
    "mass_rule",
    "mass_check_note",
    "gold_tier",
    "species_status",
    "species_status_note",
    "taxonomy_genus",
    "taxonomy_species",
    "taxonomy_family",
    "taxonomy_family_zh",
    "ncbi_taxid",
    "accepted_organism_name",
    "name_was_synonym",
    "cyp_family",
    "is_valid_plant_organism",
    "catalytic_mechanism",
    "substrate_metabolic_class",
    "substrate_chemical_ontology",
    "product_metabolic_class",
    "product_chemical_ontology",
    "substrate_exact_mass",
    "product_exact_mass",
    "data_tier",
    "data_tier_note",
    "display_status",
]

OUT_COLS = MERGE_META + SAT_COLS + ["PubMed_ID", "DOI"]


def _norm(s: str) -> str:
    return (s or "").strip().lower()


def _parse_ids(lit_id: str) -> tuple[str, str]:
    pmid = doi = ""
    m = _PMID_RE.search(lit_id or "")
    if m:
        pmid = m.group(1)
    m = _DOI_RE.search(lit_id or "")
    if m:
        doi = m.group(1).replace("_", "/")
    return pmid, doi


def _sat_pmid(row: dict[str, str]) -> str:
    pmid, _ = _parse_ids(row.get("文献ID") or "")
    if pmid:
        return pmid
    sf = row.get("source_file") or ""
    m = re.match(r"(\d+)\.pdf", sf, re.I)
    return m.group(1) if m else ""


def _match_key(enzyme: str, substrate: str, product: str, rxn: str, pubmed: str) -> str:
    return "|".join([_norm(enzyme), _norm(substrate), _norm(product), _norm(rxn), _norm(pubmed)])


def _sat_key(row: dict[str, str]) -> str:
    return _match_key(
        row.get("酶") or "",
        row.get("底物") or "",
        row.get("产物") or "",
        row.get("reaction_type") or "",
        _sat_pmid(row),
    )


def _srv_key(row: dict[str, str]) -> str:
    return _match_key(
        row.get("enzyme_name") or "",
        row.get("substrate_name") or "",
        row.get("product_name") or "",
        row.get("reaction_type") or "",
        row.get("pubmed_id") or "",
    )


def _load_server_rows() -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    for path, bundle in ((SERVER_CURATED, "curated_corpus"), (SERVER_QUAR, "quarantine_log")):
        if not path.is_file():
            raise SystemExit(f"Missing server bundle: {path}")
        for row in csv.DictReader(path.open(encoding="utf-8-sig")):
            k = _srv_key(row)
            out[k] = {**row, "_bundle": bundle}
    return out


def _blank_sat_row() -> dict[str, str]:
    return {c: "" for c in SAT_COLS}


def _sat_row_with_ids(row: dict[str, str]) -> dict[str, str]:
    pmid, doi = _parse_ids(row.get("文献ID") or "")
    if not pmid:
        pmid = _sat_pmid(row)
    out = {c: (row.get(c) or "").strip() for c in SAT_COLS}
    out["PubMed_ID"] = pmid
    out["DOI"] = doi
    return out


def _srv_to_sat_partial(srv: dict[str, str]) -> dict[str, str]:
    """Fill Saturday columns from server export when row exists only on server."""
    row = _blank_sat_row()
    row["文献标题"] = (srv.get("literature_title") or "").strip()
    row["source_organism"] = (srv.get("organism") or "").strip()
    row["酶"] = (srv.get("enzyme_name") or "").strip()
    row["底物"] = (srv.get("substrate_name") or "").strip()
    row["产物"] = (srv.get("product_name") or "").strip()
    row["reaction_type"] = (srv.get("reaction_type") or "").strip()
    row["evidence_type"] = (srv.get("evidence_type") or "").strip()
    row["confidence"] = (srv.get("confidence") or "").strip()
    row["ai_notes"] = (srv.get("ai_evidence_snippet") or "").strip()
    row["substrate_smiles"] = (srv.get("substrate_smiles") or "").strip()
    row["product_smiles"] = (srv.get("product_smiles") or "").strip()
    row["mass_delta_da"] = (srv.get("mass_delta_da") or "").strip()
    row["mass_check"] = (srv.get("mass_check") or "").strip()
    row["mass_rule"] = (srv.get("mass_rule") or "").strip()
    row["cyp_family"] = (srv.get("cyp_family") or "").strip()
    row["ncbi_taxid"] = (srv.get("ncbi_taxid") or "").strip()
    row["taxonomy_family"] = (srv.get("taxonomy_family") or "").strip()
    row["catalytic_mechanism"] = (srv.get("catalytic_mechanism") or "").strip()
    row["data_tier"] = (srv.get("data_tier") or "").strip()
    row["data_tier_note"] = (srv.get("data_tier_note") or "").strip()
    row["display_status"] = (srv.get("display_status") or "").strip()
    pmid = (srv.get("pubmed_id") or "").strip()
    doi = (srv.get("doi") or "").strip()
    row["文献ID"] = f"PMID:{pmid}; DOI:{doi}" if pmid or doi else ""
    row["PubMed_ID"] = pmid
    row["DOI"] = doi
    return row


def main() -> None:
    if not SATURDAY_CSV.is_file():
        raise SystemExit(f"Missing Saturday CSV: {SATURDAY_CSV}")

    saturday_rows = list(csv.DictReader(SATURDAY_CSV.open(encoding="utf-8-sig")))
    server_by_key = _load_server_rows()

    merged: list[dict[str, str]] = []
    seen_server: set[str] = set()
    seq = 0

    for sat in saturday_rows:
        seq += 1
        k = _sat_key(sat)
        srv = server_by_key.get(k)
        if srv:
            seen_server.add(k)
            on_server = "是"
            bundle = srv["_bundle"]
            status = "两端一致"
            note = "周六流水线 + 服务器 Legacy 库"
        else:
            on_server = "否"
            bundle = ""
            status = "仅周六流水线"
            tier = (sat.get("data_tier") or "").strip()
            if tier == "Quarantine":
                note = "周六 Quarantine，服务器有同类但键未精确匹配或分级差异"
            else:
                note = "周六有记录，未导入服务器（缺酶/底物/产物实体或键不一致）"

        row = {
            "记录ID": f"PCYP_MERGE_{seq:06d}",
            "已在服务器": on_server,
            "服务器包类型": bundle,
            "合并状态": status,
            "数据来源说明": note,
            **_sat_row_with_ids(sat),
        }
        merged.append(row)

    for k, srv in server_by_key.items():
        if k in seen_server:
            continue
        seq += 1
        partial = _srv_to_sat_partial(srv)
        merged.append(
            {
                "记录ID": f"PCYP_MERGE_{seq:06d}",
                "已在服务器": "是",
                "服务器包类型": srv["_bundle"],
                "合并状态": "仅服务器",
                "数据来源说明": "服务器 Legacy 导出中有，周六 CSV 键未匹配",
                **partial,
            }
        )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_path = OUT_DIR / "PlantCYP_服务器与周六合并主表.csv"
    with out_path.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=OUT_COLS, extrasaction="ignore")
        w.writeheader()
        w.writerows(merged)

    both = sum(1 for r in merged if r["合并状态"] == "两端一致")
    sat_only = sum(1 for r in merged if r["合并状态"] == "仅周六流水线")
    srv_only = sum(1 for r in merged if r["合并状态"] == "仅服务器")

    readme = f"""# PlantCYP 服务器 × 周六流水线 合并主表

生成日期：{date.today().isoformat()}

## 文件

| 文件 | 说明 |
|------|------|
| `PlantCYP_服务器与周六合并主表.csv` | 全量合并表（{len(merged)} 行） |

## 数据来源

| 来源 | 文件 | 行数 |
|------|------|------|
| 周六流水线 | `reactions_mass_validated.csv` | {len(saturday_rows)} |
| 服务器策展集 | `plantcyp_curated_corpus_v2026_06.csv` | 3249 |
| 服务器隔离区 | `plantcyp_quarantine_log_v2026_06.csv` | 269 |

## 合并结果

| 合并状态 | 行数 | 含义 |
|----------|------|------|
| 两端一致 | {both} | 周六流水线与服务器 Legacy 完全对应 |
| 仅周六流水线 | {sat_only} | 周六有，服务器未收录或未匹配 |
| 仅服务器 | {srv_only} | 服务器有，周六 CSV 键未匹配 |

## 关键列

- **已在服务器**：是/否
- **服务器包类型**：`curated_corpus`（金银铜 Special）或 `quarantine_log`
- **合并状态**：两端一致 / 仅周六流水线 / 仅服务器
- 其余列来自周六流水线全字段（ΔMass、SMILES、分级等）

## 匹配键

酶 + 底物 + 产物 + 反应类型 + PubMed ID
"""
    (OUT_DIR / "README.md").write_text(readme, encoding="utf-8")

    print(f"Wrote {out_path}")
    print(f"total={len(merged)} both={both} sat_only={sat_only} srv_only={srv_only}")


if __name__ == "__main__":
    main()
