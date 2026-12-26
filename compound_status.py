"""
化合物结构状态：Resolved（有 SMILES）/ Partial（仅名称，结构不可用）/ Unknown。
"""

from __future__ import annotations

import csv
from pathlib import Path


def annotate_compound_miss_pool(repo_root: Path, *, miss_csv: Path | None = None) -> Path:
    path = miss_csv or (repo_root / "output" / "compounds_pubchem_miss.csv")
    rows = list(csv.DictReader(path.open(encoding="utf-8-sig")))
    if not rows:
        return path
    fields = list(rows[0].keys())
    if "compound_structure_status" not in fields:
        fields.append("compound_structure_status")
    if "curation_note" not in fields:
        fields.append("curation_note")

    for r in rows:
        smi = (r.get("manual_smiles") or "").strip()
        status = (r.get("llm_fill_status") or "").strip()
        if smi:
            r["compound_structure_status"] = "resolved"
            src = (r.get("smiles_source") or "synonym_cascade").strip()
            r["curation_note"] = f"PubChem miss; rescued via {src}"
        elif status == "MISSING_STRUCTURE" or status == "NOT_FOUND" or not smi:
            r["compound_structure_status"] = "missing_structure"
            r["curation_note"] = (
                "Structure unavailable after synonym cascade — "
                "open for crowdsourced curation (JSME)"
            )
        else:
            r["compound_structure_status"] = "Unknown"
            r["curation_note"] = ""

    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    missing = sum(1 for r in rows if r.get("compound_structure_status") == "missing_structure")
    resolved = sum(1 for r in rows if r.get("compound_structure_status") == "resolved")
    print(f"失败池状态标注 → {path.resolve()}（resolved {resolved}, missing_structure {missing}）")
    return path


def annotate_enriched_structure_status(
    repo_root: Path,
    *,
    enriched_csv: Path | None = None,
    miss_csv: Path | None = None,
) -> Path:
    """为 enriched 表增加底物/产物 structure_status 列。"""
    miss_path = miss_csv or (repo_root / "output" / "compounds_pubchem_miss.csv")
    status_by_query: dict[str, str] = {}
    if miss_path.is_file():
        for r in csv.DictReader(miss_path.open(encoding="utf-8-sig")):
            q = (r.get("compound_query") or "").strip().lower()
            if q:
                status_by_query[q] = r.get("compound_structure_status") or "Partial"

    from bio_enrich import normalize_compound_name

    import os

    if enriched_csv is not None:
        inp = enriched_csv
    else:
        raw = (os.environ.get("P450_ENRICH_OUTPUT") or "").strip()
        if raw:
            p = Path(raw).expanduser()
            inp = p if p.is_absolute() else (repo_root / p)
        else:
            latest = repo_root / "output" / "reactions_enriched_latest.csv"
            inp = latest if latest.is_file() else (repo_root / "output" / "reactions_enriched.csv")
    rows = list(csv.DictReader(inp.open(encoding="utf-8-sig")))
    extra = ("substrate_structure_status", "product_structure_status")
    fields = list(rows[0].keys()) + [c for c in extra if c not in rows[0]]

    for r in rows:
        for col, smi_col, st_col in (
            ("底物", "substrate_smiles", "substrate_structure_status"),
            ("产物", "product_smiles", "product_structure_status"),
        ):
            smi = (r.get(smi_col) or "").strip()
            if smi:
                r[st_col] = "resolved"
            else:
                q = normalize_compound_name(r.get(col))
                if q and q.lower() in status_by_query:
                    r[st_col] = status_by_query[q.lower()]
                elif (r.get(col) or "").strip():
                    r[st_col] = "missing_structure"
                else:
                    r[st_col] = ""

    with inp.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    missing = sum(
        1
        for r in rows
        if r.get("substrate_structure_status") == "missing_structure"
        or r.get("product_structure_status") == "missing_structure"
    )
    print(f"enriched 结构状态 → {inp.resolve()}（missing_structure 单元格约 {missing} 处）")
    return inp
