"""生物与进化维度：物种层级 + CYP 家族。"""

from __future__ import annotations

import json
import re
from pathlib import Path

from organism_validate import (
    classify_organism_status,
    is_valid_plant_source_organism,
    normalize_latin_organism,
)

_CYP_FAMILY = re.compile(r"(CYP\d{2,3}[A-Z]?)", re.I)


def extract_cyp_family(gene_name: str | None) -> str:
    s = (gene_name or "").strip()
    m = _CYP_FAMILY.search(s)
    if m:
        return m.group(1).upper()
    return ""


def parse_binomial(organism: str | None) -> tuple[str, str]:
    s = normalize_latin_organism(organism)
    if not s:
        return "", ""
    parts = s.split()
    if len(parts) < 2:
        return parts[0] if parts else "", ""
    genus = parts[0]
    if len(parts) >= 3 and parts[1].lower() == "x":
        species = f"{parts[1]} {parts[2]}"
    else:
        species = parts[1]
    return genus, species


def _load_genus_map(repo_root: Path) -> dict[str, dict[str, str]]:
    path = repo_root / "data" / "plant_genus_taxonomy.json"
    if not path.is_file():
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return {}


def classify_taxonomy(
    organism: str | None,
    gene_name: str | None,
    *,
    repo_root: Path | None = None,
) -> dict[str, str]:
    """返回物种与 CYP 家族标签。"""
    org = normalize_latin_organism(organism)
    accepted = org
    name_was_synonym = "N"
    if repo_root and org:
        try:
            from plant_taxonomy_registry import resolve_plant_organism

            accepted, resolved = resolve_plant_organism(org, repo_root)
            if accepted:
                org = accepted
                name_was_synonym = resolved.get("name_was_synonym", "N")
        except Exception:
            pass

    status, status_note = classify_organism_status(organism)
    genus, species = parse_binomial(org)
    family = ""
    family_zh = ""
    ncbi_taxid = ""

    if repo_root and genus:
        meta = _load_genus_map(repo_root).get(genus, {})
        family = meta.get("family", "")
        family_zh = meta.get("family_zh", "")
        ncbi_taxid = str(meta.get("ncbi_taxid", "") or "")
        try:
            from plant_taxonomy_registry import load_registry

            sp = (load_registry(repo_root).get("species") or {}).get(org.lower(), {})
            if sp.get("family"):
                family = sp["family"]
            if sp.get("ncbi_taxid"):
                ncbi_taxid = str(sp["ncbi_taxid"])
        except Exception:
            pass

    return {
        "species_status": status,
        "species_status_note": status_note,
        "taxonomy_genus": genus,
        "taxonomy_species": species,
        "taxonomy_family": family,
        "taxonomy_family_zh": family_zh,
        "ncbi_taxid": ncbi_taxid,
        "accepted_organism_name": accepted or org,
        "name_was_synonym": name_was_synonym,
        "cyp_family": extract_cyp_family(gene_name),
        "is_valid_plant_organism": "Y" if is_valid_plant_source_organism(org) else "N",
    }
