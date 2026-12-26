"""
NCBI Taxonomy E-utilities：属级 TaxID + 科（Family）补全。

环境变量：P450_ENTREZ_EMAIL 或 ENTREZ_EMAIL
"""

from __future__ import annotations

import json
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

_EUTIL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def _entrez_email() -> str:
    return (
        (os.environ.get("P450_ENTREZ_EMAIL") or os.environ.get("ENTREZ_EMAIL") or "")
        .strip()
    )


def _delay() -> None:
    time.sleep(float(os.environ.get("P450_NCBI_DELAY_SEC", "0.34")))


def _http_get(url: str, timeout: float = 60.0) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "plant-cyp450-crew/2.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def _lineage_families(lineage: list[dict[str, str]]) -> tuple[str, str]:
    """从 lineage 提取科名（rank=family）。"""
    for node in reversed(lineage):
        if (node.get("rank") or "").lower() == "family":
            return node.get("scientific_name") or "", node.get("taxid") or ""
    return "", ""


def fetch_genus_taxonomy(genus: str) -> dict[str, str]:
    """
    查询植物属的 NCBI TaxID 与科。
    返回: genus, ncbi_taxid, family, family_taxid, scientific_name, error
    """
    g = (genus or "").strip()
    out: dict[str, str] = {
        "genus": g,
        "ncbi_taxid": "",
        "family": "",
        "family_taxid": "",
        "scientific_name": "",
        "error": "",
    }
    if not g or not _entrez_email():
        out["error"] = "missing_genus_or_email"
        return out

    term = urllib.parse.quote(f"{g}[Scientific Name] AND genus[Rank]")
    esearch = (
        f"{_EUTIL}/esearch.fcgi?db=taxonomy&term={term}"
        f"&retmode=json&retmax=5&email={urllib.parse.quote(_entrez_email())}"
    )
    try:
        _delay()
        raw = _http_get(esearch)
        data = json.loads(raw)
        ids = data.get("esearchresult", {}).get("idlist", [])
        if not ids:
            term2 = urllib.parse.quote(f'"{g}"[All Names] AND genus[Rank]')
            esearch2 = (
                f"{_EUTIL}/esearch.fcgi?db=taxonomy&term={term2}"
                f"&retmode=json&retmax=5&email={urllib.parse.quote(_entrez_email())}"
            )
            _delay()
            raw = _http_get(esearch2)
            data = json.loads(raw)
            ids = data.get("esearchresult", {}).get("idlist", [])
        if not ids:
            out["error"] = "no_hit"
            return out

        taxid = str(ids[0])
        efetch = (
            f"{_EUTIL}/efetch.fcgi?db=taxonomy&id={taxid}"
            f"&retmode=xml&email={urllib.parse.quote(_entrez_email())}"
        )
        _delay()
        xml_text = _http_get(efetch)
        root = ET.fromstring(xml_text)
        taxon = root.find(".//Taxon")
        if taxon is None:
            out["error"] = "parse_fail"
            return out

        sci = (taxon.findtext("ScientificName") or "").strip()
        out["ncbi_taxid"] = taxid
        out["scientific_name"] = sci

        lineage: list[dict[str, str]] = []
        for node in taxon.findall(".//LineageEx/Taxon"):
            lineage.append(
                {
                    "taxid": (node.findtext("TaxId") or "").strip(),
                    "scientific_name": (node.findtext("ScientificName") or "").strip(),
                    "rank": (node.findtext("Rank") or "").strip(),
                }
            )
        family, family_tid = _lineage_families(lineage)
        out["family"] = family
        out["family_taxid"] = family_tid
        return out
    except Exception as e:
        out["error"] = str(e)[:200]
        return out


def load_genus_map(path: Path) -> dict[str, dict[str, str]]:
    if not path.is_file():
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return {}


def save_genus_map(path: Path, data: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def collect_genera_from_csv(csv_path: Path) -> list[str]:
    import csv

    from organism_validate import is_valid_plant_source_organism, normalize_latin_organism

    genera: set[str] = set()
    with csv_path.open(encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            org = normalize_latin_organism(row.get("source_organism") or row.get("taxonomy_genus"))
            if row.get("taxonomy_genus"):
                genera.add(row["taxonomy_genus"].strip())
                continue
            if org and is_valid_plant_source_organism(org):
                genera.add(org.split()[0])
    return sorted(genera)


def fill_genus_taxonomy_batch(
    repo_root: Path,
    *,
    csv_path: Path | None = None,
    limit: int = 0,
) -> dict[str, int]:
    """批量补全 data/plant_genus_taxonomy.json。"""
    inp = csv_path or (repo_root / "output" / "reactions_mass_validated.csv")
    map_path = repo_root / "data" / "plant_genus_taxonomy.json"
    cache_path = repo_root / "output" / "cache" / "ncbi_genus_taxonomy.json"

    genera = collect_genera_from_csv(inp)
    if limit > 0:
        genera = genera[:limit]

    mapping = load_genus_map(map_path)
    cache: dict[str, Any] = {}
    if cache_path.is_file():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    stats = {"total": len(genera), "skipped": 0, "filled": 0, "failed": 0}
    print(f"NCBI Taxonomy 补全：{len(genera)} 个属（已有映射 {len(mapping)}）")

    for i, genus in enumerate(genera, 1):
        if genus in mapping and mapping[genus].get("ncbi_taxid"):
            stats["skipped"] += 1
            continue
        if genus in cache and cache[genus].get("ncbi_taxid"):
            rec = cache[genus]
        else:
            rec = fetch_genus_taxonomy(genus)
            cache[genus] = rec
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")

        if rec.get("ncbi_taxid"):
            mapping[genus] = {
                "family": rec.get("family") or mapping.get(genus, {}).get("family", ""),
                "family_zh": mapping.get(genus, {}).get("family_zh", ""),
                "ncbi_taxid": rec["ncbi_taxid"],
                "family_taxid": rec.get("family_taxid", ""),
            }
            stats["filled"] += 1
        else:
            stats["failed"] += 1

        if i % 10 == 0 or i == len(genera):
            print(
                f"  [{i}/{len(genera)}] {genus} → taxid={rec.get('ncbi_taxid','')} "
                f"family={rec.get('family','')} err={rec.get('error','')}",
                flush=True,
            )

    save_genus_map(map_path, mapping)
    print(f"已更新 {map_path}（共 {len(mapping)} 属）")
    print(f"统计: {stats}")
    return stats
