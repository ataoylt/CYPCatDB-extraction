"""Extend the NCBI lineage cache to the species the later passes resolved.

The cache written by `p1_ncbi_plant_lineage.py` only covers the species the
first resolver pass proposed.  The later passes added more names, so their
lineage has to be fetched as well.  The taxid is taken from
`ncbi_taxid_by_name.json`, which was itself checked against NCBI Taxonomy.

Nothing here decides a scientific question: it only reads NCBI's own lineage
string and caches it.
"""
from __future__ import annotations

import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work/p1_crossdb_species_resolution_20261122"
LINEAGE_CACHE = WORK / "ncbi_taxid_lineage.json"
TAXID_CACHE = WORK / "ncbi_taxid_by_name.json"
NCBI_FETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

LINEAGE_RE = re.compile(r"<Lineage>(.*?)</Lineage>", re.S)
TAG_RE = {
    "scientific_name": re.compile(r"<ScientificName>(.*?)</ScientificName>", re.S),
    "rank": re.compile(r"<Rank>(.*?)</Rank>", re.S),
    "division": re.compile(r"<Division>(.*?)</Division>", re.S),
}

PLANT_LINEAGE_MARKERS = {
    "Viridiplantae", "Archaeplastida", "Chlorophyta", "Embryophyta",
    "Tracheophyta", "Streptophyta", "Streptophytina",
}
LAND_PLANT_MARKERS = {
    "Embryophyta", "Tracheophyta", "Streptophyta", "Streptophytina",
}
NON_PLANT_WITHIN_VIRIDIPLANTAE = {
    "Chlorophyta", "Chlorophyceae", "Trebouxiophyceae", "Ulvophyceae",
    "Chlamydomonadophyceae", "Chlorococcales", "Ostreococcus",
    "Ostreococcales", "Mamiellophyceae", "Mamiellales",
}


def fetch(taxid: str) -> str:
    target = NCBI_FETCH + "?" + urllib.parse.urlencode({
        "db": "taxonomy", "id": taxid, "retmode": "xml", "tool": "PCYPCatDB",
    })
    request = urllib.request.Request(target, headers={"User-Agent": "PCYPCatDB-species/1.0"})
    with urllib.request.urlopen(request, timeout=90) as response:
        return response.read().decode("utf-8", errors="replace")


def classify(names: list[str]) -> dict:
    have = set(names)
    if not (have & PLANT_LINEAGE_MARKERS):
        return {"is_plant": False, "plant_scope": "NON_PLANT", "reason": "not inside Viridiplantae"}
    if (have & NON_PLANT_WITHIN_VIRIDIPLANTAE) and not (have & LAND_PLANT_MARKERS):
        return {"is_plant": True, "plant_scope": "GREEN_ALGA",
                "reason": "Viridiplantae but green algal clade only"}
    return {"is_plant": True, "plant_scope": "LAND_PLANT",
            "reason": "within Viridiplantae land-plant lineage"}


def main() -> None:
    lineage = json.loads(LINEAGE_CACHE.read_text(encoding="utf-8")) if LINEAGE_CACHE.exists() else {}
    taxids = json.loads(TAXID_CACHE.read_text(encoding="utf-8")) if TAXID_CACHE.exists() else {}

    wanted = sorted(set(taxids) - set(lineage))
    print(f"species to fetch: {len(wanted)}", flush=True)
    for index, name in enumerate(wanted, start=1):
        record = taxids.get(name) or {}
        taxid = str(record.get("taxid") or "")
        if not taxid:
            lineage[name] = {"is_plant": False, "plant_scope": "NON_PLANT",
                             "reason": "no NCBI taxid", "lineage": [], "taxid": "",
                             "scientific_name": name}
            continue
        try:
            xml = fetch(taxid)
        except Exception as exc:
            print(f"  fetch failed for {name}: {exc}", flush=True)
            time.sleep(1.0)
            continue
        lineage_text = LINEAGE_RE.search(xml)
        names = [p.strip() for p in (lineage_text.group(1).split(";") if lineage_text else [])
                 if p.strip()]
        verdict = classify(names)
        lineage[name] = {
            **verdict,
            "taxid": taxid,
            "scientific_name": (TAG_RE["scientific_name"].search(xml).group(1).strip()
                                if TAG_RE["scientific_name"].search(xml) else ""),
            "rank": (TAG_RE["rank"].search(xml).group(1).strip()
                     if TAG_RE["rank"].search(xml) else ""),
            "division": (TAG_RE["division"].search(xml).group(1).strip()
                         if TAG_RE["division"].search(xml) else ""),
            "lineage": names,
        }
        if index % 5 == 0 or index == len(wanted):
            LINEAGE_CACHE.write_text(json.dumps(lineage, ensure_ascii=False, indent=1),
                                     encoding="utf-8")
            print(f"  {index}/{len(wanted)}", flush=True)
        time.sleep(0.35)

    LINEAGE_CACHE.write_text(json.dumps(lineage, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"cache now holds {len(lineage)} species")
    for name in wanted:
        record = lineage.get(name, {})
        print(f"  {record.get('plant_scope', '?'):12s} {name}")


if __name__ == "__main__":
    main()
