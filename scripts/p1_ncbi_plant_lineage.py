"""Decide plant scope for the resolved species using the NCBI lineage.

NCBI's `division` field is not a kingdom test: a plant taxon may be reported
as "eudicots", "monocots", "liverworts", "hornworts" or "green algae", none
of which contains the word "plants" (and fungi land in "Plants and Fungi").
The lineage is the authority, so each taxon's `<Lineage>` string is read from
NCBI and tested for membership of the green-plant clade.

`esummary` does not return the lineage string in JSON mode, so `efetch` with
`retmode=xml` is used and the `<Lineage>` element is parsed out.

Only the species that the resolver actually proposed are looked up, so the
number of requests is small.
"""
from __future__ import annotations

import csv
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

NCBI_FETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
CACHE = ROOT / "work/p1_crossdb_species_resolution_20261122/ncbi_taxid_lineage.json"

# Clades inside the green-plant lineage (Archaeplastida -> Viridiplantae).
# Algae are included because they are photosynthetic plant-lineage organisms,
# but the caller can exclude Chlorophyta separately if the scope is
# land-plants-only.
PLANT_LINEAGE_MARKERS = {
    "Viridiplantae", "Archaeplastida", "Chlorophyta", "Embryophyta",
    "Tracheophyta", "Streptophyta", "Streptophytina",
}
# Strict land-plant subset (excludes green algae).
LAND_PLANT_MARKERS = {
    "Embryophyta", "Tracheophyta", "Streptophyta", "Streptophytina",
}
# Clades that must NOT be treated as plants even though they sit inside
# Viridiplantae.
NON_PLANT_WITHIN_VIRIDIPLANTAE = {
    "Chlorophyta", "Chlorophyceae", "Trebouxiophyceae", "Ulvophyceae",
    "Chlamydomonadophyceae", "Chlorococcales", "Ostreococcus",
    "Ostreococcales", "Mamiellophyceae", "Mamiellales",
}

LINEAGE_RE = re.compile(r"<Lineage>(.*?)</Lineage>", re.S)
TAG_RE = {
    "taxid": re.compile(r"<TaxId>(\d+)</TaxId>"),
    "name": re.compile(r"<ScientificName>(.*?)</ScientificName>", re.S),
    "rank": re.compile(r"<Rank>(.*?)</Rank>", re.S),
    "division": re.compile(r"<Division>(.*?)</Division>", re.S),
}


def fetch(taxid: str) -> str:
    target = NCBI_FETCH + "?" + urllib.parse.urlencode({
        "db": "taxonomy", "id": taxid, "retmode": "xml", "tool": "PCYPCatDB",
    })
    request = urllib.request.Request(
        target, headers={"User-Agent": "PCYPCatDB-species/1.0"})
    with urllib.request.urlopen(request, timeout=90) as response:
        return response.read().decode("utf-8", errors="replace")


def parse(text: str) -> dict:
    lineage = ""
    match = LINEAGE_RE.search(text)
    if match:
        lineage = match.group(1)
    names = [part.strip() for part in lineage.split(";") if part.strip()]
    name_match = TAG_RE["name"].search(text)
    rank_match = TAG_RE["rank"].search(text)
    div_match = TAG_RE["division"].search(text)
    return {
        "scientific_name": (name_match.group(1).strip() if name_match else ""),
        "rank": (rank_match.group(1).strip() if rank_match else ""),
        "division": (div_match.group(1).strip() if div_match else ""),
        "lineage": names,
    }


def classify(names: list[str]) -> dict:
    have = set(names)
    inside_viridi = bool(have & PLANT_LINEAGE_MARKERS)
    algae_only = bool(have & NON_PLANT_WITHIN_VIRIDIPLANTAE) and not (
        have & LAND_PLANT_MARKERS)
    if not inside_viridi:
        return {"is_plant": False, "plant_scope": "NON_PLANT",
                "reason": "not inside Viridiplantae"}
    if algae_only:
        return {"is_plant": True, "plant_scope": "GREEN_ALGA",
                "reason": "Viridiplantae but green algal clade only"}
    return {"is_plant": True, "plant_scope": "LAND_PLANT",
            "reason": "within Viridiplantae land-plant lineage"}


def main() -> None:
    source = OUT / "P1_PRIMARY_SOURCE_SPECIES_RESOLUTION.tsv"
    with source.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    taxonomy = json.loads(
        (ROOT / "work/p1_crossdb_species_resolution_20261122/ncbi_species_taxonomy_local.json")
        .read_text(encoding="utf-8"))
    species = sorted({r["primary_source_species"] for r in rows if r["primary_source_species"]})
    print(f"species to classify: {len(species)}", flush=True)

    cache: dict[str, dict] = {}
    if CACHE.exists():
        try:
            cache = json.loads(CACHE.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    # Drop stale entries whose lineage was never actually retrieved.
    for key in [k for k, v in cache.items() if not v.get("lineage")]:
        del cache[key]

    for index, name in enumerate(species, start=1):
        if name in cache and cache[name].get("lineage"):
            continue
        record = taxonomy.get(name) or {}
        taxid = str(record.get("taxid", "") or "")
        if not taxid:
            cache[name] = {"is_plant": False, "plant_scope": "NON_PLANT",
                           "reason": "no NCBI taxid", "lineage": [], "taxid": ""}
            continue
        try:
            parsed = parse(fetch(taxid))
        except Exception as exc:  # network hiccup: keep going, report later
            cache[name] = {"is_plant": False, "plant_scope": "NON_PLANT",
                           "reason": f"fetch failed: {exc}", "lineage": [], "taxid": taxid}
            time.sleep(1.0)
            continue
        verdict = classify(parsed["lineage"])
        cache[name] = {
            **verdict,
            "taxid": taxid,
            "division": parsed["division"],
            "rank": parsed["rank"],
            "lineage": parsed["lineage"],
        }
        if index % 10 == 0 or index == len(species):
            CACHE.parent.mkdir(parents=True, exist_ok=True)
            CACHE.write_text(json.dumps(cache, ensure_ascii=False, indent=1), encoding="utf-8")
            print(f"  {index}/{len(species)}", flush=True)
        time.sleep(0.35)

    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps(cache, ensure_ascii=False, indent=1), encoding="utf-8")

    land = [n for n, r in cache.items() if r.get("plant_scope") == "LAND_PLANT"]
    algae = [n for n, r in cache.items() if r.get("plant_scope") == "GREEN_ALGA"]
    other = [n for n, r in cache.items() if not r.get("is_plant")]
    failed = [n for n, r in cache.items() if str(r.get("reason", "")).startswith("fetch failed")]
    print(f"land plants: {len(land)} / green algae: {len(algae)} / non-plant: {len(other)}")
    if failed:
        print(f"FETCH FAILED: {failed}")
    for name in sorted(cache):
        print(f"  {cache[name].get('plant_scope'):12s} {name}")


if __name__ == "__main__":
    main()
