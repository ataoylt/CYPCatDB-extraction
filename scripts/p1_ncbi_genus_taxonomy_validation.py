"""Validate a candidate species vocabulary against NCBI Taxonomy.

The title-scan vocabulary used for primary-source species attribution picks up
journal furniture such as "Expression analysis" or "The cytochrome" because
those match the binomial pattern.  NCBI Taxonomy is the arbiter: a genus that
does not resolve to a taxon is not a species name and must never be offered as
a source organism.

This script caches the taxonomy lookup so that the resolver can run offline.
"""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_SUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
CACHE = Path(__file__).resolve().parents[1] / "work/p1_crossdb_species_resolution_20261122/ncbi_genus_taxonomy.json"


def fetch(url: str, params: dict[str, str]) -> str:
    target = url + "?" + urllib.parse.urlencode(params)
    request = urllib.request.Request(target, headers={"User-Agent": "PCYPCatDB-species/1.0"})
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read().decode("utf-8", errors="replace")


def resolve_genus(genus: str) -> dict | None:
    """Return the taxonomy record for a genus, or None when it is not a taxon."""
    text = fetch(NCBI, {"db": "taxonomy", "term": f"{genus}[Scientific Name]",
                         "retmode": "json", "tool": "PCYPCatDB"})
    ids = json.loads(text).get("esearchresult", {}).get("idlist", [])
    if not ids:
        return None
    summary = fetch(NCBI_SUMMARY, {"db": "taxonomy", "id": ",".join(ids[:5]),
                                   "retmode": "json", "tool": "PCYPCatDB"})
    result = json.loads(summary).get("result", {})
    for taxid in ids[:5]:
        record = result.get(taxid, {})
        if record.get("rank") == "genus" and record.get("scientificname", "").lower() == genus.lower():
            return {
                "taxid": taxid,
                "scientificname": record.get("scientificname", ""),
                "rank": record.get("rank", ""),
                "division": record.get("division", ""),
            }
    return None


def main() -> None:
    source = Path(__file__).resolve().parents[1] / "work/p1_crossdb_species_resolution_20261122/species_vocabulary.json"
    vocabulary = json.loads(source.read_text(encoding="utf-8"))
    genera = sorted({v.split()[0] for v in vocabulary if v.split()[0]})
    print(f"genera to validate: {len(genera)}", flush=True)
    cache: dict[str, dict | None] = {}
    if CACHE.exists():
        cache = json.loads(CACHE.read_text(encoding="utf-8"))
    out = {}
    for index, genus in enumerate(genera, start=1):
        if genus in cache:
            out[genus] = cache[genus]
            continue
        record = resolve_genus(genus)
        cache[genus] = record
        out[genus] = record
        if index % 25 == 0:
            CACHE.parent.mkdir(parents=True, exist_ok=True)
            CACHE.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
            print(f"  {index}/{len(genera)}", flush=True)
        time.sleep(0.35)
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    valid = [g for g, r in out.items() if r]
    print(f"valid genera: {len(valid)} / {len(genera)}")
    print(f"rejected: {len(genera) - len(valid)}")


if __name__ == "__main__":
    main()
