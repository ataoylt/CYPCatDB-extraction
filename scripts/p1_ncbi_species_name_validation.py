"""Validate candidate species names against NCBI Taxonomy in batch.

The eutils taxonomy service answers one name at a time, which is far too slow
for the thousands of names a title scan produces.  Its esearch endpoint does
accept many exact names in a single query, and NCBI itself drops the terms
that are not scientific names: a query for "The cytoplasm" and "Expression
analysis" returns neither.

This script therefore issues one OR-ed query per batch of candidate names and
records which names NCBI actually recognises.  The result is cached so the
resolver can run offline afterwards.
"""
from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
from pathlib import Path

NCBI_SEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_SUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
BASE = Path(__file__).resolve().parents[1] / "work/p1_crossdb_species_resolution_20261122"
RAW = BASE / "species_vocabulary_raw.json"
OUT = BASE / "ncbi_species_taxonomy_local.json"

ACCEPTABLE_RANKS = {
    "species", "subspecies", "strain", "varietas", "forma", "isolate",
    "infraclass", "no rank", "serogroup", "serotype", "pathogroup",
    "forma specialis", "subgenus",
}


def fetch(url: str, params: dict[str, str]) -> str:
    target = url + "?" + urllib.parse.urlencode(params)
    request = urllib.request.Request(target, headers={"User-Agent": "PCYPCatDB-species/1.0"})
    with urllib.request.urlopen(request, timeout=90) as response:
        return response.read().decode("utf-8", errors="replace")


def batch_search(names: list[str]) -> list[str]:
    """Names that NCBI recognises as scientific names."""
    term = " OR ".join(f'"{name}"[Scientific Name]' for name in names)
    text = fetch(NCBI_SEARCH, {
        "db": "taxonomy", "term": term, "retmode": "json",
        "retmax": str(max(len(names) * 2, 20)), "tool": "PCYPCatDB"})
    result = json.loads(text).get("esearchresult", {})
    translation = result.get("querytranslation", "")
    # NCBI rewrites the query and lists the terms it kept.  A term it dropped
    # was not recognised as a scientific name.
    recognised = set()
    for chunk in translation.split(" OR "):
        chunk = chunk.strip()
        if chunk.startswith('"') and '"[Scientific Name]' in chunk:
            recognised.add(chunk[1:chunk.index('"', 1)].lower())
    return [name for name in names if name.lower() in recognised]


def batch_summary(taxids: list[str]) -> dict[str, dict]:
    if not taxids:
        return {}
    text = fetch(NCBI_SUMMARY, {
        "db": "taxonomy", "id": ",".join(taxids), "retmode": "json", "tool": "PCYPCatDB"})
    result = json.loads(text).get("result", {})
    out: dict[str, dict] = {}
    for taxid in taxids:
        record = result.get(taxid, {})
        out[taxid] = {
            "scientificname": record.get("scientificname", ""),
            "rank": record.get("rank", ""),
            "division": record.get("division", ""),
            "genus": record.get("genus", ""),
        }
    return out


def main() -> None:
    names = json.loads(RAW.read_text(encoding="utf-8"))
    print(f"candidate names: {len(names)}", flush=True)
    resolved: dict[str, dict | None] = {}
    if OUT.exists():
        try:
            resolved = json.loads(OUT.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            resolved = {}
    pending = [n for n in names if n not in resolved]
    print(f"pending: {len(pending)}", flush=True)

    step = 60
    for index in range(0, len(pending), step):
        chunk = pending[index:index + step]
        recognised = batch_search(chunk)
        taxids: list[str] = []
        text = fetch(NCBI_SEARCH, {
            "db": "taxonomy",
            "term": " OR ".join(f'"{n}"[Scientific Name]' for n in recognised),
            "retmode": "json", "retmax": str(len(recognised) * 2 + 10),
            "tool": "PCYPCatDB"})
        ids = json.loads(text).get("esearchresult", {}).get("idlist", [])
        summaries = batch_summary(ids)
        by_name = {}
        for taxid, record in summaries.items():
            by_name.setdefault(record["scientificname"].lower(), []).append((taxid, record))
        for name in chunk:
            entries = by_name.get(name.lower(), [])
            best = None
            for taxid, record in entries:
                if record.get("rank") in ACCEPTABLE_RANKS:
                    best = {"taxid": taxid, **record}
                    break
            if best is None and entries:
                # The name exists in NCBI but under a rank we do not accept for
                # a source organism; keep the record so the reason is visible.
                taxid, record = entries[0]
                best = {"taxid": taxid, **record, "rank_not_accepted": True}
            resolved[name] = best
        OUT.write_text(json.dumps(resolved, ensure_ascii=False, indent=1), encoding="utf-8")
        if (index // step) % 10 == 0:
            print(f"  {min(index + step, len(pending))}/{len(pending)}", flush=True)
        time.sleep(0.4)

    accepted = [n for n, r in resolved.items()
                if r and not r.get("rank_not_accepted")]
    print(f"accepted: {len(accepted)} / {len(resolved)}")


if __name__ == "__main__":
    main()
