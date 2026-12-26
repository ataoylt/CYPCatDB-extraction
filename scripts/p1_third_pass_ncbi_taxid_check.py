"""Resolve the NCBI taxid for each species named in the third pass.

The taxid is not taken from the resolver script's own table: it is looked up in
NCBI Taxonomy so that a wrong number in the source table cannot silently
propagate into the database.  Names that NCBI does not know, or that resolve to
a different organism, are reported instead of being accepted.

A name that is not an accepted scientific name in NCBI (an old binomial, or a
strain-level name that carries no taxid) is looked up further so that the
current accepted name is used, and the rename is recorded.
"""
from __future__ import annotations

import json
import re
import sys
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "work/p1_crossdb_species_resolution_20261122/ncbi_taxid_by_name.json"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p1_third_pass_manual_species_resolution import MIXED_PAPER, THIRD_PASS

# Names that NCBI does not accept under the spelling the paper uses.  The value
# is the current accepted name; the taxid is then looked up normally.
ACCEPTED_RENAME = {
    "Bacillus megaterium": "Priestia megaterium",
    "Neosartorya glabra": "Aspergillus neoglaber",
    "Novosphingobium tardaugens": "Caenibius tardaugens",
    # The paper says only "Arthrobacter sp."; there is no strain number and
    # NCBI has no taxid for a genus-level name, so the genus is used.
    "Arthrobacter sp. NBRC 107622": "Arthrobacter",
}


def fetch(url: str, params: dict) -> str:
    query = urllib.parse.urlencode(params)
    request = urllib.request.Request(
        f"{url}?{query}", headers={"User-Agent": "PCYPCatDB/1.0 (curation)"})
    return urllib.request.urlopen(request, timeout=90).read().decode("utf-8")


def lookup(name: str) -> dict:
    """Look one name up in NCBI Taxonomy."""
    text = fetch(EUTILS, {
        "db": "taxonomy",
        "term": f'"{name}"[Scientific Name]',
        "retmode": "json",
        "retmax": "5",
        "tool": "PCYPCatDB",
    })
    result = json.loads(text).get("esearchresult", {})
    ids = result.get("idlist", [])
    record: dict = {"query_name": name,
                    "count": int(result.get("count", 0)),
                    "taxid": ids[0] if len(ids) == 1 else None,
                    "ids": ids}
    if len(ids) == 1:
        xml = fetch(EFETCH, {"db": "taxonomy", "id": ids[0],
                             "retmode": "xml", "tool": "PCYPCatDB"})
        record["scientific_name"] = (
            re.search(r"<ScientificName>(.*?)</ScientificName>", xml) or [None, ""])[1]
        record["rank"] = (re.search(r"<Rank>(.*?)</Rank>", xml) or [None, ""])[1]
        lineage = re.search(r"<Lineage>(.*?)</Lineage>", xml, re.S)
        record["lineage"] = lineage.group(1).strip() if lineage else ""
    return record


def main() -> None:
    names: set[str] = set()
    for entry in THIRD_PASS.values():
        names.add(entry[0])
    for enzymes in MIXED_PAPER.values():
        for entry in enzymes.values():
            names.add(entry[0])
    names = sorted(names)

    cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
    for name in names:
        if name in cache and cache[name].get("taxid"):
            continue
        record = lookup(name)
        if not record.get("taxid") and name in ACCEPTED_RENAME:
            record["renamed_from"] = name
            record = lookup(ACCEPTED_RENAME[name])
            record["renamed_from"] = name
        cache[name] = record
        print(f"  {name} -> {record.get('taxid')}", file=sys.stderr)
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps(cache, indent=2, ensure_ascii=False), encoding="utf-8")

    claimed: dict[str, str] = {}
    for pmid, entry in THIRD_PASS.items():
        claimed[entry[0]] = entry[1]
    for pmid, enzymes in MIXED_PAPER.items():
        for enzyme, entry in enzymes.items():
            claimed[entry[0]] = entry[1]

    print(f"{'name':40s} {'claimed':>9s} {'ncbi':>9s}  rank | lineage tail")
    problems = []
    for name in sorted(claimed):
        record = cache.get(name, {})
        lineage = record.get("lineage", "")
        tail = "; ".join(lineage.split(";")[-2:]).strip() if lineage else ""
        ok = str(record.get("taxid")) == claimed[name]
        if not ok:
            problems.append((name, claimed[name], record.get("taxid"),
                             record.get("scientific_name")))
        print(f"{name:40s} {claimed[name]:>9s} {str(record.get('taxid')):>9s}  "
              f"{record.get('rank', '')} | {tail}{'' if ok else '   <-- MISMATCH'}")
    print()
    if problems:
        print("PROBLEMS (claimed taxid differs from NCBI):")
        for problem in problems:
            print("  ", problem)
    else:
        print("all taxids agree with NCBI Taxonomy")


if __name__ == "__main__":
    main()
