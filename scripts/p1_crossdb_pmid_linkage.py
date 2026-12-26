"""Link unique UniProt taxon candidates to their cited PubMed records.

Read-only companion to p1_crossdb_species_resolution.py.  It does not alter
SQLite and does not admit an Event.  A positive result is an external
UniProtKB record whose reference list contains the P1 row's PMID; it is still
explicitly labelled corroboration rather than a replacement for the source
paper's enzyme--species statement.
"""
from __future__ import annotations

import csv
import json
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
SOURCE = OUT / "P1_UNIPROT_NCBI_SPECIES_CANDIDATES.tsv"
ENDPOINT = "https://rest.uniprot.org/uniprotkb/{}.json"


def references(accession: str) -> set[str]:
    request = urllib.request.Request(
        ENDPOINT.format(accession),
        headers={"Accept": "application/json", "User-Agent": "PCYPCatDB-pmid-linkage/1.0"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        payload = json.loads(response.read().decode("utf-8"))
    pmids = set()
    for ref in payload.get("references", []):
        citation = ref.get("citation", {})
        if str(citation.get("id", "")).isdigit():
            pmids.add(str(citation["id"]))
        for crossref in citation.get("citationCrossReferences", []):
            if crossref.get("database") == "PubMed":
                pmids.add(str(crossref.get("id", "")))
    return pmids


def is_plant(division: str) -> bool:
    return division.lower() in {"eudicots", "monocots", "flowering plants", "green plants"}


def main() -> None:
    rows = list(csv.DictReader(SOURCE.open(encoding="utf-8"), delimiter="\t"))
    rows = [row for row in rows if row["resolution"].startswith("UNIPROT_SINGLE")]
    accessions = sorted({row["uniprot_accessions"].split(";")[0] for row in rows if row["uniprot_accessions"]})
    cache: dict[str, set[str]] = {}
    with ThreadPoolExecutor(max_workers=6) as pool:
        pending = {pool.submit(references, acc): acc for acc in accessions}
        for future in as_completed(pending):
            accession = pending[future]
            cache[accession] = future.result()
            print(f"UniProt references complete: {accession} ({len(cache)}/{len(accessions)})", flush=True)
    out = []
    for row in rows:
        accession = row["uniprot_accessions"].split(";")[0]
        cited = cache.get(accession, set())
        pmid_match = row["pmid"] in cited
        botanical = is_plant(row["ncbi_division"])
        if pmid_match and botanical and row["scientific_verdict"] in {"VERIFIED", "PARTIAL"}:
            route = "EXTERNAL_CORROBORATION_CANDIDATE_FOR_EVIDENCE_LIMITED_EVENT"
        elif pmid_match:
            route = "EXTERNAL_CORROBORATION_ONLY_NO_POSITIVE_EVENT_ADMISSION"
        else:
            route = "NO_PAPER_LINKED_EXTERNAL_CORROBORATION"
        out.append({
            "event_id": row["event_id"], "pmid": row["pmid"], "enzyme": row["enzyme"],
            "scientific_verdict": row["scientific_verdict"], "uniprot_accession": accession,
            "uniprot_organism": row["uniprot_organisms"], "ncbi_division": row["ncbi_division"],
            "uniprot_cited_pmids": ";".join(sorted(cited)), "uniprot_pmid_match": "Y" if pmid_match else "N",
            "proposed_route": route,
            "rule": "UniProtKB+NCBI corroboration; not a substitute for a primary-source enzyme-species statement.",
        })
    target = OUT / "P1_UNIPROT_NCBI_PUBMED_LINKAGE.tsv"
    with target.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(out[0]), delimiter="\t")
        writer.writeheader(); writer.writerows(out)
    counts = {}
    for row in out:
        counts[row["proposed_route"]] = counts.get(row["proposed_route"], 0) + 1
    (OUT / "P1_UNIPROT_NCBI_PUBMED_LINKAGE_SUMMARY.json").write_text(
        json.dumps({"rows": len(out), "accessions": len(accessions), "route_counts": counts,
                    "databases": ["UniProtKB", "NCBI Taxonomy"],
                    "rule": "No Event/Claim write performed."}, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({"rows": len(out), "accessions": len(accessions), "route_counts": counts}))


if __name__ == "__main__":
    main()
