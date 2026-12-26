"""Read-only cross-database species candidates for P1 Events absent from SQLite.

This resolves only the P450RDB-unmatched population through public UniProtKB
annotation and NCBI Taxonomy.  A hit is a candidate, never an Event admission:
the originating paper must still identify the enzyme and its source organism.
No SQLite tables are modified.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import sqlite3
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def norm(value: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", (value or "").upper())


def fetch_text(url: str, params: dict[str, str]) -> tuple[str, dict[str, str]]:
    target = url + "?" + urllib.parse.urlencode(params)
    request = urllib.request.Request(target, headers={"Accept": "text/tab-separated-values", "User-Agent": "PCYPCatDB-species-resolution/1.0"})
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read().decode("utf-8", errors="replace"), dict(response.headers.items())


def uniprot_batch(symbols: list[str]) -> tuple[list[dict[str, str]], dict]:
    # Field-limited union prevents a generic free-text label from returning
    # arbitrary prose. Protein names cover many plant CYP entries whose gene
    # field is empty; gene names cover non-CYP enzyme labels.
    query = " OR ".join(
        f"(protein_name:{symbol} OR gene:{symbol})" for symbol in symbols
    )
    text, headers = fetch_text(UNIPROT, {
        "query": query,
        "format": "tsv",
        "fields": "accession,gene_names,organism_name,organism_id,protein_name",
        "size": "500",
    })
    rows = list(csv.DictReader(text.splitlines(), delimiter="\t"))
    total = int(headers.get("x-total-results", len(rows)))
    if total > len(rows):
        raise RuntimeError(f"UniProt result pagination required ({total} > {len(rows)}) for batch beginning {symbols[0]}")
    return rows, {"query": query, "symbols": symbols, "returned": len(rows), "total": total}


def taxonomy_batch(taxids: list[str]) -> dict[str, dict[str, str]]:
    if not taxids:
        return {}
    text, _ = fetch_text(NCBI, {"db": "taxonomy", "id": ",".join(taxids), "retmode": "json", "tool": "PCYPCatDB"})
    payload = json.loads(text)
    result = payload.get("result", {})
    return {
        taxid: {
            "ncbi_scientific_name": str(result.get(taxid, {}).get("scientificname", "")),
            "ncbi_rank": str(result.get(taxid, {}).get("rank", "")),
            "ncbi_division": str(result.get(taxid, {}).get("division", "")),
        }
        for taxid in taxids
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    pointer = json.loads(CURRENT.read_text())
    db_path = ROOT / pointer["database"]
    if sha256(db_path) != pointer["sha256"]:
        raise RuntimeError("current.json SHA256 does not match active SQLite")
    with sqlite3.connect(f"file:{db_path}?mode=ro", uri=True) as db:
        db.execute("PRAGMA query_only=ON")
        event_ids = {row[0] for row in db.execute("SELECT event_id FROM event")}
        candidates = []
        for event_id, raw in db.execute("SELECT event_id, route_json FROM p1_source_review_current"):
            route = json.loads(raw)
            if event_id in event_ids:
                continue
            if route.get("remediation_entity_coverage") == "ENZYME_ONLY":
                continue
            if route.get("external_support_status") != "NO_UNIQUE_EXACT_PLANT_MATCH":
                continue
            candidates.append({
                "event_id": event_id,
                "candidate_id": route["candidate_id"],
                "pmid": route["pmid"],
                "enzyme": route["enzyme"],
                "substrate": route["substrate"],
                "product": route["product"],
                "scientific_verdict": route["review"]["verdict"],
                "quote_pdf_sha256": route.get("quote_pdf_sha256", ""),
                "source_excerpt_sha256": route.get("source_excerpt_sha256", ""),
            })
    if len(candidates) != 292:
        raise RuntimeError(f"expected 292 P450RDB-unmatched candidates, found {len(candidates)}")

    symbols = sorted({row["enzyme"] for row in candidates if re.fullmatch(r"[A-Za-z0-9_-]+", row["enzyme"] or "")})
    batch_logs = []
    hits: list[dict[str, str]] = []
    groups = [symbols[i:i + 20] for i in range(0, len(symbols), 20)]
    # Six workers are well below the public-service rate limits in practice.
    with ThreadPoolExecutor(max_workers=6) as pool:
        futures = {pool.submit(uniprot_batch, group): group for group in groups}
        for future in as_completed(futures):
            rows, meta = future.result()
            hits.extend(rows)
            batch_logs.append(meta)
            print(f"UniProt complete: {meta['symbols'][0]}… ({len(batch_logs)}/{len(groups)})", flush=True)
    batch_logs.sort(key=lambda item: item["symbols"])

    by_symbol: dict[str, list[dict[str, str]]] = defaultdict(list)
    for hit in hits:
        haystack = " ".join([hit.get("Gene Names", ""), hit.get("Protein names", "")])
        for symbol in symbols:
            # Preserve identifier boundaries: CYP2A must not match CYP2A6.
            token = re.escape(symbol)
            if token and re.search(rf"(?<![A-Za-z0-9_-]){token}(?![A-Za-z0-9_-])", haystack, flags=re.I):
                by_symbol[symbol].append(hit)
    # NCBI is required only for the potentially actionable case: a label
    # resolves to exactly one UniProt taxon.  Looking up every taxon from an
    # ambiguous label both overloads a public API and adds no admission value.
    unique_taxids = sorted({
        next(iter(taxids))
        for hits_for_symbol in by_symbol.values()
        for taxids in [{hit.get("Organism (ID)", "") for hit in hits_for_symbol if hit.get("Organism (ID)", "")}]
        if len(taxids) == 1
    })
    taxonomy = {}
    for i in range(0, len(unique_taxids), 50):
        taxonomy.update(taxonomy_batch(unique_taxids[i:i + 50]))
        print(f"NCBI taxonomy complete: {min(i + 50, len(unique_taxids))}/{len(unique_taxids)}", flush=True)
        time.sleep(0.4)

    output = []
    for row in candidates:
        symbol_hits = by_symbol.get(row["enzyme"], [])
        taxids = sorted({hit.get("Organism (ID)", "") for hit in symbol_hits if hit.get("Organism (ID)", "")})
        if not symbol_hits:
            resolution = "NO_UNIPROT_CANDIDATE"
        elif len(taxids) == 1:
            resolution = "UNIPROT_SINGLE_TAXON_CANDIDATE_REQUIRES_PRIMARY_SOURCE_CONFIRMATION"
        else:
            resolution = "UNIPROT_MULTIPLE_TAXA_AMBIGUOUS"
        first = symbol_hits[0] if len(taxids) == 1 else {}
        taxid = first.get("Organism (ID)", "")
        # Keep a stable rectangular schema.  A row with no UniProt hit has no
        # taxon to look up, but must still carry the NCBI columns so that a
        # later matched row cannot make csv.DictWriter reject the batch.
        tax = {
            "ncbi_scientific_name": "",
            "ncbi_rank": "",
            "ncbi_division": "",
            **taxonomy.get(taxid, {}),
        }
        output.append({
            **row,
            "uniprot_match_count": str(len(symbol_hits)),
            "uniprot_distinct_taxa": ";".join(taxids),
            "uniprot_accessions": ";".join(sorted({hit.get("Entry", "") for hit in symbol_hits if hit.get("Entry", "")})),
            "uniprot_organisms": ";".join(sorted({hit.get("Organism", "") for hit in symbol_hits if hit.get("Organism", "")})),
            **tax,
            "resolution": resolution,
            "formal_action": "CANDIDATE_ONLY_NO_EVENT_OR_CLAIM_WRITE",
        })
    dest = OUT / "P1_UNIPROT_NCBI_SPECIES_CANDIDATES.tsv"
    with dest.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]), delimiter="\t")
        writer.writeheader(); writer.writerows(output)
    summary = {
        "scope": "P1_P450RDB_UNMATCHED_CROSS_DATABASE_SPECIES_CANDIDATES",
        "accessed_utc": datetime.now(timezone.utc).isoformat(),
        "records": len(output),
        "unique_symbols": len(symbols),
        "uniprot_batches": batch_logs,
        "ncbi_taxonomy_taxids": len(taxonomy),
        "resolution_counts": {key: sum(row["resolution"] == key for row in output) for key in sorted({row["resolution"] for row in output})},
        "active_sqlite_sha256": pointer["sha256"],
        "output_sha256": sha256(dest),
        "databases": [
            {"name": "UniProtKB", "endpoint": UNIPROT, "fields": "accession,gene_names,organism_name,organism_id,protein_name"},
            {"name": "NCBI Taxonomy", "endpoint": NCBI, "parameters": "db=taxonomy; id=<UniProt taxids>; retmode=json"},
        ],
        "rule": "External annotations are candidates only. Formal Event creation still requires primary-source enzyme–species confirmation and plant-scope confirmation.",
    }
    (OUT / "P1_UNIPROT_NCBI_SPECIES_CANDIDATES_SUMMARY.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
