#!/usr/bin/env python3
"""Build an auditable public-reference staging layer for PCYPCatDB V2 analysis.

The frozen PCYPCatDB release is never modified.  This script implements only
reference-data acquisition and KGML parsing; coverage/ablation are intentionally
blocked until an independent reference reaction set has chemistry and CYP status.

Modes
-----
probe
    Two KEGG requests: release metadata plus the reference pathway catalogue.
fetch-kgml
    Downloads the selected natural-product reference KGML maps at <= 3 requests/s,
    writes raw snapshots plus pathway / compound / reaction tables.
annotate-kos
    Uses KEGG's documented KO text search to mark only KOs explicitly returned
    for "cytochrome P450" as CYP; this avoids a broad, slow scrape of every KO.
prepare-pcyp
    Materialises a one-row-per-frozen-event mapping input with the declared
    five-tier class.  It performs no matching and never changes the frozen files.
resolve-compounds
    Retrieves KEGG compound names, formulas, and PubChem/ChEBI cross-references
    in restartable batches of ten entries.
resolve-pubchem
    Resolves KEGG-linked PubChem CIDs to SMILES and InChIKeys in bounded batches.
map-m1
    Applies only strict M1: exact, direction-preserving dual endpoint InChIKey
    matching between frozen PCYPCatDB events and reference reactions.
discover-plant-scope
    Matches PCYPCatDB source-organism labels to KEGG's organism catalogue and
    emits a plant-only candidate scope without choosing a denominator yet.
discover-plant-pathways
    Enumerates the natural-product KEGG pathways available for each exact
    plant-species match; this is a transparent availability screen, not a
    pathway denominator.
fetch-plant-kgml
    Retrieves organism-specific KGML maps for the exact plant scope, retaining
    a raw snapshot per species-pathway pair and never replacing frozen data.
fetch-plant-gene-ko
    Retrieves KEGG gene-to-KO cross-references for the exact plant scope so
    organism-specific pathway edges can be labelled as explicit CYP or not.
map-plant-reactions
    Applies species-constrained M1 exact mapping and emits M2 connectivity-only
    review candidates.  M3 is always manual and is never auto-accepted.

MetaCyc is represented as an explicit import boundary because a complete MetaCyc
flat-file dump or authenticated web-service response is not publicly guaranteed.
No attempt is made to bypass provider access conditions.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import UTC, datetime
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.error")


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "reference_network_v2"
KEGG = "https://rest.kegg.jp"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PUBCHEM_PROPERTY_BATCH_SIZE = 500
KEGG_ORGANISM_CATALOGUE = "https://www.genome.jp/kegg/tables/br08606.html"
MIN_INTERVAL_S = 0.36  # documented limit is 3 requests/s
FROZEN_MASTER = ROOT / "deliverables" / "PCYPCatDB_MODEL_CODE_V1" / "datasets" / "FROZEN_MASTER_2949.tsv"
FROZEN_TIERS = ROOT / "deliverables" / "PCYPCatDB_MODEL_CODE_V1" / "datasets" / "FROZEN_FIVE_TIER_RELEASE_2949.tsv"

# KEGG reference maps used as the initial, natural-product-focused discovery scope.
# This scope is independent of whether PCYPCatDB matches any event.
NATURAL_PRODUCT_MAP_IDS = {
    "map00900", "map00901", "map00902", "map00903", "map00904", "map00905",
    "map00906", "map00907", "map00908", "map00909", "map00940", "map00941",
    "map00942", "map00943", "map00944", "map00945", "map00946", "map00950",
    "map00960", "map00965", "map00966", "map00998", "map01054", "map01056",
    "map01058", "map01060", "map01061", "map01062", "map01063", "map01064",
}


class KeggClient:
    def __init__(self, request_log: list[dict[str, str]]) -> None:
        self.request_log = request_log
        self._last_request = 0.0

    def get(self, endpoint: str) -> str:
        """Read a fixed KEGG endpoint with auditable, bounded transient retries."""
        url = f"{KEGG}/{endpoint.lstrip('/')}"
        for attempt in range(1, 4):
            delay = MIN_INTERVAL_S - (time.monotonic() - self._last_request)
            if delay > 0:
                time.sleep(delay)
            started = datetime.now(UTC).isoformat()
            try:
                with urllib.request.urlopen(url, timeout=60) as response:  # nosec B310: fixed HTTPS host
                    payload = response.read().decode("utf-8")
                    status = str(response.status)
            except urllib.error.HTTPError as exc:
                self._last_request = time.monotonic()
                self.request_log.append({"url": url, "accessed_utc": started, "status": f"HTTP_{exc.code}_ATTEMPT_{attempt}", "sha256": "", "bytes": "0"})
                raise RuntimeError(f"KEGG HTTP {exc.code} for {endpoint}") from exc
            except urllib.error.URLError as exc:
                self._last_request = time.monotonic()
                self.request_log.append({"url": url, "accessed_utc": started, "status": f"NETWORK_ERROR_ATTEMPT_{attempt}", "sha256": "", "bytes": "0"})
                if attempt == 3:
                    raise RuntimeError(f"KEGG network failure after {attempt} attempts for {endpoint}") from exc
                time.sleep(attempt)
                continue
            self._last_request = time.monotonic()
            self.request_log.append({"url": url, "accessed_utc": started, "status": status, "sha256": hashlib.sha256(payload.encode()).hexdigest(), "bytes": str(len(payload.encode()))})
            return payload
        raise AssertionError("unreachable")


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def release_stamp() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def parse_pathway_list(payload: str) -> list[dict[str, str]]:
    rows = []
    for line in payload.splitlines():
        key, name = line.split("\t", 1)
        rows.append({"reference_pathway_id": key, "reference_pathway_name": name})
    return rows


def parse_kegg_compound_flat(payload: str) -> list[dict[str, str]]:
    """Extract stable identifiers from KEGG compound flat files, preserving names."""
    output: list[dict[str, str]] = []
    for raw_record in payload.split("///"):
        lines = raw_record.splitlines()
        entry = next((line for line in lines if line.startswith("ENTRY")), "")
        if not entry:
            continue
        compound_id = entry.split()[1]
        fields: dict[str, list[str]] = {}
        current = ""
        for line in lines:
            label = line[:12].strip()
            value = line[12:].strip() if len(line) > 12 else ""
            if label:
                current = label
            if current and value:
                fields.setdefault(current, []).append(value)
        dblink_lines = fields.get("DBLINKS", [])
        pubchem, chebi = [], []
        for value in dblink_lines:
            if value.startswith("PubChem:"):
                pubchem.extend(value.removeprefix("PubChem:").split())
            if value.startswith("ChEBI:"):
                chebi.extend(value.removeprefix("ChEBI:").split())
        output.append({
            "reference_compound_id": f"cpd:{compound_id}",
            "kegg_names": " | ".join(fields.get("NAME", [])),
            "formula": " ".join(fields.get("FORMULA", [])),
            "exact_mass": " ".join(fields.get("EXACT_MASS", [])),
            "molecular_weight": " ".join(fields.get("MOL_WEIGHT", [])),
            "pubchem_cids": ";".join(pubchem),
            "chebi_ids": ";".join(chebi),
            "source_database": "KEGG",
        })
    return output


def resolve_compounds(out: Path, batch_limit: int | None, authorised_over_100: bool) -> None:
    compound_path = out / "02_Reference_Compounds.tsv"
    if not compound_path.exists():
        raise SystemExit("Run `fetch-kgml` before `resolve-compounds`.")
    with compound_path.open(encoding="utf-8", newline="") as handle:
        compounds = list(csv.DictReader(handle, delimiter="\t"))
    compound_ids = sorted({row["reference_compound_id"] for row in compounds})
    raw_dir = out / "raw_kegg_compounds"; raw_dir.mkdir(exist_ok=True)
    pending = [cid for cid in compound_ids if not (raw_dir / f"{cid[4:]}.txt").exists()]
    batches = [pending[i:i + 10] for i in range(0, len(pending), 10)]
    if batch_limit is not None:
        batches = batches[:batch_limit]
    if len(batches) > 100 and not authorised_over_100:
        raise SystemExit(f"Refusing {len(batches)} KEGG compound requests without explicit authorised batching.")
    log: list[dict[str, str]] = []
    client = KeggClient(log)
    for index, batch in enumerate(batches, 1):
        endpoint = "get/" + "+".join(batch)
        payload = client.get(endpoint)
        parsed = parse_kegg_compound_flat(payload)
        returned = {row["reference_compound_id"] for row in parsed}
        for row in parsed:
            (raw_dir / f"{row['reference_compound_id'][4:]}.txt").write_text(
                next(block + "///\n" for block in payload.split("///") if f"ENTRY       {row['reference_compound_id'][4:]}" in block),
                encoding="utf-8",
            )
        for cid in batch:
            if cid not in returned:
                (raw_dir / f"{cid[4:]}.txt").write_text("# KEGG_NO_RETURN\n", encoding="utf-8")
        print(f"[{index}/{len(batches)}] compound batch: returned={len(returned)}/requested={len(batch)}", flush=True)
    resolved, unavailable = [], []
    for cid in compound_ids:
        raw = (raw_dir / f"{cid[4:]}.txt").read_text(encoding="utf-8") if (raw_dir / f"{cid[4:]}.txt").exists() else ""
        if not raw:
            unavailable.append({"reference_compound_id": cid, "retrieval_status": "PENDING"})
            continue
        if raw.startswith("# KEGG_NO_RETURN"):
            unavailable.append({"reference_compound_id": cid, "retrieval_status": "NOT_RETURNED_BY_KEGG"})
            continue
        resolved.extend(parse_kegg_compound_flat(raw))
    resolved_by_id = {row["reference_compound_id"]: row for row in resolved}
    rows = [{
        **row,
        "retrieval_status": "RESOLVED_FROM_KEGG" if row["reference_compound_id"] in resolved_by_id else "PENDING_OR_UNAVAILABLE",
    } for row in [resolved_by_id[cid] for cid in sorted(resolved_by_id)]]
    write_tsv(out / "06_REFERENCE_COMPOUND_IDENTIFIERS.tsv", rows, [
        "reference_compound_id", "kegg_names", "formula", "exact_mass", "molecular_weight", "pubchem_cids", "chebi_ids", "source_database", "retrieval_status",
    ])
    write_tsv(out / "COMPOUND_RETRIEVAL_GAPS.tsv", unavailable, ["reference_compound_id", "retrieval_status"])
    with (out / "REQUEST_LOG.tsv").open("a", encoding="utf-8", newline="") as handle:
        csv.DictWriter(handle, fieldnames=["url", "accessed_utc", "status", "sha256", "bytes"], delimiter="\t").writerows(log)
    (out / "COMPOUND_RESOLUTION_SUMMARY.json").write_text(json.dumps({
        "created_utc": release_stamp(), "reference_compounds": len(compound_ids),
        "resolved": len(rows), "gaps": len(unavailable), "request_count_this_stage": len(log),
        "pending_batches": (len(pending) - len(batches) * 10 + 9) // 10 if pending else 0,
        "over_100_call_authorisation": authorised_over_100,
    }, ensure_ascii=False, indent=2), encoding="utf-8")


def get_json(url: str, audit_log: list[dict[str, str]]) -> dict:
    """Retrieve a fixed public JSON endpoint with bounded retries and audit."""
    for attempt in range(1, 4):
        started = datetime.now(UTC).isoformat()
        try:
            with urllib.request.urlopen(url, timeout=60) as response:  # nosec B310: URLs constructed from fixed API + numeric CIDs
                payload = response.read()
                data = json.loads(payload.decode("utf-8"))
                audit_log.append({"url": url, "accessed_utc": started, "status": str(response.status), "sha256": hashlib.sha256(payload).hexdigest(), "bytes": str(len(payload))})
                return data
        except (urllib.error.URLError, urllib.error.HTTPError, json.JSONDecodeError) as exc:
            audit_log.append({"url": url, "accessed_utc": started, "status": f"ERROR_ATTEMPT_{attempt}", "sha256": "", "bytes": "0"})
            if attempt == 3:
                raise RuntimeError(f"Public JSON retrieval failed after {attempt} attempts: {url}") from exc
            time.sleep(attempt)
    raise AssertionError("unreachable")


def get_public_text(url: str, audit_log: list[dict[str, str]]) -> str:
    """Retrieve a fixed public text page with response-level provenance."""
    for attempt in range(1, 4):
        started = datetime.now(UTC).isoformat()
        try:
            with urllib.request.urlopen(url, timeout=120) as response:  # nosec B310: fixed official public URL
                payload = response.read()
                audit_log.append({"url": url, "accessed_utc": started, "status": str(response.status), "sha256": hashlib.sha256(payload).hexdigest(), "bytes": str(len(payload))})
                return payload.decode("utf-8")
        except (urllib.error.URLError, urllib.error.HTTPError, UnicodeDecodeError) as exc:
            audit_log.append({"url": url, "accessed_utc": started, "status": f"ERROR_ATTEMPT_{attempt}", "sha256": "", "bytes": "0"})
            if attempt == 3:
                raise RuntimeError(f"Public text retrieval failed after {attempt} attempts: {url}") from exc
            time.sleep(attempt)
    raise AssertionError("unreachable")


def resolve_pubchem_structures(out: Path, batch_limit: int | None) -> None:
    identifiers = out / "06_REFERENCE_COMPOUND_IDENTIFIERS.tsv"
    if not identifiers.exists():
        raise SystemExit("Run `resolve-compounds` before `resolve-pubchem`.")
    with identifiers.open(encoding="utf-8", newline="") as handle:
        compounds = list(csv.DictReader(handle, delimiter="\t"))
    cids = sorted({cid for row in compounds for cid in row["pubchem_cids"].split(";") if cid})
    raw_dir = out / "raw_pubchem_properties"; raw_dir.mkdir(exist_ok=True)
    pending = [cid for cid in cids if not (raw_dir / f"{cid}.json").exists()]
    batches = [pending[i:i + PUBCHEM_PROPERTY_BATCH_SIZE] for i in range(0, len(pending), PUBCHEM_PROPERTY_BATCH_SIZE)]
    if batch_limit is not None:
        batches = batches[:batch_limit]
    audit: list[dict[str, str]] = []
    for index, batch in enumerate(batches, 1):
        cid_string = ",".join(batch)
        url = f"{PUBCHEM}/compound/cid/{cid_string}/property/CanonicalSMILES,IsomericSMILES,InChIKey/JSON"
        data = get_json(url, audit)
        props = data.get("PropertyTable", {}).get("Properties", [])
        returned = {str(row["CID"]): row for row in props if "CID" in row}
        for cid, row in returned.items():
            (raw_dir / f"{cid}.json").write_text(json.dumps(row, ensure_ascii=False, sort_keys=True), encoding="utf-8")
        for cid in batch:
            if cid not in returned:
                (raw_dir / f"{cid}.json").write_text("{}", encoding="utf-8")
        print(f"[{index}/{len(batches)}] PubChem batch: returned={len(returned)}/requested={len(batch)}", flush=True)
        time.sleep(0.4)
    properties: dict[str, dict] = {}
    for cid in cids:
        p = raw_dir / f"{cid}.json"
        if p.exists():
            try:
                properties[cid] = json.loads(p.read_text(encoding="utf-8"))
            except json.JSONDecodeError:
                properties[cid] = {}
    rows: list[dict[str, str]] = []
    for compound in compounds:
        cid_list = [cid for cid in compound["pubchem_cids"].split(";") if cid]
        # KEGG usually has one CID.  Multi-CID entries retain all candidates
        # for audit but are not treated as an exact M1 match automatically.
        first = properties.get(cid_list[0], {}) if cid_list else {}
        rows.append({
            "reference_compound_id": compound["reference_compound_id"],
            "pubchem_cids": compound["pubchem_cids"],
            "canonical_smiles": str(first.get("ConnectivitySMILES") or first.get("CanonicalSMILES") or ""),
            "isomeric_smiles": str(first.get("SMILES") or first.get("IsomericSMILES") or ""),
            "inchikey": str(first.get("InChIKey") or ""),
            "structure_status": "PUBCHEM_RESOLVED" if first else ("NO_PUBCHEM_CID" if not cid_list else "PUBCHEM_NOT_RETURNED"),
            "source_database": "PubChem_via_KEGG_DBLINKS",
        })
    write_tsv(out / "07_REFERENCE_COMPOUND_STRUCTURES.tsv", rows, [
        "reference_compound_id", "pubchem_cids", "canonical_smiles", "isomeric_smiles", "inchikey", "structure_status", "source_database",
    ])
    with (out / "PUBCHEM_REQUEST_LOG.tsv").open("a", encoding="utf-8", newline="") as handle:
        csv.DictWriter(handle, fieldnames=["url", "accessed_utc", "status", "sha256", "bytes"], delimiter="\t").writerows(audit)
    (out / "PUBCHEM_STRUCTURE_SUMMARY.json").write_text(json.dumps({
        "created_utc": release_stamp(), "unique_pubchem_cids": len(cids), "request_count_this_stage": len(audit),
        "reference_compounds": len(rows), "resolved_structures": sum(r["structure_status"] == "PUBCHEM_RESOLVED" for r in rows),
    }, ensure_ascii=False, indent=2), encoding="utf-8")


def inchikey_from_smiles(smiles: str) -> str:
    if not smiles:
        return ""
    molecule = Chem.MolFromSmiles(smiles)
    return Chem.MolToInchiKey(molecule) if molecule is not None else ""


def map_m1(out: Path) -> None:
    """Map frozen records by M1 only; never infer M2/M3 matches."""
    reaction_path = out / "03_Reference_Reactions.tsv"
    structure_path = out / "07_REFERENCE_COMPOUND_STRUCTURES.tsv"
    if not reaction_path.exists() or not structure_path.exists():
        raise SystemExit("Run `resolve-pubchem` before `map-m1`.")
    with reaction_path.open(encoding="utf-8", newline="") as handle:
        reference_reactions = list(csv.DictReader(handle, delimiter="\t"))
    with structure_path.open(encoding="utf-8", newline="") as handle:
        structures = {r["reference_compound_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    reference_pairs: dict[tuple[str, str], list[dict[str, str]]] = {}
    for reaction in reference_reactions:
        substrates = [x for x in reaction["substrate_kegg_ids"].split(";") if x]
        products = [x for x in reaction["product_kegg_ids"].split(";") if x]
        # M1 accepts only unambiguous single-substrate/single-product pairs.
        if len(substrates) != 1 or len(products) != 1:
            continue
        sub_key = structures.get(substrates[0], {}).get("inchikey", "")
        product_key = structures.get(products[0], {}).get("inchikey", "")
        if sub_key and product_key:
            reference_pairs.setdefault((sub_key, product_key), []).append(reaction)
    with FROZEN_MASTER.open(encoding="utf-8-sig", newline="") as handle:
        frozen_rows = list(csv.DictReader(handle, delimiter="\t"))
    with FROZEN_TIERS.open(encoding="utf-8-sig", newline="") as handle:
        tier_by_event = {r["Linked_Event_ID"]: r["GOLD_FIVE_TIER"] for r in csv.DictReader(handle, delimiter="\t")}
    mapping_rows, event_statuses, mapped_reference_edges = [], [], set()
    not_evaluable = 0
    for event in frozen_rows:
        event_id = event["Linked_Event_IDs"]
        sub_key = inchikey_from_smiles(event["Substrate_SMILES"])
        product_key = inchikey_from_smiles(event["Product_SMILES"])
        if not sub_key or not product_key:
            not_evaluable += 1
            event_statuses.append({
                "frozen_event_id": event_id, "five_tier_grade": tier_by_event[event_id],
                "m1_status": "M1_NOT_EVALUABLE_MISSING_OR_INVALID_STRUCTURE", "reference_match_count": "0",
                "reference_reaction_ids": "", "reference_pathway_ids": "", "substrate_inchikey": sub_key, "product_inchikey": product_key,
            })
            continue
        matches = reference_pairs.get((sub_key, product_key), [])
        for ref in matches:
            mapped_reference_edges.add((ref["reference_reaction_id"], ref["reference_pathway_id"]))
            mapping_rows.append({
                "frozen_event_id": event_id, "five_tier_grade": tier_by_event[event_id],
                "pcyp_enzyme": event["Enzyme_Standard_Name"], "pcyp_organism": event["Source_Organism"],
                "pcyp_substrate": event["Substrate_Name"], "pcyp_product": event["Product_Name"],
                "reference_reaction_id": ref["reference_reaction_id"], "reference_pathway_id": ref["reference_pathway_id"],
                "mapping_type": "M1_EXACT_DIRECTIONAL_DUAL_INCHIKEY", "mapping_status": "MAPPED",
                "substrate_inchikey": sub_key, "product_inchikey": product_key,
            })
        event_statuses.append({
            "frozen_event_id": event_id, "five_tier_grade": tier_by_event[event_id],
            "m1_status": "M1_MAPPED" if matches else "M1_NO_EXACT_REFERENCE_PAIR",
            "reference_match_count": str(len(matches)),
            "reference_reaction_ids": ";".join(sorted({m["reference_reaction_id"] for m in matches})),
            "reference_pathway_ids": ";".join(sorted({m["reference_pathway_id"] for m in matches})),
            "substrate_inchikey": sub_key, "product_inchikey": product_key,
        })
    for ref in reference_reactions:
        ref["pcypcatdb_mapping_status"] = "M1_EXACT_MAPPED" if (ref["reference_reaction_id"], ref["reference_pathway_id"]) in mapped_reference_edges else "NOT_MAPPED_M1"
    write_tsv(out / "08_M1_EXACT_STRUCTURE_MAPPINGS.tsv", mapping_rows, [
        "frozen_event_id", "five_tier_grade", "pcyp_enzyme", "pcyp_organism", "pcyp_substrate", "pcyp_product",
        "reference_reaction_id", "reference_pathway_id", "mapping_type", "mapping_status", "substrate_inchikey", "product_inchikey",
    ])
    write_tsv(out / "09_FROZEN_EVENT_REFERENCE_STATUS.tsv", event_statuses, [
        "frozen_event_id", "five_tier_grade", "m1_status", "reference_match_count", "reference_reaction_ids", "reference_pathway_ids", "substrate_inchikey", "product_inchikey",
    ])
    write_tsv(reaction_path, reference_reactions, ["reference_reaction_id", "reference_pathway_id", "reaction_direction", "substrate_kegg_ids", "product_kegg_ids", "linked_ko_or_ec_entries", "cyp_annotation_status", "pcypcatdb_mapping_status", "source_database"])
    (out / "M1_MAPPING_SUMMARY.json").write_text(json.dumps({
        "created_utc": release_stamp(), "frozen_events": len(frozen_rows), "m1_mapping_rows": len(mapping_rows),
        "m1_mapped_events": sum(r["m1_status"] == "M1_MAPPED" for r in event_statuses),
        "m1_not_evaluable_events": not_evaluable, "reference_edges_m1_mapped": len(mapped_reference_edges),
        "mapping_contract": "M1 only: exact direction-preserving dual full InChIKey. M2/M3 are not inferred.",
    }, ensure_ascii=False, indent=2), encoding="utf-8")


def binomial(value: str) -> str:
    words = value.replace("_", " ").split()
    return " ".join(words[:2]).casefold() if len(words) >= 2 else value.casefold()


def discover_plant_scope(out: Path) -> None:
    """Match frozen source species to KEGG records, retaining ambiguity."""
    log: list[dict[str, str]] = []
    snapshot = out / "raw_kegg_organism_catalogue.html"
    if snapshot.exists():
        organism_payload = snapshot.read_text(encoding="utf-8")
        log.append({
            "url": KEGG_ORGANISM_CATALOGUE, "accessed_utc": release_stamp(), "status": "REUSED_LOCAL_PUBLIC_SNAPSHOT",
            "sha256": hashlib.sha256(organism_payload.encode("utf-8")).hexdigest(), "bytes": str(len(organism_payload.encode("utf-8"))),
        })
    else:
        organism_payload = get_public_text(KEGG_ORGANISM_CATALOGUE, log)
        snapshot.write_text(organism_payload, encoding="utf-8")
    kegg_rows = []
    in_plants = False
    for block in re.findall(r"<tr(?:\s[^>]*)?>.*?</tr>", organism_payload, flags=re.S | re.I):
        row_id = re.search(r'<tr\s+id="([^"]+)"', block, flags=re.I)
        if row_id and row_id.group(1) == "2":
            in_plants = True
        elif row_id and row_id.group(1) != "2":
            in_plants = False
        if not in_plants:
            continue
        code_match = re.search(r"show_organism\?org=([A-Za-z0-9_]+)", block)
        cells = re.findall(r"<td(?:\s[^>]*)?>(.*?)</td>", block, flags=re.S | re.I)
        clean_cells = [html.unescape(re.sub(r"<[^>]+>", "", cell)).strip() for cell in cells]
        name = next((cell for cell in clean_cells if re.match(r"^[A-Z][a-z]+\s+[a-z]+", cell)), "")
        if code_match and name:
            kegg_rows.append({
                "kegg_entry": "KEGG_ORGANISM_CATALOGUE", "kegg_organism_code": code_match.group(1),
                "kegg_name": name, "kegg_lineage": "Plants",
            })
    by_binomial: dict[str, list[dict[str, str]]] = {}
    for row in kegg_rows:
        by_binomial.setdefault(binomial(row["kegg_name"]), []).append(row)
    with FROZEN_MASTER.open(encoding="utf-8-sig", newline="") as handle:
        frozen = list(csv.DictReader(handle, delimiter="\t"))
    event_count: dict[str, int] = {}
    for row in frozen:
        source = row["Source_Organism"].strip()
        if source:
            event_count[source] = event_count.get(source, 0) + 1
    scope_rows = []
    for source, count in sorted(event_count.items(), key=lambda x: (-x[1], x[0])):
        matches = by_binomial.get(binomial(source), [])
        plant_matches = [r for r in matches if r["kegg_lineage"] == "Plants"]
        if len(plant_matches) == 1:
            match = plant_matches[0]
            status = "EXACT_BINOMIAL_KEGG_PLANT"
        elif len(plant_matches) > 1:
            match = {"kegg_entry": "", "kegg_organism_code": "", "kegg_name": "", "kegg_lineage": ""}
            status = "AMBIGUOUS_KEGG_PLANT"
        elif matches:
            match = matches[0]
            status = "MATCHED_NON_PLANT_OR_UNCLASSIFIED"
        else:
            match = {"kegg_entry": "", "kegg_organism_code": "", "kegg_name": "", "kegg_lineage": ""}
            status = "NO_EXACT_KEGG_BINOMIAL"
        scope_rows.append({
            "pcyp_source_organism": source, "frozen_event_count": str(count), "match_status": status,
            **match,
        })
    write_tsv(out / "11_KEGG_PLANT_SCOPE_CANDIDATES.tsv", scope_rows, [
        "pcyp_source_organism", "frozen_event_count", "match_status", "kegg_entry", "kegg_organism_code", "kegg_name", "kegg_lineage",
    ])
    with (out / "REQUEST_LOG.tsv").open("a", encoding="utf-8", newline="") as handle:
        csv.DictWriter(handle, fieldnames=["url", "accessed_utc", "status", "sha256", "bytes"], delimiter="\t").writerows(log)
    (out / "PLANT_SCOPE_SUMMARY.json").write_text(json.dumps({
        "created_utc": release_stamp(), "pcyp_source_organisms": len(scope_rows),
        "exact_kegg_plant_species": sum(r["match_status"] == "EXACT_BINOMIAL_KEGG_PLANT" for r in scope_rows),
        "events_in_exact_kegg_plant_species": sum(int(r["frozen_event_count"]) for r in scope_rows if r["match_status"] == "EXACT_BINOMIAL_KEGG_PLANT"),
        "mapping_rule": "Exact normalized binomial only; synonyms and ambiguous matches not auto-selected.",
    }, ensure_ascii=False, indent=2), encoding="utf-8")


def discover_plant_pathways(out: Path, batch_limit: int | None, authorised_over_100: bool) -> None:
    scope_path = out / "11_KEGG_PLANT_SCOPE_CANDIDATES.tsv"
    if not scope_path.exists():
        raise SystemExit("Run `discover-plant-scope` before `discover-plant-pathways`.")
    with scope_path.open(encoding="utf-8", newline="") as handle:
        scope_rows = [r for r in csv.DictReader(handle, delimiter="\t") if r["match_status"] == "EXACT_BINOMIAL_KEGG_PLANT"]
    raw_dir = out / "raw_kegg_plant_pathway_lists"; raw_dir.mkdir(exist_ok=True)
    pending = [r for r in scope_rows if not (raw_dir / f"{r['kegg_organism_code']}.txt").exists()]
    if batch_limit is not None:
        pending = pending[:batch_limit]
    if len(pending) > 100 and not authorised_over_100:
        raise SystemExit(f"Refusing {len(pending)} KEGG plant pathway-list calls without explicit authorised batching.")
    log: list[dict[str, str]] = []
    client = KeggClient(log)
    for index, row in enumerate(pending, 1):
        code = row["kegg_organism_code"]
        payload = client.get(f"list/pathway/{code}")
        (raw_dir / f"{code}.txt").write_text(payload, encoding="utf-8")
        print(f"[{index}/{len(pending)}] {code}: pathway catalogue captured", flush=True)
    available_rows: list[dict[str, str]] = []
    for scope in scope_rows:
        code = scope["kegg_organism_code"]
        snapshot = raw_dir / f"{code}.txt"
        if not snapshot.exists():
            continue
        for line in snapshot.read_text(encoding="utf-8").splitlines():
            try:
                pathway_id, name = line.split("\t", 1)
            except ValueError:
                continue
            numeric = pathway_id[-5:]
            if f"map{numeric}" not in NATURAL_PRODUCT_MAP_IDS:
                continue
            available_rows.append({
                "pcyp_source_organism": scope["pcyp_source_organism"], "frozen_event_count": scope["frozen_event_count"],
                "kegg_organism_code": code, "plant_pathway_id": pathway_id, "reference_map_id": f"map{numeric}",
                "pathway_name": name, "availability_status": "AVAILABLE_FROM_KEGG",
            })
    write_tsv(out / "12_PLANT_REFERENCE_PATHWAY_AVAILABILITY.tsv", available_rows, [
        "pcyp_source_organism", "frozen_event_count", "kegg_organism_code", "plant_pathway_id", "reference_map_id", "pathway_name", "availability_status",
    ])
    with (out / "REQUEST_LOG.tsv").open("a", encoding="utf-8", newline="") as handle:
        csv.DictWriter(handle, fieldnames=["url", "accessed_utc", "status", "sha256", "bytes"], delimiter="\t").writerows(log)
    (out / "PLANT_PATHWAY_AVAILABILITY_SUMMARY.json").write_text(json.dumps({
        "created_utc": release_stamp(), "exact_plant_species": len(scope_rows),
        "retrieved_species_this_stage": len(pending), "species_with_cached_catalogue": sum((raw_dir / f"{r['kegg_organism_code']}.txt").exists() for r in scope_rows),
        "plant_reference_pathway_rows": len(available_rows),
        "next_gate": "ORGANISM_SPECIFIC_KGML_EXTRACTION",
    }, ensure_ascii=False, indent=2), encoding="utf-8")


def parse_plant_kgml(row: dict[str, str], payload: str) -> list[dict[str, str]]:
    root = ET.fromstring(payload)
    entries = {entry.attrib["id"]: dict(entry.attrib) for entry in root.findall("entry")}
    reactions = []
    for reaction in root.findall("reaction"):
        substrates = ";".join(entries.get(s.attrib.get("id", ""), {}).get("name", "") for s in reaction.findall("substrate"))
        products = ";".join(entries.get(p.attrib.get("id", ""), {}).get("name", "") for p in reaction.findall("product"))
        linked_gene_entries = " ".join(e.get("name", "") for e in entries.values() if reaction.attrib.get("name", "") in e.get("reaction", "").split())
        for reaction_id in reaction.attrib.get("name", "").split():
            reactions.append({
                "pcyp_source_organism": row["pcyp_source_organism"], "kegg_organism_code": row["kegg_organism_code"],
                "plant_pathway_id": row["plant_pathway_id"], "reference_map_id": row["reference_map_id"],
                "reference_reaction_id": reaction_id, "reaction_direction": reaction.attrib.get("type", ""),
                "substrate_kegg_ids": substrates, "product_kegg_ids": products,
                "linked_organism_gene_entries": linked_gene_entries,
                "cyp_annotation_status": "PENDING_ORGANISM_GENE_TO_KO_ANNOTATION",
                "pcypcatdb_mapping_status": "NOT_MAPPED",
                "source_database": "KEGG",
            })
    return reactions


def fetch_plant_kgml(out: Path, batch_limit: int | None, authorised_over_100: bool) -> None:
    availability_path = out / "12_PLANT_REFERENCE_PATHWAY_AVAILABILITY.tsv"
    if not availability_path.exists():
        raise SystemExit("Run `discover-plant-pathways` before `fetch-plant-kgml`.")
    with availability_path.open(encoding="utf-8", newline="") as handle:
        pathways = list(csv.DictReader(handle, delimiter="\t"))
    raw_dir = out / "raw_kegg_plant_kgml"; raw_dir.mkdir(exist_ok=True)
    pending = [r for r in pathways if not (raw_dir / f"{r['plant_pathway_id'].removeprefix('path:')}.kgml").exists()]
    if batch_limit is not None:
        pending = pending[:batch_limit]
    if len(pending) > 100 and not authorised_over_100:
        raise SystemExit(f"Refusing {len(pending)} organism-specific KGML calls without explicit authorised batching.")
    log: list[dict[str, str]] = []
    client = KeggClient(log)
    failures = []
    for index, row in enumerate(pending, 1):
        kgml_id = row["plant_pathway_id"].removeprefix("path:")
        try:
            payload = client.get(f"get/{kgml_id}/kgml")
        except RuntimeError as exc:
            failures.append({"plant_pathway_id": row["plant_pathway_id"], "kegg_organism_code": row["kegg_organism_code"], "reason": str(exc)})
            print(f"[{index}/{len(pending)}] {kgml_id}: unavailable", flush=True)
            continue
        (raw_dir / f"{kgml_id}.kgml").write_text(payload, encoding="utf-8")
        print(f"[{index}/{len(pending)}] {kgml_id}: captured", flush=True)
    all_reactions = []
    for row in pathways:
        kgml_id = row["plant_pathway_id"].removeprefix("path:")
        snapshot = raw_dir / f"{kgml_id}.kgml"
        if snapshot.exists():
            all_reactions.extend(parse_plant_kgml(row, snapshot.read_text(encoding="utf-8")))
    unique_reactions = {(r["kegg_organism_code"], r["plant_pathway_id"], r["reference_reaction_id"]): r for r in all_reactions}
    write_tsv(out / "13_PLANT_REFERENCE_REACTIONS.tsv", list(unique_reactions.values()), [
        "pcyp_source_organism", "kegg_organism_code", "plant_pathway_id", "reference_map_id", "reference_reaction_id", "reaction_direction",
        "substrate_kegg_ids", "product_kegg_ids", "linked_organism_gene_entries", "cyp_annotation_status", "pcypcatdb_mapping_status", "source_database",
    ])
    failure_path = out / "PLANT_KGML_UNAVAILABLE.tsv"
    old_failures = []
    if failure_path.exists():
        with failure_path.open(encoding="utf-8", newline="") as handle:
            old_failures = list(csv.DictReader(handle, delimiter="\t"))
    failure_by_id = {r["plant_pathway_id"]: r for r in [*old_failures, *failures]}
    # A later successful retry clears the earlier transient-failure record.
    failure_by_id = {
        pathway_id: row for pathway_id, row in failure_by_id.items()
        if not (raw_dir / f"{pathway_id.removeprefix('path:')}.kgml").exists()
    }
    write_tsv(failure_path, list(failure_by_id.values()), ["plant_pathway_id", "kegg_organism_code", "reason"])
    with (out / "REQUEST_LOG.tsv").open("a", encoding="utf-8", newline="") as handle:
        csv.DictWriter(handle, fieldnames=["url", "accessed_utc", "status", "sha256", "bytes"], delimiter="\t").writerows(log)
    (out / "PLANT_KGML_SUMMARY.json").write_text(json.dumps({
        "created_utc": release_stamp(), "available_species_pathway_pairs": len(pathways), "retrieved_this_stage": len(pending),
        "cached_kgml": sum((raw_dir / f"{r['plant_pathway_id'].removeprefix('path:')}.kgml").exists() for r in pathways),
        "plant_reference_reaction_rows": len(unique_reactions), "kgml_unavailable": len(failure_by_id),
        "next_gate": "ORGANISM_GENE_TO_KO_AND_M1_M2_M3_MAPPING",
    }, ensure_ascii=False, indent=2), encoding="utf-8")


def fetch_plant_gene_ko(out: Path, batch_limit: int | None, authorised_over_100: bool) -> None:
    scope_path = out / "11_KEGG_PLANT_SCOPE_CANDIDATES.tsv"
    if not scope_path.exists():
        raise SystemExit("Run `discover-plant-scope` before `fetch-plant-gene-ko`.")
    with scope_path.open(encoding="utf-8", newline="") as handle:
        species = [r for r in csv.DictReader(handle, delimiter="\t") if r["match_status"] == "EXACT_BINOMIAL_KEGG_PLANT"]
    raw_dir = out / "raw_kegg_plant_gene_ko"; raw_dir.mkdir(exist_ok=True)
    pending = [r for r in species if not (raw_dir / f"{r['kegg_organism_code']}.tsv").exists()]
    if batch_limit is not None:
        pending = pending[:batch_limit]
    if len(pending) > 100 and not authorised_over_100:
        raise SystemExit(f"Refusing {len(pending)} KEGG plant gene-to-KO calls without explicit authorised batching.")
    log: list[dict[str, str]] = []
    client = KeggClient(log)
    for index, row in enumerate(pending, 1):
        code = row["kegg_organism_code"]
        payload = client.get(f"link/ko/{code}")
        (raw_dir / f"{code}.tsv").write_text(payload, encoding="utf-8")
        print(f"[{index}/{len(pending)}] {code}: gene-to-KO links captured", flush=True)
    # Store the provider's explicit CYP KO set independently, rather than
    # inferring CYP from generic monooxygenase wording.
    cyp_payload = client.get("find/ko/cytochrome+P450")
    cyp_kos = {f"ko:{line.split(chr(9), 1)[0]}" for line in cyp_payload.splitlines() if "\t" in line}
    gene_to_ko: dict[str, set[str]] = {}
    for row in species:
        snapshot = raw_dir / f"{row['kegg_organism_code']}.tsv"
        if not snapshot.exists():
            continue
        for line in snapshot.read_text(encoding="utf-8").splitlines():
            try:
                gene, ko = line.split("\t", 1)
            except ValueError:
                continue
            gene_to_ko.setdefault(gene, set()).add(ko)
    gene_rows = [{
        "kegg_gene_id": gene, "ko_ids": ";".join(sorted(kos)),
        "cyp_ko_status": "EXPLICIT_CYTOCHROME_P450" if any(ko in cyp_kos for ko in kos) else "NOT_EXPLICIT_CYTOCHROME_P450",
        "source_database": "KEGG",
    } for gene, kos in sorted(gene_to_ko.items())]
    write_tsv(out / "14_PLANT_GENE_TO_KO.tsv", gene_rows, ["kegg_gene_id", "ko_ids", "cyp_ko_status", "source_database"])
    reaction_path = out / "13_PLANT_REFERENCE_REACTIONS.tsv"
    if reaction_path.exists():
        with reaction_path.open(encoding="utf-8", newline="") as handle:
            reactions = list(csv.DictReader(handle, delimiter="\t"))
        gene_status = {r["kegg_gene_id"]: r["cyp_ko_status"] for r in gene_rows}
        for reaction in reactions:
            genes = reaction["linked_organism_gene_entries"].split()
            if not genes:
                reaction["cyp_annotation_status"] = "UNRESOLVED_NO_KEGG_GENE"
            elif any(gene_status.get(g) == "EXPLICIT_CYTOCHROME_P450" for g in genes):
                reaction["cyp_annotation_status"] = "CYP_REFERENCE_EDGE_KEGG_GENE_KO"
            elif all(g in gene_status for g in genes):
                reaction["cyp_annotation_status"] = "NON_CYP_REFERENCE_EDGE_KEGG_GENE_KO"
            else:
                reaction["cyp_annotation_status"] = "UNRESOLVED_GENE_TO_KO"
        write_tsv(reaction_path, reactions, [
            "pcyp_source_organism", "kegg_organism_code", "plant_pathway_id", "reference_map_id", "reference_reaction_id", "reaction_direction",
            "substrate_kegg_ids", "product_kegg_ids", "linked_organism_gene_entries", "cyp_annotation_status", "pcypcatdb_mapping_status", "source_database",
        ])
    with (out / "REQUEST_LOG.tsv").open("a", encoding="utf-8", newline="") as handle:
        csv.DictWriter(handle, fieldnames=["url", "accessed_utc", "status", "sha256", "bytes"], delimiter="\t").writerows(log)
    (out / "PLANT_GENE_KO_SUMMARY.json").write_text(json.dumps({
        "created_utc": release_stamp(), "exact_plant_species": len(species), "retrieved_species_this_stage": len(pending),
        "gene_to_ko_rows": len(gene_rows), "explicit_cyp_genes": sum(r["cyp_ko_status"] == "EXPLICIT_CYTOCHROME_P450" for r in gene_rows),
    }, ensure_ascii=False, indent=2), encoding="utf-8")


def map_plant_reactions(out: Path) -> None:
    """Create M1/M2 mapping tables without promoting any candidate to truth."""
    pathway_path = out / "13_PLANT_REFERENCE_REACTIONS.tsv"
    structure_path = out / "07_REFERENCE_COMPOUND_STRUCTURES.tsv"
    availability_path = out / "12_PLANT_REFERENCE_PATHWAY_AVAILABILITY.tsv"
    if not pathway_path.exists() or not structure_path.exists() or not availability_path.exists():
        raise SystemExit("Run plant KGML and PubChem structure retrieval before `map-plant-reactions`.")
    with pathway_path.open(encoding="utf-8", newline="") as handle:
        reactions = list(csv.DictReader(handle, delimiter="\t"))
    with structure_path.open(encoding="utf-8", newline="") as handle:
        structures = {r["reference_compound_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    exact_pairs: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    connectivity_pairs: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for reaction in reactions:
        substrates = [x for x in reaction["substrate_kegg_ids"].split(";") if x]
        products = [x for x in reaction["product_kegg_ids"].split(";") if x]
        if len(substrates) != 1 or len(products) != 1:
            continue
        sub_key = structures.get(substrates[0], {}).get("inchikey", "")
        product_key = structures.get(products[0], {}).get("inchikey", "")
        if not sub_key or not product_key:
            continue
        exact_pairs.setdefault((reaction["pcyp_source_organism"], sub_key, product_key), []).append(reaction)
        connectivity_pairs.setdefault((reaction["pcyp_source_organism"], sub_key[:14], product_key[:14]), []).append(reaction)
    with FROZEN_MASTER.open(encoding="utf-8-sig", newline="") as handle:
        frozen = list(csv.DictReader(handle, delimiter="\t"))
    with FROZEN_TIERS.open(encoding="utf-8-sig", newline="") as handle:
        tiers = {r["Linked_Event_ID"]: r["GOLD_FIVE_TIER"] for r in csv.DictReader(handle, delimiter="\t")}
    mapping_rows, event_rows, m1_edges, m2_edges = [], [], set(), set()
    for event in frozen:
        event_id = event["Linked_Event_IDs"]
        organism = event["Source_Organism"].strip()
        sub_key = inchikey_from_smiles(event["Substrate_SMILES"])
        product_key = inchikey_from_smiles(event["Product_SMILES"])
        if not organism or not sub_key or not product_key:
            event_rows.append({"frozen_event_id": event_id, "five_tier_grade": tiers[event_id], "source_organism": organism, "mapping_status": "NOT_EVALUABLE_FOR_PLANT_M1_M2", "m1_count": "0", "m2_candidate_count": "0"})
            continue
        m1 = exact_pairs.get((organism, sub_key, product_key), [])
        m2 = [] if m1 else connectivity_pairs.get((organism, sub_key[:14], product_key[:14]), [])
        for ref in m1:
            key = (ref["kegg_organism_code"], ref["plant_pathway_id"], ref["reference_reaction_id"])
            m1_edges.add(key)
            mapping_rows.append({
                "frozen_event_id": event_id, "five_tier_grade": tiers[event_id], "pcyp_source_organism": organism,
                "reference_organism_code": ref["kegg_organism_code"], "reference_pathway_id": ref["plant_pathway_id"], "reference_reaction_id": ref["reference_reaction_id"],
                "mapping_type": "M1_EXACT_DIRECTIONAL_DUAL_INCHIKEY", "mapping_status": "ACCEPTED_M1",
                "review_requirement": "NONE", "substrate_inchikey": sub_key, "product_inchikey": product_key,
            })
        for ref in m2:
            key = (ref["kegg_organism_code"], ref["plant_pathway_id"], ref["reference_reaction_id"])
            m2_edges.add(key)
            mapping_rows.append({
                "frozen_event_id": event_id, "five_tier_grade": tiers[event_id], "pcyp_source_organism": organism,
                "reference_organism_code": ref["kegg_organism_code"], "reference_pathway_id": ref["plant_pathway_id"], "reference_reaction_id": ref["reference_reaction_id"],
                "mapping_type": "M2_CONNECTIVITY_DUAL_INCHIKEY", "mapping_status": "CANDIDATE_REVIEW_REQUIRED",
                "review_requirement": "CURATOR_CONFIRM_STEREOCHEMISTRY_AND_REACTION_CONTEXT", "substrate_inchikey": sub_key, "product_inchikey": product_key,
            })
        event_rows.append({
            "frozen_event_id": event_id, "five_tier_grade": tiers[event_id], "source_organism": organism,
            "mapping_status": "M1_ACCEPTED" if m1 else ("M2_REVIEW_CANDIDATE" if m2 else "NO_M1_OR_M2_MATCH"),
            "m1_count": str(len(m1)), "m2_candidate_count": str(len(m2)),
        })
    for reaction in reactions:
        key = (reaction["kegg_organism_code"], reaction["plant_pathway_id"], reaction["reference_reaction_id"])
        reaction["pcypcatdb_mapping_status"] = "M1_EXACT_MAPPED" if key in m1_edges else ("M2_REVIEW_CANDIDATE" if key in m2_edges else "NOT_MAPPED")
    write_tsv(out / "15_PLANT_M1_M2_MAPPING_ROWS.tsv", mapping_rows, [
        "frozen_event_id", "five_tier_grade", "pcyp_source_organism", "reference_organism_code", "reference_pathway_id", "reference_reaction_id",
        "mapping_type", "mapping_status", "review_requirement", "substrate_inchikey", "product_inchikey",
    ])
    write_tsv(out / "16_FROZEN_EVENT_PLANT_MAPPING_STATUS.tsv", event_rows, [
        "frozen_event_id", "five_tier_grade", "source_organism", "mapping_status", "m1_count", "m2_candidate_count",
    ])
    write_tsv(pathway_path, reactions, [
        "pcyp_source_organism", "kegg_organism_code", "plant_pathway_id", "reference_map_id", "reference_reaction_id", "reaction_direction",
        "substrate_kegg_ids", "product_kegg_ids", "linked_organism_gene_entries", "cyp_annotation_status", "pcypcatdb_mapping_status", "source_database",
    ])
    with availability_path.open(encoding="utf-8", newline="") as handle:
        availability = list(csv.DictReader(handle, delimiter="\t"))
    raw_dir = out / "raw_kegg_plant_kgml"
    all_kgml_complete = all((raw_dir / f"{r['plant_pathway_id'].removeprefix('path:')}.kgml").exists() for r in availability)
    (out / "PLANT_MAPPING_SUMMARY.json").write_text(json.dumps({
        "created_utc": release_stamp(), "frozen_events": len(frozen), "m1_accepted_mapping_rows": len(m1_edges),
        "m2_review_candidate_mapping_rows": len(m2_edges), "all_plant_kgml_complete": all_kgml_complete,
        "m3_status": "NOT_AUTO_INFERRED; MANUAL_CURATOR_DECISION_REQUIRED",
        "coverage_publication_status": "READY_FOR_DENOMINATOR_CALCULATION" if all_kgml_complete else "BLOCKED_PENDING_COMPLETE_PLANT_KGML",
    }, ensure_ascii=False, indent=2), encoding="utf-8")


def candidate_rows(pathways: list[dict[str, str]]) -> list[dict[str, str]]:
    rows = []
    for row in pathways:
        pid = row["reference_pathway_id"]
        if pid in NATURAL_PRODUCT_MAP_IDS:
            rows.append({
                **row,
                # KEGG's catalogue calls these ``map`` reference pathways,
                # whereas its KGML endpoint exposes the corresponding ``ko``
                # (reference orthology) map.  Keep both identifiers explicit
                # so the URL transformation is never hidden in analysis code.
                "kgml_pathway_id": f"ko{pid[3:]}",
                "source_database": "KEGG",
                "source_scope": "KEGG reference map; natural-product discovery scope",
                "reference_status": "CANDIDATE_FOR_KGML_EXTRACTION",
                "includes_microbes": "REFERENCE_MAP_MAY_SPAN_ORGANISMS",
            })
    return sorted(rows, key=lambda r: r["reference_pathway_id"])


def probe(out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    log: list[dict[str, str]] = []
    client = KeggClient(log)
    info = client.get("info/pathway")
    all_pathways = parse_pathway_list(client.get("list/pathway"))
    candidates = candidate_rows(all_pathways)
    write_tsv(out / "00_KEGG_REFERENCE_PATHWAY_CANDIDATES.tsv", candidates, [
        "reference_pathway_id", "kgml_pathway_id", "reference_pathway_name", "source_database", "source_scope", "reference_status", "includes_microbes"
    ])
    write_tsv(out / "REQUEST_LOG.tsv", log, ["url", "accessed_utc", "status", "sha256", "bytes"])
    manifest = {
        "created_utc": release_stamp(),
        "mode": "probe",
        "database": "KEGG REST API",
        "source_release_info": info,
        "all_reference_pathways": len(all_pathways),
        "natural_product_candidate_maps": len(candidates),
        "request_count": len(log),
        "rate_limit_seconds": MIN_INTERVAL_S,
        "status": "DISCOVERY_ONLY_NO_COVERAGE_OR_ABLATION",
        "metacyc_status": "NOT_ACQUIRED_REQUIRES_PUBLIC_EXPORT_OR_AUTHORISED_SERVICE",
    }
    (out / "RETRIEVAL_MANIFEST.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"all_reference_pathways": len(all_pathways), "candidate_maps": len(candidates), "requests": len(log)}, ensure_ascii=False))


def classify_reference_edge(entries: dict[str, dict[str, str]], reaction: ET.Element) -> tuple[str, str]:
    """Return annotation state, not an inferred CYP call."""
    linked_entries = [e for e in entries.values() if reaction.attrib.get("name", "") in e.get("reaction", "").split()]
    enzymes = " ".join(e.get("name", "") for e in linked_entries)
    # KGML's reference map KO labels alone do not establish a P450 family.
    return ("CYP_STATUS_PENDING_ANNOTATION", enzymes)


def parse_kgml(pathway_id: str, payload: str) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    root = ET.fromstring(payload)
    entries: dict[str, dict[str, str]] = {}
    compounds: list[dict[str, str]] = []
    for entry in root.findall("entry"):
        data = dict(entry.attrib)
        entries[data["id"]] = data
        if data.get("type") == "compound":
            for name in data.get("name", "").split():
                compounds.append({"reference_compound_id": name, "reference_pathway_id": pathway_id, "source_database": "KEGG", "structure_status": "KEGG_ID_ONLY_PENDING_STRUCTURE"})
    reactions: list[dict[str, str]] = []
    for rxn in root.findall("reaction"):
        status, enzyme_ids = classify_reference_edge(entries, rxn)
        substrates = ";".join(entries.get(s.attrib.get("id", ""), {}).get("name", "") for s in rxn.findall("substrate"))
        products = ";".join(entries.get(p.attrib.get("id", ""), {}).get("name", "") for p in rxn.findall("product"))
        for kegg_reaction_id in rxn.attrib.get("name", "").split():
            reactions.append({
                "reference_reaction_id": kegg_reaction_id,
                "reference_pathway_id": pathway_id,
                "reaction_direction": rxn.attrib.get("type", ""),
                "substrate_kegg_ids": substrates,
                "product_kegg_ids": products,
                "linked_ko_or_ec_entries": enzyme_ids,
                "cyp_annotation_status": status,
                "pcypcatdb_mapping_status": "NOT_MAPPED",
                "source_database": "KEGG",
            })
    return compounds, reactions


def annotate_kos(out: Path) -> None:
    reaction_path = out / "03_Reference_Reactions.tsv"
    if not reaction_path.exists():
        raise SystemExit("Run `fetch-kgml` before `annotate-kos`.")
    with reaction_path.open(encoding="utf-8", newline="") as handle:
        reactions = list(csv.DictReader(handle, delimiter="\t"))
    ko_ids = sorted({token for row in reactions for token in row["linked_ko_or_ec_entries"].split() if token.startswith("ko:")})
    ko_path = out / "04_KEGG_KO_ANNOTATIONS.tsv"
    log: list[dict[str, str]] = []
    client = KeggClient(log)
    # KEGG `find` is the provider's own index.  We deliberately classify an
    # edge as CYP only when one of its KOs is returned by this exact query;
    # anything else is only non-explicit, never proof that a reaction is not
    # P450 in a particular organism.
    payload = client.get("find/ko/cytochrome+P450")
    cyp_search = {}
    for line in payload.splitlines():
        try:
            ko_id, definition = line.split("\t", 1)
        except ValueError:
            continue
        cyp_search[f"ko:{ko_id}"] = definition
    ko_rows = [{
        "ko_id": ko_id,
        "ko_name": cyp_search.get(ko_id, ""),
        "ko_definition": cyp_search.get(ko_id, ""),
        "ko_class": "",
        "cyp_ko_status": "EXPLICIT_CYTOCHROME_P450" if ko_id in cyp_search else "NOT_EXPLICIT_CYTOCHROME_P450",
        "source_database": "KEGG_FIND_KO_CYTOCHROME_P450",
    } for ko_id in ko_ids]
    write_tsv(ko_path, ko_rows, ["ko_id", "ko_name", "ko_definition", "ko_class", "cyp_ko_status", "source_database"])
    annotation = {row["ko_id"]: row["cyp_ko_status"] for row in ko_rows}
    for row in reactions:
        linked = [token for token in row["linked_ko_or_ec_entries"].split() if token.startswith("ko:")]
        if not linked:
            row["cyp_annotation_status"] = "UNRESOLVED_NO_KEGG_KO"
        elif any(annotation.get(ko) == "EXPLICIT_CYTOCHROME_P450" for ko in linked):
            row["cyp_annotation_status"] = "CYP_REFERENCE_EDGE_KEGG_KO"
        elif all(annotation.get(ko) == "NOT_EXPLICIT_CYTOCHROME_P450" for ko in linked):
            row["cyp_annotation_status"] = "NON_CYP_REFERENCE_EDGE_KEGG_KO"
        else:
            row["cyp_annotation_status"] = "UNRESOLVED_KEGG_KO"
    write_tsv(reaction_path, reactions, ["reference_reaction_id", "reference_pathway_id", "reaction_direction", "substrate_kegg_ids", "product_kegg_ids", "linked_ko_or_ec_entries", "cyp_annotation_status", "pcypcatdb_mapping_status", "source_database"])
    with (out / "REQUEST_LOG.tsv").open("a", encoding="utf-8", newline="") as handle:
        csv.DictWriter(handle, fieldnames=["url", "accessed_utc", "status", "sha256", "bytes"], delimiter="\t").writerows(log)
    summary = {
        "created_utc": release_stamp(), "unique_kos": len(ko_ids), "request_count_this_stage": len(log),
        "cyp_ko_count": sum(r["cyp_ko_status"] == "EXPLICIT_CYTOCHROME_P450" for r in ko_rows),
        "coverage_status": "BLOCKED_PENDING_STRUCTURE_MATCHING_AND_PLANT_SPECIFIC_REFERENCE_SCOPE",
    }
    (out / "KO_ANNOTATION_SUMMARY.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare_pcyp(out: Path) -> None:
    if not FROZEN_MASTER.exists() or not FROZEN_TIERS.exists():
        raise SystemExit("Frozen master and five-tier release TSVs are required.")
    with FROZEN_MASTER.open(encoding="utf-8-sig", newline="") as handle:
        master = list(csv.DictReader(handle, delimiter="\t"))
    with FROZEN_TIERS.open(encoding="utf-8-sig", newline="") as handle:
        tiers = {r["Linked_Event_ID"]: r for r in csv.DictReader(handle, delimiter="\t")}
    rows: list[dict[str, str]] = []
    missing_tier = []
    for record in master:
        event_id = record["Linked_Event_IDs"]
        tier = tiers.get(event_id)
        if tier is None:
            missing_tier.append(event_id)
        rows.append({
            "frozen_event_id": event_id,
            "five_tier_grade": tier["GOLD_FIVE_TIER"] if tier else "MISSING_TIER",
            "pmid": record["PMID"],
            "enzyme_standard_name": record["Enzyme_Standard_Name"],
            "source_organism": record["Source_Organism"],
            "substrate_name": record["Substrate_Name"],
            "product_name": record["Product_Name"],
            "substrate_smiles": record["Substrate_SMILES"],
            "product_smiles": record["Product_SMILES"],
            "reaction_type": record["Reaction_Type"],
            "evidence_policy_grade": record["Evidence_Policy_Grade"],
            "chemical_qc": record["Chemical_Validation_Status"],
            "mapping_status": "PENDING_REFERENCE_CHEMISTRY",
            "mapping_rule": "M1_THEN_M2_THEN_M3; NO_MATCHING_EXECUTED",
        })
    if missing_tier:
        raise SystemExit(f"Frozen five-tier release lacks {len(missing_tier)} event IDs.")
    write_tsv(out / "05_FROZEN_PCYP_MAPPING_INPUT.tsv", rows, [
        "frozen_event_id", "five_tier_grade", "pmid", "enzyme_standard_name", "source_organism",
        "substrate_name", "product_name", "substrate_smiles", "product_smiles", "reaction_type",
        "evidence_policy_grade", "chemical_qc", "mapping_status", "mapping_rule",
    ])
    summary = {
        "created_utc": release_stamp(), "frozen_events": len(rows),
        "master_sha256": sha256_file(FROZEN_MASTER), "five_tier_sha256": sha256_file(FROZEN_TIERS),
        "mapping_executed": False, "next_gate": "REFERENCE_COMPOUND_STRUCTURE_RESOLUTION",
    }
    (out / "PCYP_MAPPING_INPUT_SUMMARY.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")


def fetch_kgml(out: Path, limit: int | None, offset: int) -> None:
    candidate_path = out / "00_KEGG_REFERENCE_PATHWAY_CANDIDATES.tsv"
    if not candidate_path.exists():
        raise SystemExit("Run `probe` before `fetch-kgml`.")
    with candidate_path.open(encoding="utf-8", newline="") as handle:
        candidates = list(csv.DictReader(handle, delimiter="\t"))
    all_candidates = candidates
    candidates = candidates[offset:]
    if limit is not None:
        candidates = candidates[:limit]
    # This guard intentionally requires an explicit user-authorized override above 100 calls.
    if len(candidates) > 100:
        raise SystemExit(f"Refusing {len(candidates)} KGML requests without an explicit bounded retrieval plan.")
    raw = out / "raw_kegg_kgml"; raw.mkdir(exist_ok=True)
    log: list[dict[str, str]] = []
    unavailable: list[dict[str, str]] = []
    client = KeggClient(log)
    compounds: list[dict[str, str]] = []
    reactions: list[dict[str, str]] = []
    for idx, row in enumerate(candidates, 1):
        pid = row["reference_pathway_id"]
        kgml_id = row.get("kgml_pathway_id") or f"ko{pid[3:]}"
        if (raw / f"{kgml_id}.kgml").exists():
            print(f"[{idx}/{len(candidates)}] {pid}: already captured; skipped", flush=True)
            continue
        try:
            payload = client.get(f"get/{kgml_id}/kgml")
        except RuntimeError as exc:
            # A reference-map catalogue item can legitimately lack a KO KGML
            # representation.  Record that provider-side limitation and
            # continue; it must never be silently treated as zero reactions.
            unavailable.append({
                "reference_pathway_id": pid,
                "kgml_pathway_id": kgml_id,
                "retrieval_status": "UNAVAILABLE_FROM_KEGG_KGML",
                "reason": str(exc),
            })
            print(f"[{idx}/{len(candidates)}] {pid}: unavailable ({exc})", flush=True)
            continue
        (raw / f"{kgml_id}.kgml").write_text(payload, encoding="utf-8")
        c_rows, r_rows = parse_kgml(pid, payload)
        print(f"[{idx}/{len(candidates)}] {pid}: compounds={len(c_rows)}, reactions={len(r_rows)}", flush=True)
    # Aggregate all successfully captured KGML files, rather than only the
    # current bounded batch.  This makes retrieval restartable after a network
    # interruption and avoids treating a partial batch as a complete network.
    for row in all_candidates:
        pid = row["reference_pathway_id"]
        kgml_id = row.get("kgml_pathway_id") or f"ko{pid[3:]}"
        snapshot = raw / f"{kgml_id}.kgml"
        if snapshot.exists():
            c_rows, r_rows = parse_kgml(pid, snapshot.read_text(encoding="utf-8"))
            compounds.extend(c_rows)
            reactions.extend(r_rows)
    unique_compounds = {r["reference_compound_id"]: r for r in compounds}
    unique_reactions = {(r["reference_reaction_id"], r["reference_pathway_id"]): r for r in reactions}
    existing_unavailable = []
    unavailable_path = out / "KGML_UNAVAILABLE.tsv"
    if unavailable_path.exists():
        with unavailable_path.open(encoding="utf-8", newline="") as handle:
            existing_unavailable = list(csv.DictReader(handle, delimiter="\t"))
    unavailable_by_id = {r["reference_pathway_id"]: r for r in [*existing_unavailable, *unavailable]}
    write_tsv(unavailable_path, list(unavailable_by_id.values()), ["reference_pathway_id", "kgml_pathway_id", "retrieval_status", "reason"])
    downloaded_ids: set[str] = set()
    for row in all_candidates:
        kgml_id = row.get("kgml_pathway_id") or f"ko{row['reference_pathway_id'][3:]}"
        if (raw / f"{kgml_id}.kgml").exists():
            downloaded_ids.add(row["reference_pathway_id"])
    pathway_rows = [{
        **row,
        "kgml_retrieval_status": (
            "DOWNLOADED" if row["reference_pathway_id"] in downloaded_ids
            else unavailable_by_id.get(row["reference_pathway_id"], {}).get("retrieval_status", "PENDING")
        ),
    } for row in all_candidates]
    write_tsv(out / "01_Reference_Pathways.tsv", pathway_rows, list(pathway_rows[0]) if pathway_rows else ["reference_pathway_id"])
    write_tsv(out / "02_Reference_Compounds.tsv", list(unique_compounds.values()), ["reference_compound_id", "reference_pathway_id", "source_database", "structure_status"])
    write_tsv(out / "03_Reference_Reactions.tsv", list(unique_reactions.values()), ["reference_reaction_id", "reference_pathway_id", "reaction_direction", "substrate_kegg_ids", "product_kegg_ids", "linked_ko_or_ec_entries", "cyp_annotation_status", "pcypcatdb_mapping_status", "source_database"])
    with (out / "REQUEST_LOG.tsv").open("a", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["url", "accessed_utc", "status", "sha256", "bytes"], delimiter="\t")
        writer.writerows(log)
    summary = {
        "created_utc": release_stamp(), "mode": "fetch-kgml", "kgml_maps_downloaded": len(downloaded_ids),
        "kgml_maps_with_reaction_edges": len({r["reference_pathway_id"] for r in reactions}),
        "catalogue_maps": len(all_candidates), "maps_downloaded_this_stage": len(candidates), "offset": offset,
        "unique_compounds": len(unique_compounds), "pathway_reaction_edges": len(unique_reactions),
        "unavailable_kgml_maps": len(unavailable_by_id),
        "request_count_this_stage": len(log), "coverage_status": "BLOCKED_PENDING_CYP_ANNOTATION_AND_STRUCTURE_MATCHING",
    }
    (out / "KGML_EXTRACTION_SUMMARY.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("probe", "fetch-kgml", "annotate-kos", "prepare-pcyp", "resolve-compounds", "resolve-pubchem", "map-m1", "discover-plant-scope", "discover-plant-pathways", "fetch-plant-kgml", "fetch-plant-gene-ko", "map-plant-reactions"))
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--limit", type=int, default=None, help="Bound KGML maps; use only after probe.")
    parser.add_argument("--offset", type=int, default=0, help="Resume KGML retrieval at this zero-based candidate index.")
    parser.add_argument("--batch-limit", type=int, default=None, help="Maximum pending KEGG compound batches for `resolve-compounds`.")
    parser.add_argument("--authorised-over-100", action="store_true", help="Record explicit user authorisation for a >100-call compound retrieval plan.")
    args = parser.parse_args()
    if args.mode == "probe":
        probe(args.out)
    elif args.mode == "fetch-kgml":
        fetch_kgml(args.out, args.limit, args.offset)
    elif args.mode == "annotate-kos":
        annotate_kos(args.out)
    elif args.mode == "prepare-pcyp":
        prepare_pcyp(args.out)
    elif args.mode == "resolve-compounds":
        resolve_compounds(args.out, args.batch_limit, args.authorised_over_100)
    elif args.mode == "resolve-pubchem":
        resolve_pubchem_structures(args.out, args.batch_limit)
    elif args.mode == "map-m1":
        map_m1(args.out)
    elif args.mode == "discover-plant-scope":
        discover_plant_scope(args.out)
    elif args.mode == "discover-plant-pathways":
        discover_plant_pathways(args.out, args.batch_limit, args.authorised_over_100)
    elif args.mode == "fetch-plant-kgml":
        fetch_plant_kgml(args.out, args.batch_limit, args.authorised_over_100)
    elif args.mode == "fetch-plant-gene-ko":
        fetch_plant_gene_ko(args.out, args.batch_limit, args.authorised_over_100)
    else:
        map_plant_reactions(args.out)


if __name__ == "__main__":
    main()
