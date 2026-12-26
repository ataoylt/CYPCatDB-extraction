#!/usr/bin/env python3
"""Run a read-only feasibility pilot for microbial KEGG biosynthetic modules.

This script deliberately treats fungal modules only as an *external reference
pilot*.  PCYPCatDB is a plant CYP database, so its output must not be used as a
plant-coverage statistic or written to any frozen PCYPCatDB artifact.

The pilot retrieves two explicitly scoped KEGG modules (M00893: lovastatin acid
and M00937: aflatoxin B1), their listed reactions, and any missing compound
identifiers.  It then performs endpoint-only strict chemistry matching against
the frozen release:

  M1_UNORIENTED = both full InChIKeys match a KEGG reaction endpoint pair.
  M2_CONNECTIVITY_CANDIDATE = both connectivity blocks match, but stereo or
  protonation differs; it is never counted as coverage without review.

KEGG reaction equations are normally reversible; this stage intentionally does
not claim a biological direction.  A directed pathway-coverage result requires
a separately curated route direction and taxon scope.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import time
import urllib.error
import urllib.request
from datetime import UTC, datetime
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "microbial_kegg_coverage_pilot_20261203"
MASTER = ROOT / "deliverables" / "PCYPCatDB_MODEL_CODE_V1" / "datasets" / "FROZEN_MASTER_2949.tsv"
TIERS = ROOT / "deliverables" / "PCYPCatDB_MODEL_CODE_V1" / "datasets" / "FROZEN_FIVE_TIER_RELEASE_2949.tsv"
STRUCTURES = ROOT / "outputs" / "reference_network_v2" / "07_REFERENCE_COMPOUND_STRUCTURES.tsv"
KEGG = "https://rest.kegg.jp"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
MODULES = {
    "M00893": {"name": "Lovastatin acid biosynthesis", "kingdom_scope": "fungal; Aspergillus terreus module", "total_cyp_steps": "3"},
    "M00937": {"name": "Aflatoxin B1 biosynthesis", "kingdom_scope": "fungal; Aspergillus flavus module", "total_cyp_steps": "6"},
}
MIN_INTERVAL = 0.36  # KEGG documents a limit of three requests per second.


def now() -> str:
    return datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


class Kegg:
    def __init__(self) -> None:
        self.last = 0.0
        self.log: list[dict[str, str]] = []

    def get(self, endpoint: str) -> str:
        delay = MIN_INTERVAL - (time.monotonic() - self.last)
        if delay > 0:
            time.sleep(delay)
        url = f"{KEGG}/{endpoint.lstrip('/')}"
        begun = now()
        try:
            with urllib.request.urlopen(url, timeout=60) as response:  # nosec B310 fixed source
                payload = response.read().decode("utf-8")
                status = str(response.status)
        except (urllib.error.URLError, urllib.error.HTTPError) as exc:
            self.last = time.monotonic()
            self.log.append({"url": url, "accessed_utc": begun, "status": f"ERROR:{type(exc).__name__}", "sha256": "", "bytes": "0"})
            raise RuntimeError(f"KEGG retrieval failed: {url}") from exc
        self.last = time.monotonic()
        self.log.append({"url": url, "accessed_utc": begun, "status": status, "sha256": hashlib.sha256(payload.encode()).hexdigest(), "bytes": str(len(payload.encode()))})
        return payload


def records(payload: str) -> list[str]:
    return [x.strip("\n") for x in payload.split("///") if x.strip()]


def fields(record: str) -> dict[str, list[str]]:
    found: dict[str, list[str]] = {}
    active = ""
    for line in record.splitlines():
        label, value = line[:12].strip(), line[12:].strip()
        if label:
            active = label
        if active and value:
            found.setdefault(active, []).append(value)
    return found


def parse_module(record: str) -> tuple[str, list[str]]:
    data = fields(record)
    entry = data.get("ENTRY", [""])[0].split()[0]
    ids = re.findall(r"R\d{5}", " ".join(data.get("REACTION", [])))
    return entry, sorted(set(ids))


def parse_reaction(record: str) -> dict[str, str]:
    data = fields(record)
    rid = data.get("ENTRY", [""])[0].split()[0]
    equation = " ".join(data.get("EQUATION", []))
    if "<=>" in equation:
        left, right = equation.split("<=>", 1)
    elif "=>" in equation:
        left, right = equation.split("=>", 1)
    else:
        left, right = equation, ""
    compounds = lambda s: ";".join(sorted(set(re.findall(r"C\d{5}", s))))
    return {
        "reference_reaction_id": rid,
        "equation": equation,
        "left_kegg_compounds": compounds(left),
        "right_kegg_compounds": compounds(right),
        "enzyme_ec": ";".join(
            sorted(set(re.findall(r"\d+\.\d+\.\d+\.\d+", " ".join(data.get("ENZYME", [])))))
        ),
    }


def parse_compound(record: str) -> dict[str, str]:
    data = fields(record)
    cid = data.get("ENTRY", [""])[0].split()[0]
    pubchem = []
    for line in data.get("DBLINKS", []):
        if line.startswith("PubChem:"):
            pubchem.extend(re.findall(r"\d+", line.removeprefix("PubChem:")))
    return {"kegg_compound_id": cid, "pubchem_cids": ";".join(sorted(set(pubchem)))}


def pubchem_properties(cids: list[str], log: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    """Retrieve a bounded, public CID batch and retain a raw response hash."""
    if not cids:
        return {}
    url = f"{PUBCHEM}/compound/cid/{','.join(cids)}/property/IsomericSMILES,InChIKey/JSON"
    begun = now()
    try:
        with urllib.request.urlopen(url, timeout=60) as response:  # nosec B310 fixed public endpoint and numeric CIDs
            payload = response.read()
            data = json.loads(payload.decode("utf-8"))
            log.append({"url": url, "accessed_utc": begun, "status": str(response.status), "sha256": hashlib.sha256(payload).hexdigest(), "bytes": str(len(payload))})
    except (urllib.error.URLError, urllib.error.HTTPError, json.JSONDecodeError) as exc:
        log.append({"url": url, "accessed_utc": begun, "status": f"ERROR:{type(exc).__name__}", "sha256": "", "bytes": "0"})
        raise RuntimeError("PubChem property retrieval failed") from exc
    out: dict[str, dict[str, str]] = {}
    for item in data.get("PropertyTable", {}).get("Properties", []):
        cid = str(item.get("CID", ""))
        if cid:
            out[cid] = {"inchikey": str(item.get("InChIKey", "")), "isomeric_smiles": str(item.get("SMILES", ""))}
    return out


def get_payload(client: Kegg, raw: Path, key: str, endpoint: str) -> str:
    raw.mkdir(parents=True, exist_ok=True)
    target = raw / f"{key}.txt"
    if target.exists():
        return target.read_text(encoding="utf-8")
    payload = client.get(endpoint)
    target.write_text(payload, encoding="utf-8")
    return payload


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    raw = OUT / "raw_kegg"
    client = Kegg()
    module_rows, reaction_to_module = [], {}
    all_reactions: set[str] = set()
    for module_id, metadata in MODULES.items():
        payload = get_payload(client, raw / "modules", module_id, f"get/{module_id}")
        found = records(payload)
        if len(found) != 1:
            raise RuntimeError(f"Expected one KEGG record for {module_id}, got {len(found)}")
        entry, reaction_ids = parse_module(found[0])
        if entry != module_id:
            raise RuntimeError(f"Unexpected KEGG module entry {entry} for {module_id}")
        module_rows.append({"reference_module_id": module_id, "pathway_name": metadata["name"], "kingdom_scope": metadata["kingdom_scope"], "module_reaction_count": str(len(reaction_ids)), "module_cyp_step_count_from_prior_audit": metadata["total_cyp_steps"], "source_database": "KEGG", "retrieved_utc": now()})
        for reaction_id in reaction_ids:
            reaction_to_module.setdefault(reaction_id, []).append(module_id)
        all_reactions.update(reaction_ids)

    reaction_rows: list[dict[str, str]] = []
    sorted_ids = sorted(all_reactions)
    for start in range(0, len(sorted_ids), 10):
        batch = sorted_ids[start:start + 10]
        payload = get_payload(client, raw / "reactions", "_".join(batch), "get/" + "+".join(batch))
        for record in records(payload):
            parsed = parse_reaction(record)
            if parsed["reference_reaction_id"] not in reaction_to_module:
                continue
            parsed["reference_module_ids"] = ";".join(sorted(reaction_to_module[parsed["reference_reaction_id"]]))
            reaction_rows.append(parsed)
    if {r["reference_reaction_id"] for r in reaction_rows} != all_reactions:
        raise RuntimeError("KEGG reaction retrieval did not reconcile to the module reaction set")

    # Endpoint structure map from the audited KEGG/PubChem staging cache, then
    # resolve only module compounds absent from that cache (<=100 public calls).
    structures = {r["reference_compound_id"].removeprefix("cpd:"): r for r in read_tsv(STRUCTURES)} if STRUCTURES.exists() else {}
    needed_compounds = sorted({c for r in reaction_rows for c in (r["left_kegg_compounds"] + ";" + r["right_kegg_compounds"]).split(";") if c})
    missing_compounds = [c for c in needed_compounds if c not in structures or not structures[c].get("inchikey")]
    compound_info: dict[str, dict[str, str]] = {}
    for start in range(0, len(missing_compounds), 10):
        batch = missing_compounds[start:start + 10]
        payload = get_payload(client, raw / "compounds", "_".join(batch), "get/" + "+".join(f"cpd:{x}" for x in batch))
        for record in records(payload):
            info = parse_compound(record)
            compound_info[info["kegg_compound_id"]] = info
    pubchem_ids = sorted({cid for info in compound_info.values() for cid in info["pubchem_cids"].split(";") if cid})
    props: dict[str, dict[str, str]] = {}
    for start in range(0, len(pubchem_ids), 250):
        props.update(pubchem_properties(pubchem_ids[start:start + 250], client.log))
    resolution_rows = []
    for compound_id in missing_compounds:
        info = compound_info.get(compound_id, {"pubchem_cids": ""})
        resolved = next((props[cid] for cid in info["pubchem_cids"].split(";") if cid in props and props[cid].get("inchikey")), None)
        if resolved:
            structures[compound_id] = {"inchikey": resolved["inchikey"], "isomeric_smiles": resolved["isomeric_smiles"], "structure_status": "PUBCHEM_RESOLVED_THIS_PILOT"}
            status = "PUBCHEM_RESOLVED"
        else:
            status = "NO_PUBCHEM_STRUCTURE_RETURNED"
        resolution_rows.append({"kegg_compound_id": compound_id, "pubchem_cids": info["pubchem_cids"], "structure_status": status, "inchikey": structures.get(compound_id, {}).get("inchikey", ""), "isomeric_smiles": structures.get(compound_id, {}).get("isomeric_smiles", "")})
    write_tsv(OUT / "02a_MICROBIAL_COMPOUND_RESOLUTION.tsv", resolution_rows, ["kegg_compound_id", "pubchem_cids", "structure_status", "inchikey", "isomeric_smiles"])
    ref_rows = []
    for reaction in reaction_rows:
        all_compounds = sorted(set((reaction["left_kegg_compounds"] + ";" + reaction["right_kegg_compounds"]).split(";")) - {""})
        missing = [c for c in all_compounds if c not in structures or not structures[c].get("inchikey")]
        ref_rows.append({**reaction, "endpoint_structure_status": "COMPLETE_FROM_EXISTING_KEGG_PUBCHEM_CACHE" if not missing else "INCOMPLETE_NEEDS_IDENTIFIER_RESOLUTION", "unresolved_kegg_compounds": ";".join(missing)})
    write_tsv(OUT / "01_MICROBIAL_REFERENCE_MODULES.tsv", module_rows, list(module_rows[0]))
    write_tsv(OUT / "02_MICROBIAL_REFERENCE_REACTIONS.tsv", ref_rows, ["reference_module_ids", "reference_reaction_id", "equation", "left_kegg_compounds", "right_kegg_compounds", "enzyme_ec", "endpoint_structure_status", "unresolved_kegg_compounds"])

    # Frozen PCYPCatDB event rows, deduplicated by event ID. Excluded and isolated
    # records remain visible but cannot count as positive coverage.
    tiers = {r["Linked_Event_ID"]: r["GOLD_FIVE_TIER"] for r in read_tsv(TIERS)}
    event_rows: dict[str, dict[str, str]] = {}
    for row in read_tsv(MASTER):
        ids = [x.strip() for x in row.get("Linked_Event_IDs", "").split(";") if x.strip()]
        if len(ids) != 1 or ids[0] in event_rows:
            continue
        event_id = ids[0]
        event_rows[event_id] = {"event_id": event_id, "grade": tiers.get(event_id, "UNMAPPED"), "source_organism": row.get("Source_Organism", ""), "enzyme": row.get("Enzyme_Standard_Name", ""), "substrate_name": row.get("Substrate_Name", ""), "product_name": row.get("Product_Name", ""), "substrate_inchikey": row.get("Substrate_InChIKey", ""), "product_inchikey": row.get("Product_InChIKey", "")}

    # Reaction endpoints often contain several cofactors. An event is M1-unoriented
    # only if its exact endpoint identifiers occur on opposite sides of a single
    # KEGG equation. M2 is a separately retained connectivity-only review
    # candidate. Neither implies a curated biological direction.
    mapping_rows = []
    for ref in ref_rows:
        if ref["endpoint_structure_status"] != "COMPLETE_FROM_EXISTING_KEGG_PUBCHEM_CACHE":
            continue
        left_keys = {structures[c]["inchikey"] for c in ref["left_kegg_compounds"].split(";") if c in structures and structures[c].get("inchikey")}
        right_keys = {structures[c]["inchikey"] for c in ref["right_kegg_compounds"].split(";") if c in structures and structures[c].get("inchikey")}
        left_conn = {key.split("-", 1)[0] for key in left_keys}
        right_conn = {key.split("-", 1)[0] for key in right_keys}
        for event in event_rows.values():
            sk, pk = event["substrate_inchikey"], event["product_inchikey"]
            if not sk or not pk:
                continue
            forward = sk in left_keys and pk in right_keys
            reverse = sk in right_keys and pk in left_keys
            conn_forward = sk.split("-", 1)[0] in left_conn and pk.split("-", 1)[0] in right_conn
            conn_reverse = sk.split("-", 1)[0] in right_conn and pk.split("-", 1)[0] in left_conn
            if forward or reverse or conn_forward or conn_reverse:
                is_m1 = forward or reverse
                mapping_rows.append({**event, "reference_module_ids": ref["reference_module_ids"], "reference_reaction_id": ref["reference_reaction_id"], "match_orientation": "KEGG_EQUATION_FORWARD" if (forward or (not reverse and conn_forward)) else "KEGG_EQUATION_REVERSE", "mapping_status": "M1_UNORIENTED_ENDPOINT_PAIR" if is_m1 else "M2_CONNECTIVITY_ONLY_REVIEW_CANDIDATE", "coverage_eligible": "Y" if is_m1 and event["grade"] in {"GOLD", "SILVER", "BRONZE"} else "N", "limitation": "KEGG equation reversibility; pathway direction and microbial taxon identity not yet curated" if is_m1 else "Connectivity-only match; stereochemistry/protonation must be curator-reviewed and is not coverage"})
    write_tsv(OUT / "03_FROZEN_EVENT_M1_M2_MAPPINGS.tsv", mapping_rows, ["event_id", "grade", "source_organism", "enzyme", "substrate_name", "product_name", "substrate_inchikey", "product_inchikey", "reference_module_ids", "reference_reaction_id", "match_orientation", "mapping_status", "coverage_eligible", "limitation"])

    eligible = [r for r in mapping_rows if r["coverage_eligible"] == "Y"]
    by_module = {}
    for module in module_rows:
        module_id = module["reference_module_id"]
        steps = {r["reference_reaction_id"] for r in eligible if module_id in r["reference_module_ids"].split(";")}
        all_steps = {r["reference_reaction_id"] for r in ref_rows if module_id in r["reference_module_ids"].split(";")}
        m2_steps = {r["reference_reaction_id"] for r in mapping_rows if r["mapping_status"] == "M2_CONNECTIVITY_ONLY_REVIEW_CANDIDATE" and module_id in r["reference_module_ids"].split(";")}
        by_module[module_id] = {"reference_module_id": module_id, "pathway_name": module["pathway_name"], "reference_reactions": str(len(all_steps)), "m1_unoriented_mapped_reactions": str(len(steps)), "m2_connectivity_only_candidates": str(len(m2_steps)), "feasibility_mapping_fraction": f"{len(steps)/len(all_steps):.4f}" if all_steps else "NA", "interpretation": "Feasibility only; not a plant-PCYPCatDB coverage statistic"}
    coverage_rows = list(by_module.values())
    write_tsv(OUT / "04_MICROBIAL_PILOT_SUMMARY.tsv", coverage_rows, list(coverage_rows[0]))
    write_tsv(OUT / "REQUEST_LOG.tsv", client.log, ["url", "accessed_utc", "status", "sha256", "bytes"])
    (OUT / "SUMMARY.json").write_text(json.dumps({"created_utc": now(), "frozen_master_sha256": hashlib.sha256(MASTER.read_bytes()).hexdigest(), "source": "KEGG REST public module/reaction records; local KEGG-PubChem structure cache", "modules": len(module_rows), "reference_reactions": len(ref_rows), "reference_reactions_with_complete_endpoint_structures": sum(r["endpoint_structure_status"].startswith("COMPLETE") for r in ref_rows), "m1_unoriented_mappings": sum(r["mapping_status"] == "M1_UNORIENTED_ENDPOINT_PAIR" for r in mapping_rows), "m2_connectivity_only_candidates": sum(r["mapping_status"] == "M2_CONNECTIVITY_ONLY_REVIEW_CANDIDATE" for r in mapping_rows), "eligible_positive_m1_mappings": len(eligible), "guardrail": "This microbial pilot is not part of PCYPCatDB plant coverage and does not modify frozen data."}, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (OUT / "README.md").write_text("# Microbial KEGG coverage feasibility pilot\n\nThis is a read-only feasibility analysis of fungal KEGG modules M00893 and M00937. It does **not** report plant PCYPCatDB coverage and does not modify any frozen artifact. M1 here is endpoint-only and unoriented because KEGG reaction equations are generally reversible; an actual pathway direction and source-taxon judgement must be curated before any biological coverage statistic is reported.\n", encoding="utf-8")
    print(json.dumps({"modules": len(module_rows), "reference_reactions": len(ref_rows), "mappings": len(mapping_rows), "eligible": len(eligible)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
