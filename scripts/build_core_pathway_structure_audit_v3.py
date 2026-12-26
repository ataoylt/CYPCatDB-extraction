#!/usr/bin/env python3
"""Build a read-only, auditable PubChem structure ledger for V3 core paths.

This program never edits the frozen master table or a reference-edge decision.
It records what PubChem returned for the targeted names and, when a name occurs
in a mapped frozen reference edge, compares connectivity to that frozen SMILES.
An identity remains SOURCE_PENDING until the edge-specific primary source has
also been reviewed; PubChem alone is not an acceptance decision.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path

from rdkit import Chem


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/core_biosynthetic_pathway_panel_v3_20261203"
LOOKUP = OUT / "chemical_lookup"
EDGES = OUT / "CORE_REFERENCE_EDGE_LEDGER.tsv"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
ACCESS_DATE = "2026-12-03"

# Each query derives from an already source-linked V3 edge or final product.
# ``reference_name`` is a lookup name, not a claim that a registry name proves
# the identity/stereochemistry in the underlying paper.
QUERY_NAMES = {
    "amorpha_4_11_diene": "amorpha-4,11-diene",
    "artemisinic_alcohol": "artemisinic alcohol",
    "artemisinic_aldehyde": "artemisinic aldehyde",
    "dihydroartemisinic_acid": "dihydroartemisinic acid",
    "artemisinin": "artemisinin",
    "beta_amyrin": "beta-amyrin",
    "11_oxo_beta_amyrin": "11-oxo-beta-amyrin",
    "glycyrrhetinic_acid": "glycyrrhetinic acid",
    "glycyrrhizin": "glycyrrhizin",
    "pinoresinol": "(+)-pinoresinol",
    "piperitol": "(+)-piperitol",
    "sesamin": "(+)-sesamin",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def connectivity(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    return Chem.MolToSmiles(mol, isomericSmiles=False, canonical=True)


def main() -> None:
    edges = read_tsv(EDGES)
    master_by_event = {
        row["Linked_Event_IDs"]: row
        for row in read_tsv(MASTER)
        if row.get("Linked_Event_IDs")
    }
    name_to_frozen: dict[str, list[dict[str, str]]] = {}
    for edge in edges:
        event_id = edge.get("frozen_event_id", "")
        if not event_id or event_id not in master_by_event:
            continue
        row = master_by_event[event_id]
        for side, name_key, smile_key in (
            ("SUBSTRATE", "Substrate_Name", "Substrate_SMILES"),
            ("PRODUCT", "Product_Name", "Product_SMILES"),
        ):
            name = edge["substrate"] if side == "SUBSTRATE" else edge["product"]
            name_to_frozen.setdefault(name.lower(), []).append(
                {"event_id": event_id, "side": side, "smiles": row[name_key.replace("Name", "SMILES")]}
            )

    results: list[dict[str, str]] = []
    for stem, reference_name in QUERY_NAMES.items():
        raw_path = LOOKUP / f"{stem}_pubchem.json"
        raw = json.loads(raw_path.read_text(encoding="utf-8"))
        props = raw.get("PropertyTable", {}).get("Properties", [])
        if len(props) != 1:
            raise ValueError(f"{raw_path.name}: expected exactly one PubChem property record")
        record = props[0]
        pubchem_smiles = record.get("SMILES", "")
        pubchem_key = connectivity(pubchem_smiles)
        frozen_matches = name_to_frozen.get(reference_name.lower(), [])
        comparison = "NO_MAPPED_FROZEN_EDGE"
        match_details = ""
        if frozen_matches:
            comparisons = []
            for item in frozen_matches:
                frozen_key = connectivity(item["smiles"])
                verdict = "CONNECTIVITY_MATCH" if frozen_key and frozen_key == pubchem_key else "CONNECTIVITY_DIFFERENT"
                comparisons.append(f"{item['event_id']}:{item['side']}:{verdict}")
            comparison = "ALL_MAPPED_CONNECTIVITY_MATCH" if all(x.endswith("CONNECTIVITY_MATCH") for x in comparisons) else "MAPPED_CONNECTIVITY_REVIEW"
            match_details = "; ".join(comparisons)
        results.append(
            {
                "Reference_Name": reference_name,
                "PubChem_CID": str(record.get("CID", "")),
                "PubChem_Isomeric_SMILES": pubchem_smiles,
                "PubChem_InChIKey": record.get("InChIKey", ""),
                "PubChem_Connectivity_SMILES": pubchem_key,
                "Raw_Response_File": str(raw_path.relative_to(ROOT)),
                "Raw_Response_SHA256": sha256(raw_path),
                "Endpoint": "PUG-REST/name/property/IsomericSMILES,InChIKey",
                "Retrieved_On": ACCESS_DATE,
                "Frozen_Event_Connectivity_Comparison": comparison,
                "Mapped_Event_Comparison_Detail": match_details,
                "Identity_Status": "SOURCE_PENDING_NOT_AN_ACCEPTANCE_DECISION",
                "Restriction": "Registry retrieval is supporting structure provenance only; source-specific stereochemistry and reaction identity still require edge-level evidence review.",
            }
        )

    write_tsv(LOOKUP / "PUBCHEM_NODE_STRUCTURES.tsv", results)
    contract = {
        "purpose": "Targeted lookup of named nodes already occurring in the V3 core reference layer.",
        "access_date": ACCESS_DATE,
        "source": "PubChem PUG-REST",
        "endpoint_pattern": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/IsomericSMILES,InChIKey/JSON",
        "queried_nodes": len(results),
        "frozen_master_sha256": sha256(MASTER),
        "acceptance_rule": "No registry lookup alone changes edge acceptance, evidence grade, or a frozen record.",
        "crosscheck_rule": "Connectivity is compared to mapped frozen Event SMILES where available; stereochemistry remains source-pending.",
    }
    (LOOKUP / "RETRIEVAL_CONTRACT.json").write_text(json.dumps(contract, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    summary = {
        "queried_nodes": len(results),
        "mapped_connectivity_all_match": sum(r["Frozen_Event_Connectivity_Comparison"] == "ALL_MAPPED_CONNECTIVITY_MATCH" for r in results),
        "mapped_connectivity_review": sum(r["Frozen_Event_Connectivity_Comparison"] == "MAPPED_CONNECTIVITY_REVIEW" for r in results),
        "no_mapped_frozen_edge": sum(r["Frozen_Event_Connectivity_Comparison"] == "NO_MAPPED_FROZEN_EDGE" for r in results),
        "master_sha256": sha256(MASTER),
    }
    (LOOKUP / "SUMMARY.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
