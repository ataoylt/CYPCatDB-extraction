#!/usr/bin/env python3
"""Freeze read-only inputs for Methods 2.4/2.5 analyses.

This script never updates PCYPCatDB.  It separates source/evidence eligibility,
chemical eligibility, and sequence identity so downstream analyses cannot silently
turn missing evidence into a positive record.
"""
from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

from common import active_database, clean_sequence, file_sha256, readonly_connection, write_json, write_tsv


def truthy(value: object) -> bool:
    return str(value or "").strip().upper() in {"Y", "YES", "TRUE", "1", "VERIFIED"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--grades", default="A", help="Comma-separated evidence grades; strict default=A")
    ap.add_argument("--include-functional-support", action="store_true")
    ap.add_argument("--structure-dir", type=Path, help="Optional directory containing PDB/mmCIF files named by accession or enzyme_id")
    args = ap.parse_args()
    out = args.out.resolve(); out.mkdir(parents=True, exist_ok=True)
    grades = {x.strip() for x in args.grades.split(",") if x.strip()}
    if args.include_functional_support:
        grades.add("B")

    db, pointer = active_database()
    con = readonly_connection(db)
    integrity = con.execute("pragma integrity_check").fetchone()[0]
    fk = len(con.execute("pragma foreign_key_check").fetchall())
    if integrity != "ok" or fk:
        raise RuntimeError(f"database validation failed: integrity={integrity}, fk={fk}")

    events = [dict(r) for r in con.execute("""
      SELECT e.*,a.evidence_grade,a.review_state,a.positive_disposition,a.dispute,
             t.accepted_name,t.plant_status,t.taxid,t.species_taxid,
             r.frozen_cyp_name,r.reference_member,r.organism AS reference_organism,
             r.sequence_accession,r.sequence_grade,r.aa_length,r.sequence_sha256,
             r.protein_sequence,r.exact_expression_construct_verified
      FROM event_with_source_correction e
      LEFT JOIN event_assessment a USING(event_id)
      LEFT JOIN source_taxonomy_current t USING(event_id)
      LEFT JOIN formal_reference_sequence r USING(enzyme_id)
      ORDER BY e.event_id
    """)]
    con.close()

    event_rows, seq_by_sha, fasta = [], {}, []
    for r in events:
        evidence_ok = (r.get("evidence_grade") in grades and r.get("dispute") == "N" and
                       r.get("positive_disposition") in {"VERIFIED_CORE", "FUNCTIONAL_SUPPORT"})
        dual_structure = bool((r.get("substrate_smiles") or "").strip() and
                              (r.get("product_smiles") or "").strip() and
                              r.get("structure_released") == "Y")
        seq = clean_sequence(r.get("protein_sequence"))
        sequence_ok = bool(seq and r.get("sequence_sha256"))
        kingdom = "PLANT" if r.get("plant_status") == "PLANT" else "MICROBIAL_OR_OTHER"
        reason = []
        if not evidence_ok: reason.append("EVIDENCE_GATE")
        if not dual_structure: reason.append("CHEMICAL_STRUCTURE_GATE")
        if not sequence_ok: reason.append("SEQUENCE_GATE")
        event_rows.append({
            "event_id": r["event_id"], "enzyme_id": r.get("enzyme_id"),
            "enzyme_name": r.get("reported_enzyme") or r.get("frozen_cyp_name"),
            "source_organism": r.get("accepted_name") or r.get("source_organism"),
            "kingdom_group": kingdom, "substrate_name": r.get("substrate_name"),
            "product_name": r.get("product_name"), "substrate_smiles": r.get("substrate_smiles"),
            "product_smiles": r.get("product_smiles"), "reaction_type": r.get("reaction_type"),
            "assay_system": r.get("assay_system"), "evidence_grade": r.get("evidence_grade"),
            "positive_disposition": r.get("positive_disposition"), "dispute": r.get("dispute"),
            "structure_released": r.get("structure_released"), "sequence_accession": r.get("sequence_accession"),
            "sequence_sha256": r.get("sequence_sha256"), "sequence_grade": r.get("sequence_grade"),
            "exact_construct_verified": r.get("exact_expression_construct_verified"),
            "evidence_eligible": "Y" if evidence_ok else "N",
            "chemical_eligible": "Y" if evidence_ok and dual_structure else "N",
            "sequence_eligible": "Y" if evidence_ok and sequence_ok else "N",
            "joint_eligible": "Y" if evidence_ok and dual_structure and sequence_ok else "N",
            "exclusion_reasons": ";".join(reason),
        })
        if sequence_ok and r["sequence_sha256"] not in seq_by_sha:
            sid = r["sequence_sha256"]
            seq_by_sha[sid] = {
                "sequence_id": sid, "enzyme_id": r.get("enzyme_id"),
                "enzyme_name": r.get("frozen_cyp_name") or r.get("reported_enzyme"),
                "organism": r.get("reference_organism") or r.get("accepted_name"),
                "accession": r.get("sequence_accession"), "sequence_grade": r.get("sequence_grade"),
                "exact_construct_verified": r.get("exact_expression_construct_verified"),
                "length": len(seq), "protein_sequence": seq,
            }

    write_tsv(out / "events.tsv", event_rows)
    write_tsv(out / "sequences.tsv", list(seq_by_sha.values()))
    with (out / "sequences.faa").open("w", encoding="utf-8") as fh:
        for x in seq_by_sha.values():
            label = re.sub(r"[^A-Za-z0-9_.|:-]+", "_", f"{x['sequence_id']}|{x['enzyme_id']}|{x['accession'] or 'NA'}")
            fh.write(f">{label}\n{x['protein_sequence']}\n")

    structures = []
    if args.structure_dir:
        for p in sorted(args.structure_dir.rglob("*")):
            if p.suffix.lower() not in {".pdb", ".cif", ".mmcif"}: continue
            key = p.stem.replace("AF-", "").split("-F1")[0]
            match = next((x for x in seq_by_sha.values() if key in {x["accession"], x["enzyme_id"]}), None)
            structures.append({"structure_id": p.stem, "path": str(p.resolve()),
                               "file_sha256": file_sha256(p), "sequence_id": match["sequence_id"] if match else "",
                               "enzyme_id": match["enzyme_id"] if match else "", "accession": match["accession"] if match else "",
                               "mapping_status": "EXACT_FILENAME_ACCESSION_OR_ENZYME" if match else "UNMAPPED_HOLD"})
    write_tsv(out / "structures.tsv", structures,
              ["structure_id","path","file_sha256","sequence_id","enzyme_id","accession","mapping_status"])

    # Deliberately blank curator-controlled map. Rule suggestions are generated downstream but never auto-admitted.
    map_path = out / "pathway_event_map.tsv"
    if not map_path.exists():
        with map_path.open("w", encoding="utf-8", newline="") as fh:
            csv.writer(fh, delimiter="\t").writerow(["event_id","pathway_id","step_id","mapping_status","evidence_note"])
    summary = {
        "database": str(db), "database_sha256": pointer["sha256"], "integrity_check": integrity,
        "foreign_key_violations": fk, "grades_allowed": sorted(grades), "events_total": len(event_rows),
        "evidence_eligible": sum(x["evidence_eligible"] == "Y" for x in event_rows),
        "chemical_eligible": sum(x["chemical_eligible"] == "Y" for x in event_rows),
        "sequence_eligible": sum(x["sequence_eligible"] == "Y" for x in event_rows),
        "joint_eligible": sum(x["joint_eligible"] == "Y" for x in event_rows),
        "unique_reference_sequences": len(seq_by_sha), "mapped_structures": sum(x["mapping_status"].startswith("EXACT") for x in structures),
        "write_policy": "READ_ONLY_DATABASE; analysis outputs only",
    }
    write_json(out / "prepare_summary.json", summary)
    print(summary)


if __name__ == "__main__": main()

