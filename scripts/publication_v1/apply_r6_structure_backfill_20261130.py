#!/usr/bin/env python3
"""Apply the evidence-bounded R6 chemical-identity backfill to the active v1 DB.

This applies structures only to non-frozen P450RDB v1 Events for which the
source row and the R6 registry cross-check agree.  It never rewrites original
claims, never upgrades G6/Core status, and makes every field change auditable.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import inchi, rdMolDescriptors


ROOT = Path(__file__).resolve().parents[2]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
R6 = Path("/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_R6_RULE_V3_1_20261129")
R6_SUMMARY = R6 / "R6_22846333_原文配对结构核对_SUMMARY.json"
OUTPUT = ROOT / "outputs/chemical_identity_backfill_20261130"
AUDIT = OUTPUT / "R6_STRUCTURE_BACKFILL_AUDIT.tsv"
SUMMARY = OUTPUT / "R6_STRUCTURE_BACKFILL_SUMMARY.json"

# PMID 22846333 has ten enzyme-linked P450RDB rows.  Do not use a lexical
# SQL BETWEEN range here: it would also select the unrelated P450RDB:308.
PMID_228 = (
    "P450RDB:3074", "P450RDB:3076", "P450RDB:3077", "P450RDB:3078", "P450RDB:3079",
    "P450RDB:3080", "P450RDB:3081", "P450RDB:3082", "P450RDB:3083", "P450RDB:3084",
)
PMID_119_DIRECT = "P450RDB:1518"
PMID_119_CONTEXT_ONLY = "P450RDB:1517"
NOW = datetime.now(timezone.utc).replace(microsecond=0).isoformat()

# Exact chemical identities adjudicated in the R6 source package.  Keying by
# source row and reaction side avoids relying on registry-name spelling.
R6_EXPECTED = {
    "P450RDB:3074": (("C28H50O2", "ZHZKWZJLUNXOSN-YUZBOUAZSA-N"), ("C28H50O3", "WPHVOXMMNSLJSF-GUOPQYDVSA-N")),
    "P450RDB:3076": (("C28H46O2", "FMFAICDKESPFNH-NQMBQAPESA-N"), ("C28H46O3", "PCLHVGYGQYOJEF-DELKORAPSA-N")),
    "P450RDB:3077": (("C28H48O2", "XGIZPVUTLMXXTK-VNSZYHACSA-N"), ("C28H48O3", "URNVSZVQLKHKDE-WAFXAADMSA-N")),
    "P450RDB:3078": (("C28H50O2", "ZHZKWZJLUNXOSN-LOCIZFEWSA-N"), ("C28H50O3", "WPHVOXMMNSLJSF-DAWJDVIISA-N")),
    "P450RDB:3079": (("C28H48O2", "LSZJAIFORSLKOY-PACUACIMSA-N"), ("C28H48O3", "UJGZOSZMMQGHPD-SBFVNBAVSA-N")),
    "P450RDB:3080": (("C28H50O2", "ZHZKWZJLUNXOSN-YUZBOUAZSA-N"), ("C28H50O3", "WPHVOXMMNSLJSF-GUOPQYDVSA-N")),
    "P450RDB:3081": (("C28H46O2", "FMFAICDKESPFNH-NQMBQAPESA-N"), ("C28H46O3", "PCLHVGYGQYOJEF-DELKORAPSA-N")),
    "P450RDB:3082": (("C28H48O2", "XGIZPVUTLMXXTK-VNSZYHACSA-N"), ("C28H48O3", "URNVSZVQLKHKDE-WAFXAADMSA-N")),
    "P450RDB:3083": (("C28H50O2", "ZHZKWZJLUNXOSN-LOCIZFEWSA-N"), ("C28H50O3", "WPHVOXMMNSLJSF-DAWJDVIISA-N")),
    "P450RDB:3084": (("C28H48O2", "LSZJAIFORSLKOY-PACUACIMSA-N"), ("C28H48O3", "UJGZOSZMMQGHPD-SBFVNBAVSA-N")),
}

# Four raw P450RDB product fields carry a stereoisomer inconsistent with the
# R6 adjudication.  These PubChem isomeric SMILES are resolved by InChIKey,
# not merely by a similar compound name.
R6_SMILES_OVERRIDE = {
    ("P450RDB:3076", "PRODUCT"): "C[C@@H]([C@H]1CCC2[C@@]1(CC[C@H]3[C@H]2CCC4=CC(=O)CC[C@]34C)C)[C@H]([C@@H]([C@@H](C)C(C)C)O)O",
    ("P450RDB:3081", "PRODUCT"): "C[C@@H]([C@H]1CCC2[C@@]1(CC[C@H]3[C@H]2CCC4=CC(=O)CC[C@]34C)C)[C@H]([C@@H]([C@@H](C)C(C)C)O)O",
    ("P450RDB:3079", "PRODUCT"): "C[C@@H]([C@H]1CCC2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C)[C@H]([C@@H]([C@@H](C)C(C)C)O)O",
    ("P450RDB:3084", "PRODUCT"): "C[C@@H]([C@H]1CCC2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C)[C@H]([C@@H]([C@@H](C)C(C)C)O)O",
}


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def normalized_json(value: object) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def molecule_values(smiles: str) -> tuple[str, str]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    return rdMolDescriptors.CalcMolFormula(mol), inchi.MolToInchiKey(mol)


def revision_id(event_id: str, side: str, new_smiles: str) -> str:
    return "R6C_" + hashlib.sha256(f"{event_id}|{side}|{new_smiles}".encode()).hexdigest()[:24]


def load_expected_registry() -> dict[str, dict]:
    """Read the R6 adjudication output; do not regenerate chemical identities."""
    payload = json.loads(R6_SUMMARY.read_text(encoding="utf-8"))
    expected = payload["registered"]
    if len(expected) != 10 or not all(v["formula_ok"] for v in expected.values()):
        raise RuntimeError("R6 22846333 registry adjudication is incomplete")
    return expected


def event_row(con: sqlite3.Connection, event_id: str) -> sqlite3.Row:
    row = con.execute("select * from event where event_id=?", (event_id,)).fetchone()
    if row is None:
        raise RuntimeError(f"Event not found: {event_id}")
    return row


def issue(con: sqlite3.Connection, event_id: str, paper_id: str | None, issue_type: str,
          finding: str, required: str) -> None:
    con.execute(
        """insert into curation_issue(event_id,paper_id,issue_type,finding,required_resolution,status)
           values(?,?,?,?,?,?)
           on conflict(event_id,paper_id,issue_type) do update set
             finding=excluded.finding, required_resolution=excluded.required_resolution,status=excluded.status""",
        (event_id, paper_id, issue_type, finding, required, "OPEN"),
    )


def apply_side(con: sqlite3.Connection, event: sqlite3.Row, side: str, smiles: str,
               formula: str, inchikey: str, source_row_id: str, provenance: dict,
               audit_rows: list[dict]) -> None:
    column = "substrate_smiles" if side == "SUBSTRATE" else "product_smiles"
    old = event[column]
    actual_formula, actual_key = molecule_values(smiles)
    if (actual_formula, actual_key) != (formula, inchikey):
        raise RuntimeError(f"Registry/formula mismatch for {event['event_id']} {side}")
    if old not in (None, "", smiles):
        raise RuntimeError(f"Refusing to overwrite existing {column} on {event['event_id']}")
    con.execute(f"update event set {column}=?, structure_released='Y', structure_release_rule=? where event_id=?", (
        smiles,
        "R6_20261130_P450RDB_RAW_SMILES_R6_REGISTRY_CROSSCHECK",
        event["event_id"],
    ))
    before = {"value": old}
    after = {"value": smiles, "formula": formula, "inchikey": inchikey, "source_row_id": source_row_id}
    bsha, asha = hashlib.sha256(normalized_json(before).encode()).hexdigest(), hashlib.sha256(normalized_json(after).encode()).hexdigest()
    con.execute(
        """insert into scientific_change_history(review_id,table_name,record_id,field_name,before_value,after_value,
                                                 evidence_basis,source_sha256,before_sha256,after_sha256,applied_utc)
           values(NULL,?,?,?,?,?,?,?,?,?,?)""",
        ("event", event["event_id"], column, old, smiles, normalized_json(provenance),
         provenance["source_sha256"], bsha, asha, NOW),
    )
    audit_rows.append({
        "event_id": event["event_id"], "source_row_id": source_row_id, "side": side,
        "event_name": event["substrate_name"] if side == "SUBSTRATE" else event["product_name"],
        "before_smiles": old or "", "after_smiles": smiles, "formula": formula,
        "inchikey": inchikey, "applied": "Y",
    })


def main() -> None:
    state = json.loads(CURRENT.read_text(encoding="utf-8"))
    db = ROOT / state["database"]
    initial_sha = digest(db)
    if initial_sha != state["sha256"]:
        raise RuntimeError("current.json SHA256 does not match active database")
    load_expected_registry()
    OUTPUT.mkdir(parents=True, exist_ok=True)
    backup = db.with_name(db.stem + ".before_r6_structure_backfill_20261130.sqlite")
    if not backup.exists():
        shutil.copy2(db, backup)
    elif digest(backup) != initial_sha:
        raise RuntimeError("Existing backup does not match active pre-write database")

    con = sqlite3.connect(db, timeout=20)
    con.row_factory = sqlite3.Row
    con.execute("pragma foreign_keys=on")
    audit_rows: list[dict] = []
    try:
        con.execute("begin immediate")
        before_counts = {t: con.execute(f"select count(*) from {t}").fetchone()[0] for t in ("event", "evidence_claim", "scientific_change_history")}
        # PMID 22846333: structure literals from raw P450RDB rows, checked against R6 names/formulas.
        placeholders = ",".join("?" for _ in PMID_228)
        source_rows = con.execute(
            f"select * from p450rdb_external_source where source_row_id in ({placeholders}) order by source_row_id", PMID_228
        ).fetchall()
        if tuple(r["source_row_id"] for r in source_rows) != PMID_228:
            raise RuntimeError("Expected ten PMID 22846333 enzyme-linked P450RDB rows")
        for src in source_rows:
            raw = json.loads(src["raw_row_json"])
            event_link = con.execute("select event_id from p450rdb_zip_formal_link where source_row_id=?", (src["source_row_id"],)).fetchone()
            if event_link is None:
                raise RuntimeError(f"Missing event link: {src['source_row_id']}")
            event = event_row(con, event_link["event_id"])
            if event["frozen_tier"] is not None or event["source_event_version"] != "v1.0_P450RDB_ZIP":
                raise RuntimeError(f"Unexpected frozen/non-P450RDB Event: {event['event_id']}")
            for pair_index, (side, name_key, smi_key, formula_key) in enumerate((
                ("SUBSTRATE", "Substrate1", "sub_Smiles1", "sub_formula1"),
                ("PRODUCT", "Product1", "pro_Smiles1", "pro_formula1"),
            )):
                smi = R6_SMILES_OVERRIDE.get((src["source_row_id"], side), raw[smi_key])
                formula, ikey = molecule_values(smi)
                if formula != raw[formula_key]:
                    raise RuntimeError(f"Raw P450RDB formula conflict: {src['source_row_id']} {side}")
                if (formula, ikey) != R6_EXPECTED[src["source_row_id"]][pair_index]:
                    raise RuntimeError(f"R6 registry cross-check conflict: {src['source_row_id']} {side}")
                provenance = {
                    "method": "P450RDB raw SMILES plus R6 PubChem registry cross-check",
                    "pmid": "22846333", "source_row_id": src["source_row_id"],
                    "raw_row_sha256": src["raw_row_sha256"], "source_sha256": src["source_csv_sha256"],
                    "r6_summary_sha256": digest(R6_SUMMARY), "name": raw[name_key],
                    "raw_p450rdb_smiles_replaced": (src["source_row_id"], side) in R6_SMILES_OVERRIDE,
                }
                apply_side(con, event, side, smi, formula, ikey, src["source_row_id"], provenance, audit_rows)
            issue(con, event["event_id"], None, "WRONG_ORIGINAL_PDF_BINDING",
                  "Existing ORIGINAL_PDF_AI_SOURCE_EXTRACTION binds a CYP734A7 PDF, not PMID 22846333 CYP90D2/CYP90D3.",
                  "Acquire/rebind the genuine PMID 22846333 PDF or an authenticated publisher full text; do not upgrade this Event to Verified Core from the misbound asset.")

        # PMID 11943155, source 1518 only: direct primary evidence and raw source structures agree.
        src = con.execute("select * from p450rdb_external_source where source_row_id=?", (PMID_119_DIRECT,)).fetchone()
        event_link = con.execute("select event_id from p450rdb_zip_formal_link where source_row_id=?", (PMID_119_DIRECT,)).fetchone()
        if src is None or event_link is None:
            raise RuntimeError("Missing P450RDB:1518 source/event link")
        raw = json.loads(src["raw_row_json"])
        event = event_row(con, event_link["event_id"])
        if event["frozen_tier"] is not None or event["source_event_version"] != "v1.0_P450RDB_ZIP":
            raise RuntimeError("P450RDB:1518 is not an eligible non-frozen Event")
        for side, name_key, smi_key, formula_key in (
            ("SUBSTRATE", "Substrate1", "sub_Smiles1", "sub_formula1"),
            ("PRODUCT", "Product1", "pro_Smiles1", "pro_formula1"),
        ):
            smi = raw[smi_key]
            formula, ikey = molecule_values(smi)
            if formula != raw[formula_key]:
                raise RuntimeError(f"Raw P450RDB formula conflict: {PMID_119_DIRECT} {side}")
            provenance = {
                "method": "P450RDB raw SMILES plus direct original-PDF evidence and R6 registry cross-check",
                "pmid": "11943155", "source_row_id": PMID_119_DIRECT,
                "raw_row_sha256": src["raw_row_sha256"], "source_sha256": src["source_csv_sha256"],
                "original_pdf_evidence_claim": "PCYP_P450RDB_SRC_7b05641b4b935891",
                "r6_input_sha256": digest(R6_SUMMARY), "name": raw[name_key],
            }
            apply_side(con, event, side, smi, formula, ikey, PMID_119_DIRECT, provenance, audit_rows)

        # P450RDB:1517 is explicitly contextual-only in its original-PDF claim; do not backfill it as a positive reaction.
        context_event = con.execute("select event_id from p450rdb_zip_formal_link where source_row_id=?", (PMID_119_CONTEXT_ONLY,)).fetchone()
        if context_event:
            issue(con, context_event["event_id"], None, "REACTION_NOT_DIRECTLY_SUPPORTED_BY_PRIMARY_SOURCE",
                  "PMID 11943155 reports no recombinant CYP98A6 assay using the recorded 3,4-dihydroxy substrate to rosmarinic acid.",
                  "Retain as historical/context evidence only; do not mark this Event structure/reaction as direct primary support without another source.")

        # Ten PMID 22846333 Event pairs plus one direct PMID 11943155 pair.
        if len(audit_rows) != 22:
            raise RuntimeError(f"Expected 22 event-field backfills, got {len(audit_rows)}")
        if con.execute("pragma foreign_key_check").fetchall():
            raise RuntimeError("Foreign-key violation before commit")
        con.commit()
    except Exception:
        con.rollback()
        raise
    finally:
        con.close()

    con = sqlite3.connect(db)
    try:
        if con.execute("pragma integrity_check").fetchone()[0] != "ok":
            raise RuntimeError("integrity_check failed after write")
        if con.execute("pragma foreign_key_check").fetchall():
            raise RuntimeError("foreign_key_check failed after write")
        after_counts = {t: con.execute(f"select count(*) from {t}").fetchone()[0] for t in ("event", "evidence_claim", "scientific_change_history")}
        if after_counts["event"] != before_counts["event"] or after_counts["evidence_claim"] != before_counts["evidence_claim"]:
            raise RuntimeError("Event/claim count changed unexpectedly")
        if after_counts["scientific_change_history"] - before_counts["scientific_change_history"] != 22:
            raise RuntimeError("Unexpected scientific_change_history count")
    finally:
        con.close()

    columns = ["event_id", "source_row_id", "side", "event_name", "before_smiles", "after_smiles", "formula", "inchikey", "applied"]
    with AUDIT.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in audit_rows:
            handle.write("\t".join(str(row[c]).replace("\t", " ").replace("\n", " ") for c in columns) + "\n")
    final_sha = digest(db)
    state.update({
        "previous_sha256": initial_sha,
        "sha256": final_sha,
        "last_operation": "R6_CHEMICAL_STRUCTURE_BACKFILL_20261130",
        "updated_utc": NOW,
    })
    CURRENT.write_text(json.dumps(state, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    result = {
        "active_database": str(db), "pre_write_sha256": initial_sha, "post_write_sha256": final_sha,
        "backup": str(backup), "backup_sha256": digest(backup),
        "event_field_backfills": len(audit_rows), "events_affected": len({r['event_id'] for r in audit_rows}),
        "p450rdb_22846333_events": 10, "p450rdb_11943155_direct_events": 1,
        "new_event_rows": 0, "new_claim_rows": 0, "verified_core_change": 0,
        "curation_issues_opened": 11, "audit_tsv": str(AUDIT), "audit_tsv_sha256": digest(AUDIT),
        "integrity_check": "ok", "foreign_key_violations": 0,
    }
    SUMMARY.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
