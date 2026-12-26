"""Build the three model-training deliverables from the live CYPCatDB working database.

Deliverables
------------
01_DeepMetab_Input.csv          substrate SMILES for the official DeepMetab pretrained model
02_CYPCatDB_Model_Training.xlsx  sequence + substrate + product + reaction label + evidence tier + split
03_Missing_CYP_Sequence_Recovery.xlsx  missing-sequence targets, existing candidates, method, confidence

Read-only against the database.  Writes nothing back to SQLite, Gold, G6 or any
training-set table.

Usage
-----
    python3 scripts/p1_model_training_prep.py
"""
from __future__ import annotations

import hashlib
import json
import sqlite3
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/model_training_prep_20261123"
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"

# Reaction labels that are directly usable as a supervised reaction class.
# `Other` / `Unknown` are kept in the sheet but excluded from the class label.
REACTION_LABEL_WHITELIST = {
    "Hydroxylation", "Oxidation", "Cyclization", "Demethylation",
    "Elimination", "Epoxidation", "Reduction", "Isomerization",
    "Rearrangement", "Decomposition",
}

# Evidence tiers that may be used as a training label.
# NOT_ASSESSED / UNRESOLVED / HOLD_FOR_HUMAN / EXCLUDED_HISTORY never become positives.
TRAINABLE_DISPOSITIONS = {"VERIFIED_CORE", "FUNCTIONAL_SUPPORT", "LITERATURE_ASSOCIATION"}


def canonical_smiles(smi: str) -> str:
    """Canonicalise with RDKit when possible so the same molecule maps to one row."""
    s = (smi or "").strip()
    if not s:
        return ""
    try:
        from rdkit import Chem

        mol = Chem.MolFromSmiles(s)
        if mol is None:
            return s
        return Chem.MolToSmiles(mol)
    except Exception:
        return s


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row

    # ------------------------------------------------------------------
    # Load events with their enzyme, taxonomy, assessment and evidence.
    # ------------------------------------------------------------------
    events = list(conn.execute(
        """
        SELECT ev.event_id, ev.enzyme_id, ev.reported_enzyme, ev.source_organism,
               ev.substrate_name, ev.product_name, ev.reaction_type, ev.assay_system,
               ev.substrate_smiles, ev.product_smiles, ev.release_collection,
               ev.source_event_version, ev.experimental_support_g6, ev.claim_support_g2,
               en.enzyme_name, en.sequence_identity_status, en.sequence_candidate_present,
               en.sequence_candidate_accession, en.sequence_candidate_grade,
               en.formal_reference_admitted, en.formal_reference_accession,
               en.formal_reference_grade, en.exact_construct_verified_on_formal_reference,
               tx.accepted_name, tx.taxid, tx.plant_status,
               a.positive_disposition, a.evidence_grade, a.review_state
        FROM event ev
        LEFT JOIN enzyme en ON en.enzyme_id = ev.enzyme_id
        LEFT JOIN source_taxonomy tx ON tx.event_id = ev.event_id
        LEFT JOIN event_assessment a ON a.event_id = ev.event_id
        """))

    # Protein sequences, keyed by enzyme_id.
    seq_by_enzyme: dict[str, list[dict]] = defaultdict(list)
    for r in conn.execute(
            "SELECT enzyme_id, frozen_cyp_name, reference_member, organism, "
            "sequence_accession, sequence_grade, aa_length, sequence_sha256, protein_sequence "
            "FROM formal_reference_sequence"):
        if (r["protein_sequence"] or "").strip():
            seq_by_enzyme[r["enzyme_id"]].append(dict(r))

    # V4 phase-2 candidate sequences keyed by enzyme_id.
    cand_by_enzyme: dict[str, list[dict]] = defaultdict(list)
    for r in conn.execute(
            "SELECT candidate_sequence_id, enzyme_id, cyp_name, labeled_organism, "
            "assembly_accession, protein_accession, protein_sequence, protein_sequence_sha256, "
            "sequence_cluster_sha1, sequence_length, identity_pct, query_coverage_pct, "
            "subject_coverage_pct, pf00067_evalue, pf00067_score, pf00067_hmm_cov, "
            "heme_motif, exxr_motif, ihelix_motif, motif_score, orf_complete_proxy, "
            "identity_confirmed, evidence_grade, shared_sequence_enzyme_count, "
            "synthesis_representative, is_new_v4 FROM pcyp_v4_phase2_sequence_candidate"):
        cand_by_enzyme[r["enzyme_id"]].append(dict(r))

    # Evidence claims per event (for PMID list and evidence tier).
    claims: dict[str, list[dict]] = defaultdict(list)
    for r in conn.execute(
            "SELECT event_id, claim_id, pmid, doi, title, evidence_type, claim_role, "
            "reported_enzyme, reported_substrate, reported_product, v02_repair_status "
            "FROM evidence_claim"):
        claims[r["event_id"]].append(dict(r))

    conn.close()

    # ------------------------------------------------------------------
    # 01 DeepMetab input: every distinct substrate SMILES.
    # ------------------------------------------------------------------
    substrate_rows: dict[str, dict] = {}
    for ev in events:
        raw = (ev["substrate_smiles"] or "").strip()
        if not raw:
            continue
        canon = canonical_smiles(raw)
        if not canon:
            continue
        rec = substrate_rows.setdefault(canon, {
            "Smiles": canon,
            "raw_smiles_first_seen": raw,
            "event_count": 0,
            "example_event_id": ev["event_id"],
            "example_enzyme": ev["reported_enzyme"],
            "example_organism": ev["accepted_name"] or ev["source_organism"],
            "dispositions": set(),
        })
        rec["event_count"] += 1
        rec["dispositions"].add(ev["positive_disposition"])

    dm_path = OUT / "01_DeepMetab_Input.csv"
    with dm_path.open("w", encoding="utf-8", newline="") as handle:
        handle.write("Smiles\n")
        for smi in sorted(substrate_rows):
            handle.write(smi + "\n")

    dm_detail = OUT / "01_DeepMetab_Input_detail.tsv"
    with dm_detail.open("w", encoding="utf-8", newline="") as handle:
        cols = ["Smiles", "event_count", "example_event_id", "example_enzyme",
                "example_organism", "dispositions"]
        handle.write("\t".join(cols) + "\n")
        for smi in sorted(substrate_rows):
            r = substrate_rows[smi]
            handle.write("\t".join([
                smi, str(r["event_count"]), r["example_event_id"],
                r["example_enzyme"] or "", r["example_organism"] or "",
                ";".join(sorted(x for x in r["dispositions"] if x)),
            ]) + "\n")

    # ------------------------------------------------------------------
    # 02 Model training sheet.
    # ------------------------------------------------------------------
    training_rows = []
    for ev in events:
        sub_smi = canonical_smiles(ev["substrate_smiles"])
        prod_smi = canonical_smiles(ev["product_smiles"])
        seqs = seq_by_enzyme.get(ev["enzyme_id"], [])
        primary_seq = next((s for s in seqs if s["sequence_grade"] == "A"), None)
        if primary_seq is None:
            primary_seq = next((s for s in seqs if s["sequence_grade"] == "B"), None)
        if primary_seq is None and seqs:
            primary_seq = seqs[0]
        cl = claims.get(ev["event_id"], [])
        pmids = sorted({str(c["pmid"]) for c in cl if (c["pmid"] or "").strip()})

        rxn = (ev["reaction_type"] or "").strip()
        rxn_label = rxn if rxn in REACTION_LABEL_WHITELIST else ""
        disp = ev["positive_disposition"] or ""
        has_seq = bool(primary_seq and (primary_seq["protein_sequence"] or "").strip())

        training_rows.append({
            "event_id": ev["event_id"],
            "enzyme_id": ev["enzyme_id"],
            "cyp_name": ev["reported_enzyme"] or ev["enzyme_name"] or "",
            "cyp_family": (ev["reported_enzyme"] or "").split("-")[0],
            "organism": ev["accepted_name"] or ev["source_organism"] or "",
            "tax_id": ev["taxid"] or "",
            "plant_status": ev["plant_status"] or "",
            "substrate_name": ev["substrate_name"] or "",
            "product_name": ev["product_name"] or "",
            "substrate_smiles": sub_smi,
            "product_smiles": prod_smi,
            "has_both_smiles": "Y" if (sub_smi and prod_smi) else "N",
            "reaction_type_raw": rxn,
            "reaction_label": rxn_label,
            "reaction_label_usable": "Y" if rxn_label else "N",
            "evidence_grade": ev["evidence_grade"] or "",
            "positive_disposition": disp,
            "trainable_label": "Y" if (disp in TRAINABLE_DISPOSITIONS and rxn_label) else "N",
            "assay_system": ev["assay_system"] or "",
            "pmids": ";".join(pmids),
            "evidence_claim_count": len(cl),
            "has_protein_sequence": "Y" if has_seq else "N",
            "protein_sequence_sha256": (primary_seq or {}).get("sequence_sha256", ""),
            "protein_length": (primary_seq or {}).get("aa_length", ""),
            "sequence_grade": (primary_seq or {}).get("sequence_grade", ""),
            "sequence_accession": (primary_seq or {}).get("sequence_accession", ""),
            "candidate_sequence_count": len(cand_by_enzyme.get(ev["enzyme_id"], [])),
            "release_collection": ev["release_collection"] or "",
            "source_event_version": ev["source_event_version"] or "",
        })

    # ------------------------------------------------------------------
    # 03 Missing sequence recovery sheet.
    # ------------------------------------------------------------------
    seen_enzyme_seq = {eid for eid, s in seq_by_enzyme.items() if s}
    recovery_rows = []
    for ev in events:
        eid = ev["enzyme_id"]
        if eid in seen_enzyme_seq:
            continue
        cands = cand_by_enzyme.get(eid, [])
        best = None
        if cands:
            best = max(cands, key=lambda c: (
                float(c["identity_pct"] or 0),
                float(c["motif_score"] or 0),
            ))
        cl = claims.get(ev["event_id"], [])
        pmids = sorted({str(c["pmid"]) for c in cl if (c["pmid"] or "").strip()})
        recovery_rows.append({
            "event_id": ev["event_id"],
            "enzyme_id": eid,
            "cyp_name": ev["reported_enzyme"] or ev["enzyme_name"] or "",
            "organism": ev["accepted_name"] or ev["source_organism"] or "",
            "tax_id": ev["taxid"] or "",
            "substrate_name": ev["substrate_name"] or "",
            "product_name": ev["product_name"] or "",
            "has_both_smiles": "Y" if ((ev["substrate_smiles"] or "").strip() and (ev["product_smiles"] or "").strip()) else "N",
            "positive_disposition": ev["positive_disposition"] or "",
            "evidence_grade": ev["evidence_grade"] or "",
            "pmids": ";".join(pmids),
            "existing_candidate_count": len(cands),
            "best_candidate_id": (best or {}).get("candidate_sequence_id", ""),
            "best_candidate_accession": (best or {}).get("protein_accession", ""),
            "best_candidate_identity_pct": (best or {}).get("identity_pct", ""),
            "best_candidate_coverage_pct": (best or {}).get("query_coverage_pct", ""),
            "best_candidate_motif_score": (best or {}).get("motif_score", ""),
            "best_candidate_evidence_grade": (best or {}).get("evidence_grade", ""),
            "recovery_status": "CANDIDATE_AVAILABLE_NEEDS_VERIFICATION" if cands else "NO_CANDIDATE_OPEN",
            "recovery_method": "V4_phase2_homology_search" if cands else "",
            "confidence": "",
            "open_question": ("verify candidate identity and ORF completeness"
                              if cands else "search genome/proteome of the source organism"),
        })

    # Confidence for the available candidates, derived only from recorded fields.
    for r in recovery_rows:
        if not r["existing_candidate_count"]:
            continue
        ident = float(r["best_candidate_identity_pct"] or 0)
        grade = (r["best_candidate_evidence_grade"] or "")
        if grade.startswith("E0"):
            conf = "HIGH"
        elif grade.startswith("E1") and ident >= 90:
            conf = "MEDIUM_HIGH"
        elif grade.startswith("E1") or grade.startswith("E2"):
            conf = "MEDIUM"
        else:
            conf = "LOW"
        r["confidence"] = conf

    # ------------------------------------------------------------------
    # Write the workbook.
    # ------------------------------------------------------------------
    try:
        import pandas as pd
    except ImportError:
        pd = None

    if pd is not None:
        xlsx = OUT / "02_CYPCatDB_Model_Training.xlsx"
        with pd.ExcelWriter(xlsx, engine="openpyxl") as writer:
            pd.DataFrame(training_rows).to_excel(writer, sheet_name="Event_Training", index=False)
            pd.DataFrame(recovery_rows).to_excel(writer, sheet_name="Sequence_Recovery", index=False)
            pd.DataFrame(list(seq_by_enzyme.keys())).to_excel(
                writer, sheet_name="Enzyme_Sequence_Index", index=False, header=["enzyme_id"])
            summary = [
                ("generated_utc", datetime.now(timezone.utc).isoformat()),
                ("database", str(DB.relative_to(ROOT))),
                ("database_sha256", hashlib.sha256(DB.read_bytes()).hexdigest()),
                ("events_total", len(events)),
                ("events_with_both_smiles", sum(1 for r in training_rows if r["has_both_smiles"] == "Y")),
                ("events_with_protein_sequence", sum(1 for r in training_rows if r["has_protein_sequence"] == "Y")),
                ("events_trainable_label", sum(1 for r in training_rows if r["trainable_label"] == "Y")),
                ("distinct_substrate_smiles", len(substrate_rows)),
                ("enzymes_with_formal_sequence", len(seen_enzyme_seq)),
                ("missing_sequence_targets", len(recovery_rows)),
                ("missing_with_candidate", sum(1 for r in recovery_rows if r["existing_candidate_count"])),
                ("missing_without_candidate", sum(1 for r in recovery_rows if not r["existing_candidate_count"])),
                ("formal_reference_sequences", sum(len(v) for v in seq_by_enzyme.values())),
                ("v4_phase2_candidates", sum(len(v) for v in cand_by_enzyme.values())),
                ("note", "Labels use positive_disposition; NOT_ASSESSED/UNRESOLVED/HOLD/EXCLUDED never become positives."),
                ("note2", "Missing-sequence targets are retrieval targets, not synthetic sequences."),
            ]
            pd.DataFrame(summary, columns=["key", "value"]).to_excel(
                writer, sheet_name="Summary", index=False)
    else:
        import csv

        xlsx = None
        for sheet, rows in [("Event_Training", training_rows), ("Sequence_Recovery", recovery_rows)]:
            p = OUT / f"02_CYPCatDB_Model_Training_{sheet}.tsv"
            with p.open("w", encoding="utf-8", newline="") as handle:
                handle.write("\t".join(rows[0].keys()) + "\n")
                for r in rows:
                    handle.write("\t".join(str(v) for v in r.values()) + "\n")

    # A pure TSV mirror of the recovery sheet is always written.
    rec_tsv = OUT / "03_Missing_CYP_Sequence_Recovery.tsv"
    with rec_tsv.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(recovery_rows[0].keys()) + "\n")
        for r in recovery_rows:
            handle.write("\t".join(str(v) for v in r.values()) + "\n")

    train_tsv = OUT / "02_CYPCatDB_Model_Training.tsv"
    with train_tsv.open("w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(training_rows[0].keys()) + "\n")
        for r in training_rows:
            handle.write("\t".join(str(v) for v in r.values()) + "\n")

    summary = {
        "scope": "P1_MODEL_TRAINING_PREP",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "database_sha256": hashlib.sha256(DB.read_bytes()).hexdigest(),
        "events_total": len(events),
        "distinct_substrate_smiles": len(substrate_rows),
        "events_with_both_smiles": sum(1 for r in training_rows if r["has_both_smiles"] == "Y"),
        "events_with_protein_sequence": sum(1 for r in training_rows if r["has_protein_sequence"] == "Y"),
        "events_trainable_label": sum(1 for r in training_rows if r["trainable_label"] == "Y"),
        "trainable_by_disposition": dict(Counter(
            r["positive_disposition"] for r in training_rows if r["trainable_label"] == "Y")),
        "reaction_label_distribution": dict(Counter(
            r["reaction_label"] for r in training_rows if r["reaction_label"])),
        "enzymes_with_formal_sequence": len(seen_enzyme_seq),
        "formal_reference_sequences": sum(len(v) for v in seq_by_enzyme.values()),
        "v4_phase2_candidates": sum(len(v) for v in cand_by_enzyme.values()),
        "missing_sequence_targets": len(recovery_rows),
        "missing_with_candidate": sum(1 for r in recovery_rows if r["existing_candidate_count"]),
        "missing_without_candidate": sum(1 for r in recovery_rows if not r["existing_candidate_count"]),
        "recovery_confidence_distribution": dict(Counter(
            r["confidence"] for r in recovery_rows if r["confidence"])),
        "outputs": [
            str((OUT / "01_DeepMetab_Input.csv").relative_to(ROOT)),
            str((OUT / "01_DeepMetab_Input_detail.tsv").relative_to(ROOT)),
            str((OUT / "02_CYPCatDB_Model_Training.xlsx").relative_to(ROOT))
            if (OUT / "02_CYPCatDB_Model_Training.xlsx").exists() else
            str((OUT / "02_CYPCatDB_Model_Training_Event_Training.tsv").relative_to(ROOT)),
            str((OUT / "02_CYPCatDB_Model_Training.tsv").relative_to(ROOT)),
            str((OUT / "03_Missing_CYP_Sequence_Recovery.tsv").relative_to(ROOT)),
        ],
        "guarantees": ("Read-only against the database. No Event, Enzyme, Gold, G6, "
                       "training-set, public A/B or human_signoff row was written or modified. "
                       "No sequence was invented: a missing-sequence target stays a retrieval "
                       "target and only carries candidates that already exist in the database."),
    }
    (OUT / "P1_MODEL_TRAINING_PREP_RECEIPT.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
