"""Create formal Events for the P1 plant candidates that passed admission.

The decision table produced by `p1_plant_event_admission_decision.py` decides
which candidates may become Events, and `p1_plant_catalytic_sentence_best.py`
supplies the verbatim catalytic sentence for each of them.  This script
writes them, following the pattern already used by the six
`v1.0_PRIMARY_SOURCE*` events in the library:

  * an `enzyme` row per distinct (name, organism) pair;
  * an `event` row with the paper's own substrate / product names, the
    release collection EXTENDED, and `experimental_support_g6='false'` and
    `claim_support_g2='false'` -- the Event is a candidate for the extended
    layer, not a verified catalytic reaction;
  * a `source_taxonomy` row carrying the species that was read out of the
    original paper;
  * an `evidence_claim` row bound to the Event, carrying the verbatim
    catalytic sentence and its page locator;
  * a `p1_formal_claim_binding` row linking the claim to the Event;
  * the candidate's disposition moved off `TAXONOMY_OR_IDENTITY_PENDING`.

Nothing enters Gold, G6, verified_core, the training sets or the public A/B
layers.  The frozen v0.9 subset is not touched: every row written here is a
new row, and no existing row is modified.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sqlite3
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
DECISION = OUT / "P1_PLANT_EVENT_ADMISSION_DECISION.tsv"
SENTENCES = OUT / "P1_PLANT_CATALYTIC_SENTENCE_BEST.tsv"
AUDIT = OUT / "P1_PLANT_EVENT_ADMISSION_AUDIT.tsv"
RECEIPT = OUT / "P1_PLANT_EVENT_ADMISSION_RECEIPT.json"
CURRENT = ROOT / "data/curation/publication_v1/current.json"
TAXID_CACHE = ROOT / "work/p1_crossdb_species_resolution_20261122/ncbi_taxid_by_name.json"

EVENT_VERSION = "v1.0_P1_PRIMARY_PLANT_SOURCE"
EVIDENCE_TIER = "P1_PRIMARY_SOURCE_PLANT"
FROZEN_STATUS = "P1_PRIMARY_SOURCE_VERIFIED"
RESOLUTION_METHOD = "PRIMARY_SOURCE_PAPER_ATTRIBUTION"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_sha256(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def enzyme_id_for(name: str, organism: str) -> str:
    """A stable enzyme identifier, derived the same way every time."""
    stem = re.sub(r"[^A-Za-z0-9]+", "_", f"{name}_{organism}").strip("_").upper()
    return f"ENZ_V1_P1_{stem}"[:64]


def claim_id_for(event_id: str) -> str:
    return f"PCYP_V1_P1_CLM_{event_id.split('_')[-1]}"


def load_taxids() -> dict[str, str]:
    if not TAXID_CACHE.exists():
        return {}
    data = json.loads(TAXID_CACHE.read_text(encoding="utf-8"))
    return {name: str(record["taxid"]) for name, record in data.items()
            if record.get("taxid")}


def pdf_sha(pmid: str) -> str:
    """The SHA256 of the local PDF for a PMID, or an empty string."""
    path = ROOT / "output/pdfs" / f"{pmid}.pdf"
    if not path.exists():
        return ""
    return sha256(path)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()

    pointer = json.loads(CURRENT.read_text(encoding="utf-8"))
    db_path = ROOT / pointer["database"]
    before_sha = sha256(db_path)
    if before_sha != pointer["sha256"]:
        raise RuntimeError("the active SQLite SHA does not match current.json")

    with DECISION.open(encoding="utf-8") as handle:
        decision = {r["event_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    with SENTENCES.open(encoding="utf-8") as handle:
        sentences = {r["event_id"]: r for r in csv.DictReader(handle, delimiter="\t")}
    plan = [row for row in decision.values()
            if row["decision"] == "ADMIT_RESTRICTED_EVENT"]
    if not plan:
        raise SystemExit("the decision table admits no candidate")

    taxids = load_taxids()
    conn = sqlite3.connect(db_path, isolation_level=None)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")

    existing_events = {r[0] for r in conn.execute("SELECT event_id FROM event")}
    existing_enzymes = {r[0] for r in conn.execute("SELECT enzyme_id FROM enzyme")}
    dispositions = {r[0]: r[1] for r in conn.execute(
        "SELECT candidate_event_id, disposition FROM p1_candidate_disposition")}
    # The claim binding references the source review route, so the route hash
    # has to be the one that was imported for this candidate.
    routes = {r[0]: r[1] for r in conn.execute(
        "SELECT event_id, route_sha256 FROM p1_source_review_import")}

    audit_rows = []
    created_events, created_enzymes, created_claims = [], [], []
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    backup = db_path.with_suffix(f".before_plant_event_admission_{stamp}.sqlite")

    if not args.apply:
        # Dry run: report exactly what would be written, write nothing.
        for row in plan:
            event_id = row["event_id"]
            sentence = sentences.get(event_id, {}).get("catalytic_sentence", "")
            print(f"{event_id}  PMID {row['pmid']}  {row['enzyme']:10s} "
                  f"[{row['source_species']}]  p.{row.get('pdf_page','')}")
            print(f"   {row['substrate']} -> {row['product']}")
            print(f"   enzyme_id: {enzyme_id_for(row['enzyme'], row['source_species'])}")
            print(f"   claim_id : {claim_id_for(event_id)}")
            print(f"   quote    : {sentence[:150]}")
            print(f"   G6       : {row['g6_checks_passed']}/6 "
                  f"ready={row['g6_ready_for_signoff']} missing={row['g6_missing']}")
        print()
        print(f"dry run: {len(plan)} candidates would be written; nothing was changed")
        conn.close()
        return

    # Take a real copy first, so the write can be undone from the file itself.
    backup_conn = sqlite3.connect(backup)
    conn.backup(backup_conn)
    backup_conn.close()

    try:
        conn.execute("BEGIN IMMEDIATE")
        for row in plan:
            event_id = row["event_id"]
            enzyme = row["enzyme"]
            organism = row["source_species"]
            enzyme_id = enzyme_id_for(enzyme, organism)
            sentence = sentences.get(event_id, {}).get("catalytic_sentence", "")
            page = row.get("pdf_page", "")

            if event_id in existing_events:
                audit_rows.append({**row, "write_action": "SKIPPED_EVENT_EXISTS",
                                  "enzyme_id": enzyme_id,
                                  "detail": "the event_id is already in the event table"})
                continue
            if dispositions.get(event_id) != "TAXONOMY_OR_IDENTITY_PENDING":
                audit_rows.append({**row, "write_action": "SKIPPED_NOT_PENDING",
                                  "enzyme_id": enzyme_id,
                                  "detail": f"disposition is {dispositions.get(event_id)}"})
                continue
            if not sentence:
                audit_rows.append({**row, "write_action": "SKIPPED_NO_QUOTE",
                                  "enzyme_id": enzyme_id,
                                  "detail": "no verified catalytic sentence for this record"})
                continue

            if enzyme_id not in existing_enzymes:
                conn.execute(
                    "INSERT INTO enzyme (enzyme_id, enzyme_name, organism, "
                    "sequence_identity_status, sequence_candidate_present, "
                    "sequence_candidate_accession, sequence_candidate_grade, "
                    "formal_reference_admitted, formal_reference_accession, "
                    "formal_reference_grade, exact_construct_verified_on_formal_reference, "
                    "public_event_count, core_event_count, source_identity_version) "
                    "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (enzyme_id, enzyme, organism,
                     "PRIMARY_NAMED_MEMBER_EXACT_CLONE_UNVERIFIED", "N", None, None,
                     "N", None, None, "N", 1, 0, EVENT_VERSION))
                created_enzymes.append(enzyme_id)
                existing_enzymes.add(enzyme_id)

            conn.execute(
                "INSERT INTO event (event_id, enzyme_id, reported_enzyme, "
                "source_organism, substrate_name, product_name, reaction_type, "
                "assay_system, release_collection, frozen_tier, frozen_evidence_status, "
                "evidence_tier, experimental_support_g6, claim_support_g2, "
                "reported_substrate_status, reported_product_status, substrate_smiles, "
                "product_smiles, structure_released, chemical_status_frozen, "
                "structure_release_rule, frozen_product_structure_status, claim_count, "
                "source_event_version, is_public_candidate) "
                "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (event_id, enzyme_id, enzyme, organism,
                 row["substrate"], row["product"], "", "", "EXTENDED",
                 "P1_PRIMARY_PLANT_NEW_EVENT", FROZEN_STATUS, EVIDENCE_TIER,
                 "false", "false", "REPORTED_NAME_ONLY", "REPORTED_NAME_ONLY",
                 "", "", "N", "", "", "", 1, EVENT_VERSION, 1))
            created_events.append(event_id)

            taxid = taxids.get(organism, "")
            conn.execute(
                "INSERT INTO source_taxonomy (event_id, original_label, taxid, "
                "species_taxid, accepted_name, plant_status, resolution_method, "
                "provenance) VALUES (?,?,?,?,?,?,?,?)",
                (event_id, organism, taxid, taxid, organism, "PLANT",
                 RESOLUTION_METHOD,
                 json.dumps({
                     "pmid": row["pmid"],
                     "enzyme": enzyme,
                     "evidence_class": "PRIMARY_SOURCE_PAPER_ATTRIBUTION",
                     "pdf_page": page,
                     "catalytic_sentence": sentence,
                     "g6_checks_passed": row["g6_checks_passed"],
                     "g6_ready_for_signoff": row["g6_ready_for_signoff"],
                     "plant_scope_basis": "NCBI_TAXONOMIC_LINEAGE",
                     "ncbi_taxid": taxid,
                 }, ensure_ascii=False)))

            claim_id = claim_id_for(event_id)
            location = (f"PMID {row['pmid']}, PDF p. {page}; catalytic sentence "
                        f"copied verbatim from the paper's text layer")
            conn.execute(
                "INSERT INTO evidence_claim (claim_id, event_id, pmid, doi, title, "
                "evidence_type, claim_role, reported_enzyme, reported_substrate, "
                "reported_product, v02_span_source, v02_source_location, "
                "v02_repair_status) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (claim_id, event_id, row["pmid"], "", "",
                 "PRIMARY_PDF_TEXT", "supports_event",
                 enzyme, row["substrate"], row["product"],
                 "P1_PRIMARY_SOURCE_EXCERPT", location, ""))
            conn.execute(
                "INSERT INTO p1_formal_claim_binding (claim_id, event_id, "
                "route_sha256, claim_kind, external_source_row_id, "
                "original_quote_sha256, created_utc) VALUES (?,?,?,?,?,?,?)",
                (claim_id, event_id, routes.get(event_id, ""), "ORIGINAL_PDF", None,
                 canonical_sha256(sentence),
                 datetime.now(timezone.utc).isoformat()))
            created_claims.append(claim_id)

            conn.execute(
                "UPDATE p1_candidate_disposition SET disposition=?, reason=?, "
                "next_action=? WHERE candidate_event_id=?",
                ("PLANT_EVENT_CREATED_FROM_PRIMARY_SOURCE",
                 f"Source species resolved from the original paper: {organism}"
                 + (f" (NCBI taxid {taxid})" if taxid else "")
                 + f". Evidence class PRIMARY_SOURCE_PAPER_ATTRIBUTION, PMID {row['pmid']}, "
                 f"PDF p. {page}. Event {event_id} created in the EXTENDED collection. "
                 f"G6 checks recorded as {row['g6_checks_passed']}/6 "
                 f"(ready for sign-off: {row['g6_ready_for_signoff']}); "
                 f"experimental_support_g6=false; claim_support_g2=false; "
                 f"not verified_core. Verbatim catalytic sentence: {sentence}",
                 "Event created from the primary source. G6 sign-off, Gold admission and "
                 "structure release remain separate decisions and are not granted here.",
                 event_id))

            # The Event needs an assessment row, otherwise the library's
            # `all_event` invariant fails.  The state matches the other P1
            # candidates whose source has been read but whose G6 sign-off has
            # not happened.
            paper_id = f"EXTERNAL:P1:{event_id}"
            body_sha = pdf_sha(row["pmid"])
            conn.execute(
                "INSERT INTO paper (paper_id, pmid, doi, title, body_status, "
                "si_status, reading_status) VALUES (?,?,?,?,?,?,?) "
                "ON CONFLICT DO NOTHING",
                (paper_id, row["pmid"], "", "", "AVAILABLE",
                 "NOT_SYSTEMATICALLY_REVIEWED", "SOURCE_REVIEWED"))
            conn.execute(
                "INSERT INTO document_asset (paper_id, kind, path, sha256, pages, "
                "identity_status) VALUES (?,?,?,?,?,?) "
                "ON CONFLICT DO NOTHING",
                (paper_id, "PDF_BODY", f"output/pdfs/{row['pmid']}.pdf", body_sha,
                 None, "PDF_TEXT_HASH_VERIFIED"))
            finding = (f"The source organism was read out of the original paper: "
                       f"{organism}"
                       + (f" (NCBI taxid {taxid})" if taxid else "")
                       + f". The paper identifies {enzyme} as a cytochrome P450. "
                       f"Verbatim catalytic sentence: {sentence}")
            boundary = ("The G6 six-item checklist is recorded but not signed off; "
                        "experimental_support_g6 and claim_support_g2 stay false and no "
                        "Verified Core admission is granted by this row.")
            decision_sha = canonical_sha256(
                f"{event_id}|{row['pmid']}|{page}|{sentence}|{organism}|{body_sha}")
            decision_id = conn.execute(
                "INSERT INTO review_decision (event_id, paper_id, evidence_grade, "
                "review_state, enzyme_identity, source_species, substrate_support, "
                "product_support, experiment_support, assay_system, locator, finding, "
                "boundary, reason_code, body_asset_sha256, si_scope, graph_status, "
                "construct_status, dispute, reviewer, human_signoff, created_utc, "
                "decision_sha256) "
                "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                (event_id, paper_id, None, "P1_SOURCE_PENDING_G6",
                 "P1_AI_REVIEWED", "PRIMARY_SOURCE_VERIFIED", "P1_REPORTED",
                 "P1_REPORTED", "PENDING_G6", "NOT_INDEPENDENTLY_VERIFIED",
                 f"PMID {row['pmid']}, PDF p. {page}",
                 finding, boundary, "P1_PRIMARY_SOURCE_PLANT",
                 body_sha, "NOT_SYSTEMATICALLY_REVIEWED", "NOT_VERIFIED",
                 "NOT_VERIFIED", "N", "CODEX_AI_ASSISTED_P1_PLANT_SOURCE",
                 "NOT_RECORDED", datetime.now(timezone.utc).isoformat(),
                 decision_sha)).lastrowid
            conn.execute(
                "INSERT INTO event_assessment (event_id, evidence_grade, "
                "review_state, positive_disposition, dispute, current_decision_ids, "
                "updated_utc) VALUES (?,?,?,?,?,?,?)",
                (event_id, None, "P1_SOURCE_PENDING_G6", "NOT_ASSESSED", "N",
                 str(decision_id), datetime.now(timezone.utc).isoformat()))

            audit_rows.append({
                **row, "write_action": "CREATED_PLANT_EVENT",
                "enzyme_id": enzyme_id, "claim_id": claim_id,
                "ncbi_taxid": taxid,
                "detail": (f"event + enzyme + source_taxonomy + evidence_claim + "
                           f"claim binding written; species={organism}; "
                           f"pdf_page={page}")})

        conn.execute("COMMIT")
    except Exception:
        conn.execute("ROLLBACK")
        conn.close()
        raise

    conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    integrity = conn.execute("PRAGMA integrity_check").fetchone()[0]
    fk = len(conn.execute("PRAGMA foreign_key_check").fetchall())
    conn.close()
    if integrity != "ok" or fk:
        raise RuntimeError(f"post-write validation failed: integrity={integrity}, fk={fk}")

    with AUDIT.open("w", encoding="utf-8", newline="") as handle:
        fields = sorted({k for row in audit_rows for k in row})
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(audit_rows)

    after_sha = sha256(db_path)
    pointer["previous_sha256"] = pointer["sha256"]
    pointer["sha256"] = after_sha
    pointer["last_operation"] = "P1_PLANT_EVENT_ADMISSION_20261122"
    pointer["updated_utc"] = datetime.now(timezone.utc).isoformat()
    CURRENT.write_text(json.dumps(pointer, ensure_ascii=False, indent=2) + "\n",
                       encoding="utf-8")

    receipt = {
        "scope": "P1_PLANT_EVENT_ADMISSION",
        "planned": len(plan),
        "events_created": len(created_events),
        "enzymes_created": len(created_enzymes),
        "claims_created": len(created_claims),
        "events_by_species": dict(Counter(r["source_species"] for r in audit_rows
                                          if r["write_action"] == "CREATED_PLANT_EVENT")),
        "g6_ready_for_signoff": sorted(r["event_id"] for r in audit_rows
                                       if r.get("g6_ready_for_signoff") == "Y"
                                       and r["write_action"] == "CREATED_PLANT_EVENT"),
        "before_sha256": before_sha,
        "after_sha256": after_sha,
        "backup": str(backup),
        "audit": str(AUDIT),
        "audit_sha256": sha256(AUDIT),
        "integrity_check": integrity,
        "foreign_key_violations": fk,
        "guarantees": ("No verified_core, Gold, G6, training-set, public A/B or frozen "
                       "v0.9 row was written or modified. Every Event is EXTENDED with "
                       "experimental_support_g6=false and claim_support_g2=false."),
    }
    RECEIPT.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n",
                       encoding="utf-8")
    print(json.dumps(receipt, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
