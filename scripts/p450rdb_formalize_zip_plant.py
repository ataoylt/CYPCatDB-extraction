"""Admit ZIP-scoped plant P450RDB rows as evidence-qualified v1 Event/Claim.

External-only rows receive grade C, never A. Rows with an original direct-source
candidate remain pending G6; all original excerpts remain separately traceable.
Nonplant rows remain in the external source/evidence layer.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import re
import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
RECEIPT = ROOT / "work/p450rdb_newpdf_20261118/P450RDB_ZIP_FORMAL_ADMISSION.json"
FROZEN = ("event", "evidence_claim", "enzyme", "event_assessment", "review_decision", "paper", "paper_event")


def sha_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def digest(value) -> str:
    return hashlib.sha256(json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def norm(value) -> str:
    return re.sub(r"[^a-z0-9]", "", str(value or "").lower())


def binomial(value) -> str:
    return " ".join(re.findall(r"[A-Za-z]+", value or "")[:2])


def old_rows(db, table):
    limit = db.execute(f'SELECT COALESCE(MAX(rowid),0) FROM "{table}"').fetchone()[0]
    h = hashlib.sha256()
    n = 0
    for row in db.execute(f'SELECT * FROM "{table}" WHERE rowid<=? ORDER BY rowid', (limit,)):
        h.update(json.dumps(list(row), ensure_ascii=False, separators=(",", ":")).encode())
        h.update(b"\n")
        n += 1
    return limit, n, h.hexdigest()


def verify_old(db, table, snapshot):
    limit, n_old, hash_old = snapshot
    h = hashlib.sha256()
    n = 0
    for row in db.execute(f'SELECT * FROM "{table}" WHERE rowid<=? ORDER BY rowid', (limit,)):
        h.update(json.dumps(list(row), ensure_ascii=False, separators=(",", ":")).encode())
        h.update(b"\n")
        n += 1
    if (n, h.hexdigest()) != (n_old, hash_old):
        raise RuntimeError(f"Frozen rows changed in {table}")


def schema(db):
    db.execute("""CREATE TABLE IF NOT EXISTS p450rdb_zip_formal_link (
      source_row_id TEXT PRIMARY KEY REFERENCES p450rdb_external_source(source_row_id),
      event_id TEXT NOT NULL REFERENCES event(event_id),
      link_status TEXT NOT NULL,
      decision_id INTEGER REFERENCES review_decision(decision_id),
      admission_json TEXT NOT NULL,
      admission_sha256 TEXT NOT NULL UNIQUE,
      created_utc TEXT NOT NULL
    )""")


def main():
    pointer = json.loads(CURRENT.read_text())
    dbpath = ROOT / pointer["database"]
    before_sha = sha_file(dbpath)
    if before_sha != pointer["sha256"]:
        raise RuntimeError("current.json hash mismatch; another writer may be active")
    db = sqlite3.connect(dbpath, timeout=20)
    db.execute("PRAGMA foreign_keys=ON")
    db.execute("PRAGMA busy_timeout=20000")
    frozen = {t: old_rows(db, t) for t in FROZEN}
    now = dt.datetime.now(dt.timezone.utc).isoformat()
    new_events = 0
    reused_events = 0
    new_claims = 0
    grade_c = 0
    pending_g6 = 0
    try:
        db.execute("BEGIN IMMEDIATE")
        schema(db)
        existing_events = db.execute("SELECT event_id,reported_enzyme,source_organism,substrate_name,product_name FROM event").fetchall()
        by_exact = {}
        for event_id, enzyme, species, substrate, product in existing_events:
            key = (norm(enzyme), norm(binomial(species)), norm(substrate), norm(product))
            by_exact.setdefault(key, []).append(event_id)
        plant = db.execute("""SELECT source_row_id,raw_row_json,raw_row_sha256,source_csv_sha256
                              FROM p450rdb_external_source WHERE lower(species_scope)='plant'
                              ORDER BY CAST(substr(source_row_id,9) AS INTEGER)""").fetchall()
        for sid, raw_json, raw_sha, csv_sha in plant:
            if db.execute("SELECT 1 FROM p450rdb_zip_formal_link WHERE source_row_id=?", (sid,)).fetchone():
                continue
            raw = json.loads(raw_json)
            enzyme = (raw.get("Symbol") or raw.get("Name") or "").strip()
            species = binomial(raw.get("Species name") or "")
            substrate = (raw.get("Substrate1") or "").strip()
            product = (raw.get("Product1") or "").strip()
            if any(x in {"", "/"} for x in (enzyme, species, substrate, product)):
                raise RuntimeError(f"Incomplete plant source row {sid}")
            key = (norm(enzyme), norm(species), norm(substrate), norm(product))
            matches = by_exact.get(key, [])
            if len(matches) > 1:
                raise RuntimeError(f"Ambiguous exact duplicate mapping for {sid}: {matches}")
            if matches:
                event_id = matches[0]
                link_status = "EXACT_EXISTING_EVENT_NO_FROZEN_ROW_CHANGE"
                decision_id = None
                reused_events += 1
            else:
                event_id = "PCYP_P450RDB_EVT_" + hashlib.sha256(sid.encode()).hexdigest()[:16]
                enzyme_key = "PCYP_P450RDB_ENZ_" + hashlib.sha256((norm(enzyme) + "|" + norm(species)).encode()).hexdigest()[:16]
                found = db.execute("SELECT enzyme_id FROM enzyme WHERE enzyme_id=?", (enzyme_key,)).fetchone()
                if not found:
                    db.execute("""INSERT INTO enzyme
                      (enzyme_id,enzyme_name,organism,sequence_identity_status,sequence_candidate_present,
                       sequence_candidate_accession,sequence_candidate_grade,formal_reference_admitted,
                       formal_reference_accession,formal_reference_grade,exact_construct_verified_on_formal_reference,
                       public_event_count,core_event_count,source_identity_version)
                      VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                      (enzyme_key, enzyme, species, "P450RDB_REPORTED_NOT_INDEPENDENTLY_VERIFIED", "N", "", "NONE", "N", "", "", "N", 0, 0, "v1.0_P450RDB_ZIP"))
                route = db.execute("SELECT evidence_route FROM p450rdb_source_projection WHERE source_row_id=?", (sid,)).fetchone()[0]
                source_pdf = db.execute("""SELECT pdf_sha256,pdf_page,verbatim_quote,scientific_verdict
                                           FROM p450rdb_original_evidence WHERE source_row_id=?
                                           ORDER BY rowid DESC LIMIT 1""", (sid,)).fetchone()
                grade = "C" if route in {"EXTERNAL_DATABASE_SUPPORT_ONLY", "ORIGINAL_CONTEXT_ONLY"} else None
                if grade == "C":
                    grade_c += 1
                    disposition = "LITERATURE_ASSOCIATION"
                    review_state = "P450RDB_SOURCE_ASSOCIATION_NOT_DIRECTLY_VERIFIED"
                else:
                    pending_g6 += 1
                    disposition = "NOT_ASSESSED"
                    review_state = "P450RDB_ORIGINAL_SOURCE_PENDING_G6"
                db.execute("""INSERT INTO event
                  (event_id,enzyme_id,reported_enzyme,source_organism,substrate_name,product_name,reaction_type,
                   assay_system,release_collection,frozen_tier,frozen_evidence_status,evidence_tier,
                   experimental_support_g6,claim_support_g2,reported_substrate_status,reported_product_status,
                   substrate_smiles,product_smiles,structure_released,chemical_status_frozen,structure_release_rule,
                   frozen_product_structure_status,claim_count,source_event_version,is_public_candidate)
                  VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                  (event_id, enzyme_key, enzyme, species, substrate, product, (raw.get("Reaction Type") or "").strip(),
                   None, "EXTENDED", None, None, "P450RDB_EXTERNAL_AND_ORIGINAL_SOURCE", "false", "false",
                   "P450RDB_REPORTED", "P450RDB_REPORTED", None, None, "N", None,
                   "NOT_INDEPENDENTLY_VERIFIED", None, 0, "v1.0_P450RDB_ZIP", 1))
                db.execute("UPDATE enzyme SET public_event_count=public_event_count+1 WHERE enzyme_id=?", (enzyme_key,))
                db.execute("""INSERT INTO event_assessment
                  (event_id,evidence_grade,review_state,positive_disposition,dispute,current_decision_ids,updated_utc)
                  VALUES (?,?,?,?,?,?,?)""", (event_id, grade, review_state, disposition, "N", "", now))
                db.execute("""INSERT INTO source_taxonomy
                  (event_id,original_label,taxid,species_taxid,accepted_name,plant_status,resolution_method,provenance)
                  VALUES (?,?,?,?,?,?,?,?)""",
                  (event_id, raw.get("Species name", ""), raw.get("Txid", ""), None, species,
                   "PLANT", "P450RDB_EXTERNAL_LABEL_NOT_INDEPENDENTLY_VERIFIED", sid + "|" + csv_sha))
                paper_id = "EXTERNAL:" + sid
                db.execute("""INSERT INTO paper
                  (paper_id,pmid,doi,title,body_status,si_status,reading_status)
                  VALUES (?,?,?,?,?,?,?)""",
                  (paper_id, raw.get("PMID", ""), raw.get("DOI", ""), "P450RDB external source row " + sid,
                   "EXTERNAL_DATABASE_RECORD", "NOT_REVIEWED", "SOURCE_ROW_IMPORTED"))
                db.execute("INSERT INTO paper_event(paper_id,event_id) VALUES (?,?)", (paper_id, event_id))
                locator = f"P450RDB local CSV {sid}; source CSV SHA256 {csv_sha}"
                if source_pdf:
                    locator += f"; original PDF p.{source_pdf[1]} SHA256 {source_pdf[0]}"
                finding = ("P450RDB records this enzyme–substrate–product association. "
                           "Original-source excerpts, where available, are stored separately; "
                           "the reaction is not released as Verified Core by this import.")
                decision = dict(event_id=event_id, paper_id=paper_id, grade=grade, locator=locator,
                                finding=finding, source_row_sha256=raw_sha, body_asset_sha256=source_pdf[0] if source_pdf else csv_sha)
                db.execute("""INSERT INTO review_decision
                  (event_id,paper_id,evidence_grade,review_state,enzyme_identity,source_species,
                   substrate_support,product_support,experiment_support,assay_system,locator,finding,boundary,
                   reason_code,body_asset_sha256,si_scope,graph_status,construct_status,dispute,reviewer,
                   human_signoff,created_utc,supersedes,decision_sha256)
                  VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                  (event_id,paper_id,grade,review_state,"EXTERNAL_DATABASE_REPORTED","EXTERNAL_DATABASE_REPORTED",
                   "EXTERNAL_DATABASE_REPORTED","EXTERNAL_DATABASE_REPORTED","ORIGINAL_SOURCE_PENDING_G6" if source_pdf else "NOT_PRIMARY_VERIFIED",
                   "NOT_INDEPENDENTLY_VERIFIED",locator,finding,
                   "External corroboration is not direct catalysis proof; no human signature; chemical graph and construct unverified.",
                   "P450RDB_ZIP_IMPORT",source_pdf[0] if source_pdf else csv_sha,"NOT_REVIEWED","NOT_VERIFIED","NOT_VERIFIED",
                   "N","CODEX_AI_ASSISTED_EXTERNAL_SOURCE_IMPORT","NOT_RECORDED",now,None,digest(decision)))
                decision_id = db.execute("SELECT last_insert_rowid()").fetchone()[0]
                db.execute("UPDATE event_assessment SET current_decision_ids=? WHERE event_id=?", (str(decision_id),event_id))
                link_status = "NEW_EVIDENCE_QUALIFIED_EVENT"
                new_events += 1
                by_exact.setdefault(key, []).append(event_id)
            # The P450RDB claim is evidence of an external listing only.
            claim_id = "PCYP_P450RDB_CLM_" + hashlib.sha256((sid + "|EXTERNAL").encode()).hexdigest()[:16]
            if not db.execute("SELECT 1 FROM evidence_claim WHERE claim_id=?", (claim_id,)).fetchone():
                db.execute("""INSERT INTO evidence_claim
                  (claim_id,event_id,pmid,doi,title,evidence_type,claim_role,legacy_table,legacy_row_id,
                   reported_enzyme,reported_substrate,reported_product,v02_span_source,v02_source_location,v02_repair_status)
                  VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                  (claim_id,event_id,raw.get("PMID",""),raw.get("DOI",""),raw.get("Title",""),
                   "EXTERNAL_DATABASE_LISTING","LITERATURE_ASSOCIATION","P450RDB",sid,
                   enzyme,substrate,product,"P450RDB_EXTERNAL_RECORD",f"{sid}; CSV SHA256 {csv_sha}",
                   "NOT_PRIMARY_EXPERIMENT_VERIFIED"))
                new_claims += 1
            admission = dict(source_row_id=sid,event_id=event_id,link_status=link_status,
                             source_row_sha256=raw_sha,source_csv_sha256=csv_sha,external_claim_id=claim_id,
                             decision_id=decision_id,
                             formal_grade=db.execute("SELECT evidence_grade FROM event_assessment WHERE event_id=?", (event_id,)).fetchone()[0],
                             recorded_utc=now)
            db.execute("""INSERT INTO p450rdb_zip_formal_link
              (source_row_id,event_id,link_status,decision_id,admission_json,admission_sha256,created_utc)
              VALUES (?,?,?,?,?,?,?)""",
              (sid,event_id,link_status,decision_id,json.dumps(admission,ensure_ascii=False,sort_keys=True),digest(admission),now))
        # New v1 Event rows may carry their current claim counts; old rows are frozen.
        db.execute("""UPDATE event SET claim_count=(SELECT COUNT(*) FROM evidence_claim c WHERE c.event_id=event.event_id)
                      WHERE source_event_version='v1.0_P450RDB_ZIP'""")
        for table, snapshot in frozen.items():
            verify_old(db, table, snapshot)
        violations = db.execute("PRAGMA foreign_key_check").fetchall()
        if violations:
            raise RuntimeError(f"Foreign key violation: {violations[:3]}")
        db.commit()
        integrity = db.execute("PRAGMA integrity_check").fetchone()[0]
        if integrity != "ok":
            raise RuntimeError(f"integrity_check={integrity}")
        total_links = db.execute("SELECT COUNT(*) FROM p450rdb_zip_formal_link").fetchone()[0]
    except Exception:
        db.rollback()
        raise
    finally:
        db.close()
    after_sha = sha_file(dbpath)
    pointer["sha256"] = after_sha
    pointer["last_operation"] = "P450RDB_ZIP_PLANT_EVIDENCE_QUALIFIED_EVENT_CLAIM_ADMISSION"
    tmp = CURRENT.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(pointer,ensure_ascii=False,indent=2)+"\n")
    os.replace(tmp,CURRENT)
    receipt = dict(before_sha256=before_sha,after_sha256=after_sha,new_events=new_events,
                   linked_existing_events=reused_events,new_claims=new_claims,
                   new_grade_c_events=grade_c,new_pending_g6_events=pending_g6,
                   plant_source_links_total=total_links,frozen_old_rows_unchanged=True,
                   foreign_key_violations=0,integrity_check=integrity,utc=now)
    tmp = RECEIPT.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+"\n")
    os.replace(tmp,RECEIPT)
    print(json.dumps(receipt,ensure_ascii=False))


if __name__ == "__main__":
    main()
