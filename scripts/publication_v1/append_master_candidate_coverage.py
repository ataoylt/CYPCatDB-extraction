#!/usr/bin/env python3
"""Add the 288 frozen-master candidates to the coverage ledger without Events.

The frozen master contains 2,949 records, while the active SQLite `event`
table intentionally contains only the 2,661 formally admitted rows.  The
remaining 288 records are labelled in the master as candidates not in the
database.  This script makes their status visible alongside Event coverage,
but never promotes them or manufactures Claims.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import sqlite3
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
MASTER = Path("/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_MASTER_FROZEN_20261127/PCYPCatDB_MASTER_TABLE_20261130_R6_V3_5.tsv")
OUT = ROOT / "outputs" / "final_state_closure_20261130"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path: Path, value: object) -> None:
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    os.replace(temp, path)


def main() -> None:
    pointer = json.loads(CURRENT.read_text(encoding="utf-8"))
    db_path = ROOT / pointer["database"]
    before = sha256(db_path)
    if before != pointer["sha256"]:
        # A prior failed run can leave only this script's empty DDL objects.
        # Reconcile that specific, auditable state rather than overwriting a
        # possible concurrent scientific write.
        probe = sqlite3.connect(db_path)
        try:
            exists = probe.execute(
                "SELECT 1 FROM sqlite_master WHERE type='table' AND name='master_candidate_evidence_coverage_snapshot'"
            ).fetchone()
            empty = exists and probe.execute(
                "SELECT COUNT(*) FROM master_candidate_evidence_coverage_snapshot"
            ).fetchone()[0] == 0
            clean = probe.execute("PRAGMA integrity_check").fetchone()[0] == "ok" and not list(probe.execute("PRAGMA foreign_key_check"))
        finally:
            probe.close()
        if not (empty and clean):
            raise RuntimeError("Active database changed since current.json; stop rather than overlap a writer")
        pointer["previous_sha256"] = pointer["sha256"]
        pointer["sha256"] = before
        pointer["last_operation"] = "RECOVERED_EMPTY_CANDIDATE_COVERAGE_DDL_20261130"
        pointer["updated_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(CURRENT, pointer)
    master_sha = sha256(MASTER)
    with MASTER.open(encoding="utf-8-sig", newline="") as handle:
        master = list(csv.DictReader(handle, delimiter="\t"))
    candidates = [r for r in master if r["Record_Type"] == "Core-set candidate, not in database (pending review)"]
    if len(master) != 2949 or len(candidates) != 288:
        raise RuntimeError(f"Unexpected frozen master scope: rows={len(master)}, candidates={len(candidates)}")

    now = datetime.now(timezone.utc).isoformat()
    db = sqlite3.connect(db_path, timeout=30)
    db.row_factory = sqlite3.Row
    db.execute("PRAGMA foreign_keys=ON")
    try:
        db.execute("BEGIN IMMEDIATE")
        db.executescript("""
        CREATE TABLE IF NOT EXISTS master_candidate_evidence_coverage_snapshot (
          candidate_event_id TEXT NOT NULL,
          master_sha256 TEXT NOT NULL,
          pmid TEXT, reported_enzyme TEXT, source_organism TEXT,
          substrate_name TEXT, product_name TEXT,
          frozen_evidence_policy_grade TEXT, evidence_review_status TEXT,
          source_state TEXT NOT NULL, external_state TEXT NOT NULL,
          coverage_state TEXT NOT NULL, limitation TEXT NOT NULL,
          created_utc TEXT NOT NULL,
          PRIMARY KEY(candidate_event_id, master_sha256)
        );
        DROP VIEW IF EXISTS v1_master_record_evidence_coverage_current;
        CREATE VIEW v1_master_record_evidence_coverage_current AS
        SELECT event_id AS record_id, 'FORMAL_EVENT' AS record_scope,
               official_event_evidence_tier AS evidence_policy_grade,
               source_state, external_state, coverage_state, limitation
        FROM v1_event_evidence_coverage_current
        UNION ALL
        SELECT candidate_event_id, 'MASTER_CANDIDATE_NOT_FORMAL_EVENT',
               frozen_evidence_policy_grade, source_state, external_state,
               coverage_state, limitation
        FROM master_candidate_evidence_coverage_snapshot
        WHERE master_sha256=(SELECT MAX(master_sha256) FROM master_candidate_evidence_coverage_snapshot);
        """)
        for row in candidates:
            event_id = row["Linked_Event_IDs"].strip()
            if db.execute("SELECT 1 FROM event WHERE event_id=?", (event_id,)).fetchone():
                raise RuntimeError(f"Candidate unexpectedly exists as a formal Event: {event_id}")
            quote = (row.get("Original_Evidence_Quote") or "").strip()
            external = (row.get("External_Corroboration_Status") or "").strip()
            source_state = (
                "MASTER_SOURCE_TEXT_PRESENT_NOT_FORMAL_CLAIM" if quote
                else "CANDIDATE_NO_FORMAL_ORIGINAL_SOURCE_CLAIM"
            )
            external_state = (
                "MASTER_EXTERNAL_STATUS_PRESENT_NOT_FORMAL_CLAIM" if external
                else "NO_EXACT_EXTERNAL_DATABASE_CLAIM_CURRENTLY_BOUND"
            )
            db.execute("""INSERT OR REPLACE INTO master_candidate_evidence_coverage_snapshot
            VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)""", (
                event_id, master_sha, row.get("PMID"), row.get("Enzyme_Standard_Name"),
                row.get("Source_Organism"), row.get("Substrate_Name"), row.get("Product_Name"),
                row.get("Evidence_Policy_Grade"), row.get("Evidence_Review_Status"),
                source_state, external_state, "CANDIDATE_NO_FORMAL_EVENT_PENDING_REVIEW",
                "Frozen-master candidate retained outside the formal Event table; no Event or Claim was created.", now,
            ))
        integrity = db.execute("PRAGMA integrity_check").fetchone()[0]
        fk = list(db.execute("PRAGMA foreign_key_check"))
        if integrity != "ok" or fk:
            raise RuntimeError(f"Validation failed: integrity={integrity}, foreign_keys={len(fk)}")
        db.commit()
    except Exception:
        db.rollback()
        raise
    finally:
        db.close()

    after = sha256(db_path)
    pointer["previous_sha256"] = before
    pointer["sha256"] = after
    pointer["last_operation"] = "MASTER_CANDIDATE_EVIDENCE_COVERAGE_APPEND_20261130"
    pointer["updated_utc"] = datetime.now(timezone.utc).isoformat()
    write_json(CURRENT, pointer)

    OUT.mkdir(parents=True, exist_ok=True)
    db = sqlite3.connect(db_path)
    db.row_factory = sqlite3.Row
    records = [dict(row) for row in db.execute("""
      SELECT record_id,record_scope,evidence_policy_grade,source_state,external_state,coverage_state,limitation
      FROM v1_master_record_evidence_coverage_current ORDER BY record_scope,record_id
    """)]
    db.close()
    with (OUT / "MASTER_2949_EVIDENCE_COVERAGE.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=records[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    summary = {
        "frozen_master_records": len(master), "formal_events": 2661,
        "candidates_not_formal_events": len(candidates), "master_sha256": master_sha,
        "db_before_sha256": before, "db_after_sha256": after,
        "integrity_check": "ok", "foreign_key_violations": 0,
        "meaning": "2949 = 2661 formal Event records + 288 frozen-master candidates, not 2949 admitted Events.",
    }
    write_json(OUT / "MASTER_2949_EVIDENCE_COVERAGE_SUMMARY.json", summary)
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
