"""Apply a small, source-read species-resolution batch without creating Events.

This is deliberately narrower than the automatic resolver.  Each TSV row is
an independently reviewed, literal passage from a local source PDF.  The
script updates only eligible P1 candidate dispositions, preserves the prior
values in a TSV audit, takes a uniquely named SQLite backup, and advances the
active-database hash only after integrity and foreign-key checks pass.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
INPUT = OUT / "P1_MANUAL_SOURCE_SPECIES_RESOLUTION_20261122.tsv"
AUDIT = OUT / "P1_MANUAL_SOURCE_SPECIES_ADMISSION_AUDIT_20261122.tsv"
RECEIPT = OUT / "P1_MANUAL_SOURCE_SPECIES_ADMISSION_RECEIPT_20261122.json"
CURRENT = ROOT / "data/curation/publication_v1/current.json"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--input", type=Path, default=INPUT,
                        help="reviewed TSV; default is the first manual batch")
    args = parser.parse_args()
    pointer = json.loads(CURRENT.read_text(encoding="utf-8"))
    db = ROOT / pointer["database"]
    before_sha = sha256(db)
    if before_sha != pointer["sha256"]:
        raise RuntimeError("active SQLite SHA does not match current.json")
    source = args.input if args.input.is_absolute() else ROOT / args.input
    if not source.exists():
        raise RuntimeError(f"manual source-resolution file is missing: {source}")
    with source.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len({r["event_id"] for r in rows}) != len(rows):
        raise RuntimeError("duplicate event_id in manual resolution input")

    conn = sqlite3.connect(db, isolation_level=None)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")
    existing = {r["candidate_event_id"]: dict(r) for r in conn.execute(
        "SELECT candidate_event_id,candidate_id,disposition,reason,next_action "
        "FROM p1_candidate_disposition")}
    planned = []
    for r in rows:
        prior = existing.get(r["event_id"])
        if not prior:
            raise RuntimeError(f"missing P1 candidate disposition: {r['event_id']}")
        if prior["candidate_id"] != r["candidate_id"]:
            raise RuntimeError(f"candidate ID mismatch: {r['event_id']}")
        # A closed NEGATIVE/MISATTRIBUTED/SECONDARY row must not be reopened
        # merely because its organism is now known.  Retain it in the audit,
        # but do not write its disposition.
        writable = prior["disposition"] == "TAXONOMY_OR_IDENTITY_PENDING"
        planned.append((r, prior, writable))
    dry = {"input_rows": len(rows), "plant_rows": sum(r["plant_status"] == "PLANT" for r in rows),
           "non_plant_rows": sum(r["plant_status"] == "NON_PLANT" for r in rows),
           "before_sha256": before_sha, "apply": args.apply}
    print(json.dumps(dry, ensure_ascii=False, indent=2))
    if not args.apply:
        conn.close()
        return

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    backup = db.with_suffix(f".before_manual_species_{stamp}.sqlite")
    shutil.copy2(db, backup)
    created = datetime.now(timezone.utc).isoformat()
    audit = []
    try:
        conn.execute("BEGIN IMMEDIATE")
        for r, prior, writable in planned:
            if not writable:
                audit.append({**r, "before_reason": prior["reason"], "after_reason": prior["reason"],
                              "before_next_action": prior["next_action"], "after_next_action": prior["next_action"],
                              "written_utc": created, "write_action": "RECORD_ONLY_CLOSED_DISPOSITION"})
                continue
            source_name = r["source_species"]
            accepted = r["accepted_name"]
            reason = (
                f"Source species resolved from the original paper: {source_name} "
                f"(accepted NCBI taxon: {accepted}; taxid {r['taxid']}; {r['plant_status']}). "
                f"Evidence class {r['evidence_class']}, PDF p. {r['page']}. "
                f"Verbatim source excerpt: {r['evidence_excerpt']}")
            next_action = ("Exclude from plant Event creation because the source organism is non-plant."
                           if r["plant_status"] == "NON_PLANT" else
                           "Apply the paper-resolved plant species when the Event is created; no automatic Core admission.")
            conn.execute("UPDATE p1_candidate_disposition SET reason=?, next_action=? WHERE candidate_event_id=?",
                         (reason, next_action, r["event_id"]))
            audit.append({**r, "before_reason": prior["reason"], "after_reason": reason,
                          "before_next_action": prior["next_action"], "after_next_action": next_action,
                          "written_utc": created, "write_action": "UPDATE_CANDIDATE_DISPOSITION"})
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
    suffix = source.stem.replace("P1_MANUAL_SOURCE_SPECIES_RESOLUTION", "").strip("_")
    audit_path = AUDIT if not suffix else OUT / f"P1_MANUAL_SOURCE_SPECIES_ADMISSION_AUDIT_{suffix}.tsv"
    receipt_path = RECEIPT if not suffix else OUT / f"P1_MANUAL_SOURCE_SPECIES_ADMISSION_RECEIPT_{suffix}.json"
    with audit_path.open("w", encoding="utf-8", newline="") as f:
        fields = list(audit[0])
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader(); w.writerows(audit)
    after_sha = sha256(db)
    pointer["previous_sha256"] = pointer["sha256"]
    pointer["sha256"] = after_sha
    pointer["last_operation"] = "P1_MANUAL_SOURCE_SPECIES_RESOLUTION_20261122"
    pointer["updated_utc"] = datetime.now(timezone.utc).isoformat()
    CURRENT.write_text(json.dumps(pointer, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    receipt = {**dry, "input": str(source), "input_sha256": sha256(source),
               "applied": True, "applied_utc": created, "after_sha256": after_sha,
               "backup": str(backup), "audit": str(audit_path), "audit_sha256": sha256(audit_path),
               "integrity_check": integrity, "foreign_key_violations": fk,
               "guarantees": "No Event, EvidenceClaim, verified_core, Gold, G6, training or human_verdict rows were written."}
    receipt_path.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
