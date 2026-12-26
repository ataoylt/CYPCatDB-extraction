#!/usr/bin/env python3
"""Complete the round 4 P450 scope decision across the whole library.

Round 4 audited the P450 scope of twenty-one records, all of them linked
from the master table.  The library holds more F3 records than that: of
nineteen F3H events, seven were never audited, and they are still
visible in the P450 public view.  Leaving them there means the scope
correction round 4 signed off on is only half applied.

The biochemical fact is the same for all of them and is not a new
judgement: F3H is a flavanone 3-hydroxylase, a Fe(II)/2-oxoglutarate
dependent dioxygenase, so it is not a cytochrome P450 and does not
belong in a P450 reaction database.  F3'H is a P450 functional class
in the CYP75B subfamily, so it stays, but a member enzyme is not
identified, which keeps it evidence limited.

The verified F3'H record is left alone.  It carries experimental
evidence and a Gold status, so it is not an alias-only association and
must not be marked as one.

The table is appended to, never rewritten.  A backup of the library is
taken first, and the pointer file is updated with the new hash.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

LIB = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew/data/"
           "curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite")
CUR = LIB.parent / "current.json"
BACKUP = LIB.parent / "backups" / "pre_r6_round4_scope_completion_20261130.sqlite"
OUT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew/outputs/"
           "r6_round4_scope_and_evidence_closure_20261130")

F3H_RATIONALE = (
    "F3H is flavanone 3-hydroxylase, a Fe(II)/2-oxoglutarate-dependent "
    "dioxygenase; it is not a cytochrome P450 and does not belong in a "
    "P450 reaction database. Round 4 established this for the "
    "master-linked records; this extends the same decision to the "
    "records the earlier audit did not reach.")
F3PH_RATIONALE = (
    "F3'H is flavonoid 3'-hydroxylase, a P450 functional class in the "
    "CYP75B subfamily; the short name is not a member accession, so the "
    "record is retained but its evidence stays limited and no member "
    "enzyme is claimed.")


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    BACKUP.parent.mkdir(parents=True, exist_ok=True)
    if not BACKUP.exists():
        shutil.copy2(LIB, BACKUP)

    before = sha256(LIB)
    con = sqlite3.connect(LIB)
    con.execute("PRAGMA foreign_keys=ON")

    now = datetime.now(timezone.utc).isoformat()
    scoped = {r[0] for r in con.execute(
        "select event_id from p450_scope_assessment")}

    added = []
    for ev, enzyme, organism, status in con.execute(
            "select event_id, reported_enzyme, source_organism, "
            "frozen_evidence_status from event "
            "where reported_enzyme in ('F3H', \"F3'H\")"):
        if ev in scoped:
            continue
        # the one verified F3'H record is a real member-level result
        if status == "experiment_verified":
            continue
        if enzyme == "F3H":
            cls, action = "NON_P450_F3H", "EXCLUDE_FROM_P450_PUBLIC_VIEW"
            rationale = F3H_RATIONALE
        else:
            cls, action = "P450_ALIAS_F3_PRIME_H", "RETAIN_EVIDENCE_LIMITED"
            rationale = F3PH_RATIONALE
        con.execute(
            "insert into p450_scope_assessment "
            "(event_id, master_row, reported_enzyme, scope_class, "
            " scope_action, rationale, source_sha256, created_utc) "
            "values (?,?,?,?,?,?,?,?)",
            (ev, "", enzyme, cls, action, rationale, before, now))
        added.append((ev, enzyme, cls, action))

    con.commit()
    con.execute("VACUUM")
    con.close()

    after = sha256(LIB)

    con = sqlite3.connect(f"file:{LIB}?mode=ro", uri=True)
    integrity = con.execute("pragma integrity_check").fetchone()[0]
    fk = len(con.execute("pragma foreign_key_check").fetchall())
    public_f3h = con.execute(
        "select count(*) from v1_p450_scope_eligible_event "
        "where reported_enzyme='F3H'").fetchone()[0]
    public_f3ph = con.execute(
        "select count(*) from v1_p450_scope_eligible_event "
        "where reported_enzyme=\"F3'H\"").fetchone()[0]
    total_scope = con.execute(
        "select count(*) from p450_scope_assessment").fetchone()[0]
    con.close()

    cur = json.loads(CUR.read_text())
    cur["previous_database"] = cur["database"]
    cur["previous_sha256"] = before
    cur["sha256"] = after
    cur["last_operation"] = "R6_P450_SCOPE_AUDIT_COMPLETION_20261130"
    cur["updated_utc"] = now
    CUR.write_text(json.dumps(cur, indent=2, ensure_ascii=False) + "\n")

    rows = ["event_id\treported_enzyme\tscope_class\tscope_action"]
    for ev, enzyme, cls, action in added:
        rows.append(f"{ev}\t{enzyme}\t{cls}\t{action}")
    (OUT / "R6_P450_SCOPE_COMPLETION.tsv").write_text("\n".join(rows) + "\n")

    summary = {
        "added_scope_rows": len(added),
        "before_sha256": before,
        "after_sha256": after,
        "integrity_check": integrity,
        "foreign_key_violations": fk,
        "scope_rows_total": total_scope,
        "f3h_in_public_view": public_f3h,
        "f3h_prime_in_public_view": public_f3ph,
        "backup": str(BACKUP),
    }
    (OUT / "R6_P450_SCOPE_COMPLETION_SUMMARY.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
