"""Record the user's human approval for the 11 P1 restricted EXTENDED events.

This intentionally does *not* promote an event to Verified Core or G6.  The
approval is persisted only in ``human_adjudication`` with an explicit scope;
the existing immutable review decisions, assessment grades, and release gates
remain unchanged.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import sqlite3
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
CURRENT = ROOT / "data/curation/publication_v1/current.json"
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
RECEIPT = OUT / "P1_RESTRICTED_EXTENDED_HUMAN_SIGNOFF_RECEIPT_20261123.json"
AUDIT = OUT / "P1_RESTRICTED_EXTENDED_HUMAN_SIGNOFF_AUDIT_20261123.tsv"

SCOPE = (
    "P1 restricted EXTENDED admission only; no VERIFIED_CORE, Gold/G6 signature, "
    "structural release, chemical-graph release, training-set, or public A/B promotion"
)
DECISION = "APPROVE_RESTRICTED_EXTENDED_ADMISSION"
REVIEWER = "啊涛"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def backup(db: Path) -> Path:
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    destination = db.with_suffix(f".before_p1_restricted_extended_signoff_{stamp}.sqlite")
    source = sqlite3.connect(db)
    target = sqlite3.connect(destination)
    source.backup(target)
    target.close()
    source.close()
    return destination


def main() -> None:
    pointer = json.loads(CURRENT.read_text(encoding="utf-8"))
    if ROOT / pointer["database"] != DB:
        raise RuntimeError("current.json does not point to the expected working database")
    before_sha = sha256(DB)
    if pointer["sha256"] != before_sha:
        raise RuntimeError("current.json SHA256 does not match the database")

    conn = sqlite3.connect(DB)
    conn.row_factory = sqlite3.Row
    if conn.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
        raise RuntimeError("preflight integrity_check failed")
    if conn.execute("PRAGMA foreign_key_check").fetchall():
        raise RuntimeError("preflight foreign_key_check failed")

    rows = list(conn.execute(
        "SELECT event_id, current_decision_ids, evidence_grade, review_state, "
        "positive_disposition FROM event_assessment "
        "WHERE event_id IN (SELECT event_id FROM event "
        "WHERE source_event_version='v1.0_P1_PRIMARY_PLANT_SOURCE') ORDER BY event_id"
    ))
    if len(rows) != 11:
        raise RuntimeError(f"expected 11 P1 EXTENDED events, found {len(rows)}")
    for row in rows:
        gates = conn.execute(
            "SELECT release_collection, experimental_support_g6, claim_support_g2, "
            "structure_released FROM event WHERE event_id=?", (row["event_id"],)
        ).fetchone()
        if tuple(gates) != ("EXTENDED", "false", "false", "N"):
            raise RuntimeError(f"release gate changed before signoff: {row['event_id']}")
        if (row["evidence_grade"], row["review_state"], row["positive_disposition"]) != (
            None, "P1_SOURCE_PENDING_G6", "NOT_ASSESSED"
        ):
            raise RuntimeError(f"assessment status changed before signoff: {row['event_id']}")
        ids = [int(x) for x in (row["current_decision_ids"] or "").split(";") if x]
        if len(ids) != 1:
            raise RuntimeError(f"expected exactly one current decision: {row['event_id']}")
        decision = conn.execute(
            "SELECT review_state, human_signoff FROM review_decision WHERE decision_id=?", (ids[0],)
        ).fetchone()
        if not decision or tuple(decision) != ("P1_SOURCE_PENDING_G6", "NOT_RECORDED"):
            raise RuntimeError(f"decision ledger is not in the expected pending state: {row['event_id']}")
    existing = conn.execute(
        "SELECT COUNT(*) FROM human_adjudication WHERE decision=? AND authorized_scope=?",
        (DECISION, SCOPE),
    ).fetchone()[0]
    if existing:
        raise RuntimeError("this P1 restricted signoff has already been applied")
    conn.close()

    backup_path = backup(DB)
    reviewed_utc = datetime.now(timezone.utc).isoformat()
    provenance = (
        "Explicit user approval in Codex chat: '啊涛通过审核。' on 2026-11-23 "
        "(Asia/Shanghai); recorded as a scoped human adjudication."
    )

    conn = sqlite3.connect(DB, isolation_level=None)
    conn.execute("PRAGMA foreign_keys=ON")
    try:
        conn.execute("BEGIN IMMEDIATE")
        for row in rows:
            conn.execute(
                "INSERT INTO human_adjudication "
                "(event_id, decision_ids, decision, reviewer, reviewed_utc, authorized_scope, signature_provenance) "
                "VALUES (?,?,?,?,?,?,?)",
                (row["event_id"], row["current_decision_ids"], DECISION, REVIEWER,
                 reviewed_utc, SCOPE, provenance),
            )
        conn.execute("COMMIT")
    except Exception:
        conn.execute("ROLLBACK")
        raise
    finally:
        conn.close()

    check = sqlite3.connect(DB)
    integrity = check.execute("PRAGMA integrity_check").fetchone()[0]
    foreign_keys = len(check.execute("PRAGMA foreign_key_check").fetchall())
    signed = check.execute(
        "SELECT COUNT(*) FROM human_adjudication WHERE decision=? AND authorized_scope=?",
        (DECISION, SCOPE),
    ).fetchone()[0]
    # `all_event` intentionally comprises current events and three historical events.
    all_event_count = check.execute("SELECT COUNT(*) FROM all_event").fetchone()[0]
    assessment_count = check.execute("SELECT COUNT(*) FROM event_assessment").fetchone()[0]
    missing_assessments = check.execute(
        "SELECT COUNT(*) FROM all_event e LEFT JOIN event_assessment a USING(event_id) "
        "WHERE a.event_id IS NULL"
    ).fetchone()[0]
    check.close()
    if integrity != "ok" or foreign_keys or signed != 11 or assessment_count != all_event_count or missing_assessments:
        raise RuntimeError("post-write validation failed")

    after_sha = sha256(DB)
    pointer["previous_sha256"] = pointer["sha256"]
    pointer["sha256"] = after_sha
    pointer["last_operation"] = "P1_RESTRICTED_EXTENDED_HUMAN_SIGNOFF_20261123"
    pointer["updated_utc"] = datetime.now(timezone.utc).isoformat()
    CURRENT.write_text(json.dumps(pointer, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    with AUDIT.open("w", encoding="utf-8") as handle:
        handle.write("event_id\tdecision_ids\tdecision\treviewer\treviewed_utc\tauthorized_scope\n")
        for row in rows:
            handle.write(
                f"{row['event_id']}\t{row['current_decision_ids']}\t{DECISION}\t{REVIEWER}\t"
                f"{reviewed_utc}\t{SCOPE}\n"
            )
    receipt = {
        "scope": "P1_RESTRICTED_EXTENDED_HUMAN_SIGNOFF",
        "approval": "啊涛通过审核。",
        "reviewer": REVIEWER,
        "reviewed_utc": reviewed_utc,
        "events_signed": [row["event_id"] for row in rows],
        "authorized_scope": SCOPE,
        "explicit_non_promotions": [
            "experimental_support_g6 remains false",
            "claim_support_g2 remains false",
            "structure_released remains N",
            "event_assessment remains P1_SOURCE_PENDING_G6 / NOT_ASSESSED",
            "no VERIFIED_CORE, Gold, training, or public A/B promotion",
        ],
        "before_sha256": before_sha,
        "after_sha256": after_sha,
        "backup": str(backup_path.relative_to(ROOT)),
        "audit": str(AUDIT.relative_to(ROOT)),
        "integrity_check": integrity,
        "foreign_key_violations": foreign_keys,
        "all_event_count": all_event_count,
        "event_assessment_count": assessment_count,
        "historical_event_count": 3,
        "missing_event_assessments": missing_assessments,
    }
    RECEIPT.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
