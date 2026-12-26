#!/usr/bin/env python3
"""Materialize the current, non-destructive Event evidence-coverage layer.

This is deliberately a consolidation job, not a second extraction pipeline.
It uses the already stored original-PDF Claims, legacy source spans, P1/P450RDB
formal bindings, and external-database Claims.  It never rewrites an Event,
Claim, Gold/G6 decision, training record, or human verdict.

For every active Event it stores a versioned coverage row.  An Event without a
stored original source and without an exact external corroboration remains an
explicit unresolved-source record; absence is not converted into a positive
Claim.  The job is idempotent for a given database content hash.
"""
from __future__ import annotations

import csv
import fcntl
import hashlib
import json
import os
import shutil
import sqlite3
import sys
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
STATE_DIR = ROOT / "work" / "final_state_closure"
OUT_DIR = ROOT / "outputs" / "final_state_closure_20261130"


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def stable_sha(value: object) -> str:
    return hashlib.sha256(
        json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def ensure_schema(db: sqlite3.Connection) -> None:
    db.executescript(
        """
        CREATE TABLE IF NOT EXISTS event_evidence_coverage_snapshot (
          snapshot_id TEXT PRIMARY KEY,
          event_id TEXT NOT NULL REFERENCES event(event_id),
          source_db_sha256 TEXT NOT NULL,
          original_claim_count INTEGER NOT NULL,
          exact_original_claim_count INTEGER NOT NULL,
          legacy_source_span_claim_count INTEGER NOT NULL,
          external_claim_count INTEGER NOT NULL,
          p1_original_binding_count INTEGER NOT NULL,
          p450_original_binding_count INTEGER NOT NULL,
          p1_external_binding_count INTEGER NOT NULL,
          official_event_evidence_tier TEXT,
          source_state TEXT NOT NULL,
          external_state TEXT NOT NULL,
          coverage_state TEXT NOT NULL,
          limitation TEXT NOT NULL,
          provenance_json TEXT NOT NULL,
          created_utc TEXT NOT NULL,
          UNIQUE(event_id, source_db_sha256)
        );
        CREATE INDEX IF NOT EXISTS event_evidence_coverage_event_idx
          ON event_evidence_coverage_snapshot(event_id, created_utc);

        DROP VIEW IF EXISTS v1_event_evidence_coverage_current;
        CREATE VIEW v1_event_evidence_coverage_current AS
        SELECT s.*
        FROM event_evidence_coverage_snapshot s
        JOIN (
          SELECT event_id, MAX(created_utc) AS created_utc
          FROM event_evidence_coverage_snapshot
          GROUP BY event_id
        ) latest ON latest.event_id=s.event_id AND latest.created_utc=s.created_utc;
        """
    )


def main() -> int:
    STATE_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    lock_path = STATE_DIR / "RUN.lock"
    with lock_path.open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print("A final-state closure process is already running.", file=sys.stderr)
            return 75

        started = datetime.now(timezone.utc).isoformat()
        lock.seek(0)
        lock.truncate(0)
        lock.write(str(os.getpid()))
        lock.flush()
        write_json(STATE_DIR / "PROGRESS.json", {
            "state": "RUNNING", "pid": os.getpid(), "started_utc": started,
            "purpose": "Map existing evidence and external corroboration; do not re-extract source text.",
        })

        pointer = json.loads(CURRENT.read_text(encoding="utf-8"))
        db_path = ROOT / pointer["database"]
        before_sha = digest(db_path)
        if before_sha != pointer["sha256"]:
            raise RuntimeError("current.json does not match the active SQLite hash; another write must be reconciled first")

        backup_dir = STATE_DIR / "backups"
        backup_dir.mkdir(parents=True, exist_ok=True)
        backup = backup_dir / f"before_final_state_closure_{before_sha[:12]}.sqlite"
        if not backup.exists():
            shutil.copy2(db_path, backup)

        db = sqlite3.connect(db_path, timeout=30)
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA foreign_keys=ON")
        db.execute("PRAGMA busy_timeout=30000")
        now = datetime.now(timezone.utc).isoformat()
        rows_for_output: list[dict[str, object]] = []
        try:
            db.execute("BEGIN IMMEDIATE")
            ensure_schema(db)
            query = """
            WITH original_claim AS (
              SELECT event_id,
                     COUNT(*) AS n,
                     SUM(CASE WHEN evidence_type='ORIGINAL_PDF_EXACT_QUOTE'
                               AND COALESCE(TRIM(v02_span_source),'')<>'' THEN 1 ELSE 0 END) AS exact_n,
                     SUM(CASE WHEN evidence_type IN ('In vitro','In vivo')
                               AND COALESCE(TRIM(v02_span_source),'')<>'' THEN 1 ELSE 0 END) AS legacy_n
              FROM evidence_claim
              WHERE evidence_type='ORIGINAL_PDF_EXACT_QUOTE' OR evidence_type IN ('In vitro','In vivo')
              GROUP BY event_id
            ), external_claim AS (
              SELECT event_id, COUNT(*) AS n
              FROM evidence_claim
              WHERE evidence_type LIKE 'EXTERNAL_DATABASE%'
              GROUP BY event_id
            ), p1 AS (
              SELECT event_id,
                     SUM(CASE WHEN claim_kind='ORIGINAL_PDF' THEN 1 ELSE 0 END) AS original_n,
                     SUM(CASE WHEN claim_kind LIKE 'EXTERNAL%' THEN 1 ELSE 0 END) AS external_n
              FROM p1_formal_claim_binding GROUP BY event_id
            ), p450 AS (
              SELECT event_id, COUNT(*) AS original_n
              FROM p450rdb_original_claim_bridge GROUP BY event_id
            )
            SELECT e.event_id,e.reported_enzyme,e.source_organism,e.substrate_name,e.product_name,
                   e.evidence_tier,
                   COALESCE(o.n,0) original_n,COALESCE(o.exact_n,0) exact_n,COALESCE(o.legacy_n,0) legacy_n,
                   COALESCE(x.n,0) external_n,COALESCE(p.original_n,0) p1_original_n,
                   COALESCE(p.external_n,0) p1_external_n,COALESCE(r.original_n,0) p450_original_n
            FROM event e
            LEFT JOIN original_claim o ON o.event_id=e.event_id
            LEFT JOIN external_claim x ON x.event_id=e.event_id
            LEFT JOIN p1 p ON p.event_id=e.event_id
            LEFT JOIN p450 r ON r.event_id=e.event_id
            ORDER BY e.event_id
            """
            all_rows = list(db.execute(query))
            for row in all_rows:
                original_n = row["original_n"]
                external_n = row["external_n"]
                if original_n:
                    source_state = "ORIGINAL_SOURCE_CLAIM_PRESENT"
                else:
                    source_state = "UNRESOLVED_SOURCE_NO_FORMAL_ORIGINAL_CLAIM"
                if external_n:
                    external_state = "EXACT_EXTERNAL_DATABASE_CORROBORATION_PRESENT"
                else:
                    external_state = "NO_EXACT_EXTERNAL_DATABASE_CLAIM_CURRENTLY_BOUND"
                if original_n:
                    coverage_state = "SOURCE_COVERED"
                    limitation = "Original source claim exists; claim role and evidence tier remain authoritative."
                elif external_n:
                    coverage_state = "EXTERNAL_CORROBORATION_WITH_UNRESOLVED_SOURCE"
                    limitation = "External database corroboration is retained separately and is not direct original-source proof."
                else:
                    coverage_state = "UNRESOLVED_SOURCE_AND_EXTERNAL_GAP"
                    limitation = "No stored formal original-source Claim or exact external-database Claim; no positive inference made."
                provenance = {
                    "p1_original_bindings": row["p1_original_n"],
                    "p450rdb_original_bindings": row["p450_original_n"],
                    "p1_external_bindings": row["p1_external_n"],
                    "exact_original_claims": row["exact_n"],
                    "legacy_source_span_claims": row["legacy_n"],
                }
                payload = {
                    "event_id": row["event_id"], "source_db_sha256": before_sha,
                    "original_claim_count": original_n, "exact_original_claim_count": row["exact_n"],
                    "legacy_source_span_claim_count": row["legacy_n"], "external_claim_count": external_n,
                    "p1_original_binding_count": row["p1_original_n"],
                    "p450_original_binding_count": row["p450_original_n"],
                    "p1_external_binding_count": row["p1_external_n"],
                    "official_event_evidence_tier": row["evidence_tier"], "source_state": source_state,
                    "external_state": external_state, "coverage_state": coverage_state,
                    "limitation": limitation, "provenance_json": provenance,
                }
                snapshot_id = "COVERAGE_" + stable_sha(payload)[:24]
                db.execute(
                    """INSERT OR IGNORE INTO event_evidence_coverage_snapshot
                    (snapshot_id,event_id,source_db_sha256,original_claim_count,exact_original_claim_count,
                     legacy_source_span_claim_count,external_claim_count,p1_original_binding_count,
                     p450_original_binding_count,p1_external_binding_count,official_event_evidence_tier,
                     source_state,external_state,coverage_state,limitation,provenance_json,created_utc)
                    VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                    (snapshot_id, row["event_id"], before_sha, original_n, row["exact_n"], row["legacy_n"], external_n,
                     row["p1_original_n"], row["p450_original_n"], row["p1_external_n"], row["evidence_tier"],
                     source_state, external_state, coverage_state, limitation,
                     json.dumps(provenance, ensure_ascii=False, sort_keys=True), now),
                )
                rows_for_output.append({
                    "event_id": row["event_id"], "reported_enzyme": row["reported_enzyme"],
                    "source_organism": row["source_organism"], "substrate_name": row["substrate_name"],
                    "product_name": row["product_name"], "official_event_evidence_tier": row["evidence_tier"],
                    **payload,
                })
            bad_fk = list(db.execute("PRAGMA foreign_key_check"))
            integrity = db.execute("PRAGMA integrity_check").fetchone()[0]
            if bad_fk or integrity != "ok":
                raise RuntimeError(f"database validation failed: integrity={integrity}, fk={len(bad_fk)}")
            db.commit()
        except Exception:
            db.rollback()
            raise
        finally:
            db.close()

        after_sha = digest(db_path)
        pointer["previous_sha256"] = before_sha
        pointer["sha256"] = after_sha
        pointer["last_operation"] = "FINAL_STATE_EVIDENCE_COVERAGE_CONSOLIDATION_20261130"
        pointer["updated_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(CURRENT, pointer)

        fieldnames = list(rows_for_output[0]) if rows_for_output else ["event_id"]
        with (OUT_DIR / "EVENT_EVIDENCE_COVERAGE.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows_for_output)
        counts: dict[str, int] = {}
        for row in rows_for_output:
            counts[row["coverage_state"]] = counts.get(row["coverage_state"], 0) + 1
        summary = {
            "purpose": "Consolidate existing evidence only; no source re-extraction and no synthetic claims.",
            "started_utc": started, "finished_utc": datetime.now(timezone.utc).isoformat(),
            "active_database": str(db_path.relative_to(ROOT)), "db_before_sha256": before_sha,
            "db_after_sha256": after_sha, "event_count": len(rows_for_output),
            "coverage_state_counts": counts, "integrity_check": "ok", "foreign_key_violations": 0,
            "backup": str(backup.relative_to(ROOT)),
        }
        write_json(OUT_DIR / "SUMMARY.json", summary)
        write_json(STATE_DIR / "PROGRESS.json", {"state": "COMPLETED", **summary})
        print(json.dumps(summary, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
