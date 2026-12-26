"""Sync P450RDB source rows and validated original-PDF evidence into v1.0.

The source layer is separate from formal CatalyticEvent/EvidenceClaim. It keeps
all external rows and adds only verbatim-replay-validated original evidence.
Repeated runs are append-only for evidence and idempotent for raw source rows.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import os
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import p450rdb_newpdf_review_runner as review

CURRENT = ROOT / "data/curation/publication_v1/current.json"
SOURCE = Path("/Users/yangliantao/Desktop/p450rdb/1. Reactions.csv")
RECEIPT = ROOT / "work/p450rdb_newpdf_20261118/P450RDB_SOURCE_LAYER_SYNC.json"
FROZEN = ("event", "evidence_claim", "enzyme", "formal_reference_sequence", "genome_event_link", "review_decision")


def sha_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def canonical(value) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def table_digest(db: sqlite3.Connection, table: str) -> tuple[int, str]:
    h = hashlib.sha256()
    n = 0
    for row in db.execute(f'SELECT * FROM "{table}" ORDER BY rowid'):
        h.update(canonical(list(row)).encode("utf-8"))
        h.update(b"\n")
        n += 1
    return n, h.hexdigest()


def ensure_schema(db: sqlite3.Connection) -> None:
    schema = """
    CREATE TABLE IF NOT EXISTS p450rdb_external_source (
      source_row_id TEXT PRIMARY KEY,
      source_database TEXT NOT NULL CHECK(source_database='P450RDB'),
      source_csv_sha256 TEXT NOT NULL,
      raw_row_sha256 TEXT NOT NULL,
      raw_row_json TEXT NOT NULL,
      species_scope TEXT NOT NULL,
      reported_enzyme TEXT,
      reported_species TEXT,
      reported_pmid TEXT,
      reported_doi TEXT,
      reported_title TEXT,
      source_layer TEXT NOT NULL CHECK(source_layer='EXTERNAL_DATABASE'),
      formal_admission TEXT NOT NULL CHECK(formal_admission='N')
    );
    CREATE TABLE IF NOT EXISTS p450rdb_original_evidence (
      evidence_version_sha256 TEXT PRIMARY KEY,
      source_row_id TEXT NOT NULL REFERENCES p450rdb_external_source(source_row_id),
      document_key TEXT NOT NULL,
      pdf_path TEXT NOT NULL,
      pdf_sha256 TEXT NOT NULL,
      pdf_page INTEGER,
      verbatim_quote TEXT NOT NULL,
      scientific_verdict TEXT NOT NULL,
      scientific_basis TEXT NOT NULL,
      reviewer_type TEXT NOT NULL CHECK(reviewer_type='AI_SOURCE_REVIEW'),
      human_verdict TEXT NOT NULL CHECK(human_verdict=''),
      formal_admission TEXT NOT NULL CHECK(formal_admission='N'),
      review_json TEXT NOT NULL,
      review_file_path TEXT NOT NULL,
      review_file_sha256 TEXT NOT NULL,
      imported_utc TEXT NOT NULL
    );
    CREATE INDEX IF NOT EXISTS p450rdb_original_evidence_source_idx ON p450rdb_original_evidence(source_row_id);
    CREATE VIEW IF NOT EXISTS p450rdb_source_projection AS
    SELECT s.source_row_id,s.species_scope,s.reported_enzyme,s.reported_species,
           s.reported_pmid,s.reported_doi,s.reported_title,
           COUNT(e.evidence_version_sha256) AS evidence_versions,
           CASE
             WHEN SUM(CASE WHEN e.scientific_verdict IN ('MISATTRIBUTED','NEGATIVE') THEN 1 ELSE 0 END)>0
                  THEN 'CONFLICT_OR_NEGATIVE_REVIEW'
             WHEN SUM(CASE WHEN e.scientific_verdict='DIRECT_SUPPORTED' THEN 1 ELSE 0 END)>0
                  THEN 'ORIGINAL_DIRECT_CANDIDATE'
             WHEN COUNT(e.evidence_version_sha256)>0 THEN 'ORIGINAL_CONTEXT_ONLY'
             ELSE 'EXTERNAL_DATABASE_SUPPORT_ONLY'
           END AS evidence_route,
           'N' AS formal_admission
    FROM p450rdb_external_source s
    LEFT JOIN p450rdb_original_evidence e ON e.source_row_id=s.source_row_id
    GROUP BY s.source_row_id;
    """
    for statement in schema.split(";"):
        if statement.strip():
            db.execute(statement)


def main() -> None:
    pointer = json.loads(CURRENT.read_text())
    dbpath = ROOT / pointer["database"]
    before_db_sha = sha_file(dbpath)
    if before_db_sha != pointer["sha256"]:
        raise RuntimeError("Active DB hash differs from current.json; refuse unsynchronized write")
    source_sha = sha_file(SOURCE)
    with SOURCE.open(encoding="latin-1", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 3849
    in_zip_source_ids = {item["source_id"] for _, _, source_rows in review.jobs() for item in source_rows}

    # Validate each completed paper against its PDF before opening a DB write.
    validated = []
    for key, manifest, expected_rows in review.jobs():
        path = review.output(key)
        ok, _ = review.valid(key, manifest, expected_rows, path)
        if not ok:
            continue
        file_sha = sha_file(path)
        for line in path.read_text().splitlines():
            if line.strip():
                validated.append((json.loads(line), manifest, path, file_sha))

    db = sqlite3.connect(dbpath, timeout=15)
    try:
        db.execute("PRAGMA foreign_keys=ON")
        db.execute("PRAGMA busy_timeout=15000")
        old_frozen = {name: table_digest(db, name) for name in FROZEN}
        db.execute("BEGIN IMMEDIATE")
        ensure_schema(db)
        added_source = 0
        for n, row in enumerate(rows, 1):
            sid = f"P450RDB:{n}"
            if sid not in in_zip_source_ids:
                continue
            raw = canonical(row)
            raw_sha = hashlib.sha256(raw.encode()).hexdigest()
            previous = db.execute("SELECT raw_row_sha256,source_csv_sha256 FROM p450rdb_external_source WHERE source_row_id=?", (sid,)).fetchone()
            if previous:
                if previous != (raw_sha, source_sha):
                    raise RuntimeError(f"Source row changed: {sid}; explicit versioning required")
                continue
            db.execute("""INSERT INTO p450rdb_external_source VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                       (sid, "P450RDB", source_sha, raw_sha, raw,
                        (row.get("Species") or "").strip(), (row.get("Symbol") or "").strip(),
                        (row.get("Species name") or "").strip(), (row.get("PMID") or "").strip(),
                        (row.get("DOI") or "").strip(), (row.get("Title") or "").strip(),
                        "EXTERNAL_DATABASE", "N"))
            added_source += 1
        added_evidence = 0
        for item, manifest, path, file_sha in validated:
            payload = canonical(item)
            version_sha = hashlib.sha256((item["document_key"] + "\n" + item["source_id"] + "\n" + payload).encode()).hexdigest()
            if db.execute("SELECT 1 FROM p450rdb_original_evidence WHERE evidence_version_sha256=?", (version_sha,)).fetchone():
                continue
            db.execute("""INSERT INTO p450rdb_original_evidence VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                       (version_sha, item["source_id"], item["document_key"], manifest["pdf_path"],
                        item["pdf_sha256"], item["pdf_page"], item["verbatim_pdf_excerpt"],
                        item["scientific_verdict"], item["scientific_basis"], item["reviewer_type"],
                        item["human_verdict"], item["formal_admission"], payload,
                        str(path), file_sha, dt.datetime.now(dt.timezone.utc).isoformat()))
            added_evidence += 1
        after_frozen = {name: table_digest(db, name) for name in FROZEN}
        if old_frozen != after_frozen:
            raise RuntimeError("Frozen formal table rows changed; aborting")
        violations = db.execute("PRAGMA foreign_key_check").fetchall()
        if violations:
            raise RuntimeError(f"Foreign key violations: {violations[:3]}")
        db.commit()
        integrity = db.execute("PRAGMA integrity_check").fetchone()[0]
        if integrity != "ok":
            raise RuntimeError(f"SQLite integrity_check={integrity}")
        counts = dict(db.execute("SELECT evidence_route,COUNT(*) FROM p450rdb_source_projection GROUP BY evidence_route").fetchall())
        evidence_count = db.execute("SELECT COUNT(*) FROM p450rdb_original_evidence").fetchone()[0]
    except Exception:
        db.rollback()
        raise
    finally:
        db.close()
    after_db_sha = sha_file(dbpath)
    pointer["sha256"] = after_db_sha
    pointer["last_operation"] = "P450RDB_EXTERNAL_SOURCE_AND_ORIGINAL_EVIDENCE_SYNC"
    tmp = CURRENT.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(pointer, ensure_ascii=False, indent=2) + "\n")
    os.replace(tmp, CURRENT)
    receipt = {
        "database": str(dbpath), "before_sha256": before_db_sha, "after_sha256": after_db_sha,
        "source_csv_path": str(SOURCE), "source_csv_sha256": source_sha,
        "source_rows_in_uploaded_zip_scope": len(in_zip_source_ids), "source_rows_added": added_source,
        "validated_original_evidence_items_seen": len(validated),
        "original_evidence_versions_added": added_evidence,
        "original_evidence_versions_total": evidence_count,
        "projection_counts": counts, "frozen_tables_before_after_equal": True,
        "foreign_key_violations": 0, "integrity_check": integrity,
        "formal_event_claim_written": 0, "utc": dt.datetime.now(dt.timezone.utc).isoformat(),
    }
    temp = RECEIPT.with_suffix(".json.tmp")
    temp.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n")
    os.replace(temp, RECEIPT)
    print(json.dumps(receipt, ensure_ascii=False))


if __name__ == "__main__":
    main()
