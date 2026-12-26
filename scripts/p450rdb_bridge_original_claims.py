"""Attach ZIP original-source excerpts to admitted plant Events as Claims.

This preserves negative, secondary and unresolved evidence roles; it never
promotes an Event to Verified Core. Existing frozen Event rows are unchanged.
"""
import datetime as dt
import hashlib
import json
import os
import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
RECEIPT = ROOT / "work/p450rdb_newpdf_20261118/P450RDB_ORIGINAL_CLAIM_BRIDGE.json"


def sha_file(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def old_digest(db, table):
    limit = db.execute(f"SELECT COALESCE(MAX(rowid),0) FROM {table}").fetchone()[0]
    h = hashlib.sha256()
    for row in db.execute(f"SELECT * FROM {table} WHERE rowid<=? ORDER BY rowid", (limit,)):
        h.update(json.dumps(list(row), ensure_ascii=False, separators=(",", ":")).encode() + b"\n")
    return limit, h.hexdigest()


def check_old(db, table, prior):
    limit, expected = prior
    h = hashlib.sha256()
    for row in db.execute(f"SELECT * FROM {table} WHERE rowid<=? ORDER BY rowid", (limit,)):
        h.update(json.dumps(list(row), ensure_ascii=False, separators=(",", ":")).encode() + b"\n")
    if h.hexdigest() != expected:
        raise RuntimeError(f"Old {table} rows changed")


def frozen_event_digest(db):
    h = hashlib.sha256()
    for row in db.execute("SELECT * FROM event WHERE COALESCE(source_event_version,'')!='v1.0_P450RDB_ZIP' ORDER BY rowid"):
        h.update(json.dumps(list(row), ensure_ascii=False, separators=(",", ":")).encode() + b"\n")
    return h.hexdigest()


def as_text(value):
    if isinstance(value, list):
        return "; ".join(str(x) for x in value)
    return str(value or "")


def main():
    pointer = json.loads(CURRENT.read_text())
    path = ROOT / pointer["database"]
    before = sha_file(path)
    if before != pointer["sha256"]:
        raise RuntimeError("Active DB differs from current.json")
    db = sqlite3.connect(path, timeout=20)
    db.execute("PRAGMA foreign_keys=ON")
    snapshots = {t: old_digest(db, t) for t in ("evidence_claim", "enzyme", "review_decision")}
    prior_frozen_events = frozen_event_digest(db)
    added = 0
    try:
        db.execute("BEGIN IMMEDIATE")
        db.execute("""CREATE TABLE IF NOT EXISTS p450rdb_original_claim_bridge (
          evidence_version_sha256 TEXT PRIMARY KEY REFERENCES p450rdb_original_evidence(evidence_version_sha256),
          claim_id TEXT NOT NULL UNIQUE REFERENCES evidence_claim(claim_id),
          event_id TEXT NOT NULL REFERENCES event(event_id),
          claim_role TEXT NOT NULL,
          original_evidence_sha256 TEXT NOT NULL,
          created_utc TEXT NOT NULL
        )""")
        query = """SELECT e.evidence_version_sha256,e.source_row_id,e.pdf_sha256,e.pdf_page,
                          e.verbatim_quote,e.scientific_verdict,e.review_json,l.event_id,s.raw_row_json
                   FROM p450rdb_original_evidence e
                   JOIN p450rdb_zip_formal_link l ON l.source_row_id=e.source_row_id
                   JOIN p450rdb_external_source s ON s.source_row_id=e.source_row_id
                   ORDER BY e.rowid"""
        for version, sid, pdf_sha, page, quote, verdict, review_json, event_id, raw_json in db.execute(query):
            if db.execute("SELECT 1 FROM p450rdb_original_claim_bridge WHERE evidence_version_sha256=?", (version,)).fetchone():
                continue
            original = json.loads(review_json)
            raw = json.loads(raw_json)
            claim_id = "PCYP_P450RDB_SRC_" + version[:16]
            role = {
                "DIRECT_SUPPORTED": "SUPPORTS_REPORTED_REACTION_PENDING_G6",
                "FUNCTIONAL_ONLY": "FUNCTIONAL_CONTEXT_ONLY",
                "SECONDARY_ONLY": "SECONDARY_SOURCE_ONLY",
                "NEGATIVE": "NEGATIVE_RESULT",
                "MISATTRIBUTED": "CONTRADICTS_REPORTED_REACTION",
                "UNRESOLVED": "UNRESOLVED_ORIGINAL_CONTEXT",
            }[verdict]
            location = f"PDF p.{page}; SHA256 {pdf_sha}; source {sid}; evidence version {version}"
            db.execute("""INSERT INTO evidence_claim
              (claim_id,event_id,pmid,doi,title,evidence_type,claim_role,legacy_table,legacy_row_id,
               reported_enzyme,reported_substrate,reported_product,v02_span_source,v02_source_location,v02_repair_status)
              VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
              (claim_id,event_id,original.get("pmid") or raw.get("PMID",""),
               original.get("doi") or raw.get("DOI",""),raw.get("Title",""),
               "ORIGINAL_PDF_AI_SOURCE_EXTRACTION",role,"P450RDB",sid,
               as_text(original.get("enzyme") or raw.get("Symbol","")),
               as_text(original.get("substrates")),as_text(original.get("products")),
               quote,location,verdict + "; " + as_text(original.get("specific_gap"))))
            db.execute("""INSERT INTO p450rdb_original_claim_bridge VALUES (?,?,?,?,?,?)""",
                       (version,claim_id,event_id,role,hashlib.sha256((quote or "").encode()).hexdigest(),
                        dt.datetime.now(dt.timezone.utc).isoformat()))
            added += 1
        # Only newly appended v1 Event rows can update their claim counts.
        db.execute("""UPDATE event SET claim_count=(SELECT COUNT(*) FROM evidence_claim c WHERE c.event_id=event.event_id)
                      WHERE source_event_version='v1.0_P450RDB_ZIP'""")
        for table, prior in snapshots.items():
            check_old(db, table, prior)
        if frozen_event_digest(db) != prior_frozen_events:
            raise RuntimeError("Frozen pre-existing Event rows changed")
        if db.execute("PRAGMA foreign_key_check").fetchone():
            raise RuntimeError("Foreign key violation")
        db.commit()
        integrity = db.execute("PRAGMA integrity_check").fetchone()[0]
        if integrity != "ok":
            raise RuntimeError(integrity)
        total = db.execute("SELECT COUNT(*) FROM p450rdb_original_claim_bridge").fetchone()[0]
    except Exception:
        db.rollback()
        raise
    finally:
        db.close()
    after = sha_file(path)
    pointer["sha256"] = after
    pointer["last_operation"] = "P450RDB_ZIP_ORIGINAL_EXCERPTS_BRIDGED_TO_CLAIMS"
    tmp = CURRENT.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(pointer,ensure_ascii=False,indent=2)+"\n")
    os.replace(tmp,CURRENT)
    result = {"before_sha256":before,"after_sha256":after,"claims_added":added,
              "original_source_claims_total":total,"formal_grade_promotions":0,
              "foreign_key_violations":0,"integrity_check":integrity}
    tmp = RECEIPT.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n")
    os.replace(tmp,RECEIPT)
    print(json.dumps(result,ensure_ascii=False))


if __name__ == "__main__":
    main()
