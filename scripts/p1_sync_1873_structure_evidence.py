"""Synchronize the approved 1,873 P1 routes without rewriting frozen Event rows.

The approved set is p1_source_review_current excluding ENZYME_ONLY records.
For an existing Event, this appends a P1 master dual-SMILES assertion and a
literal-original-PDF Claim.  For a missing Event, it keeps the same complete
payload in a candidate evidence queue, never inventing a source organism or a
positive Event.  The public v1 views expose only evidence-qualified positive
records; historical, negative and unresolved evidence remains separately
traceable.
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
import sqlite3
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
OUT = ROOT / "outputs/p1_formal_sync_1873_20261122"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def stable_id(prefix: str, *items: str) -> str:
    return prefix + hashlib.sha256("|".join(items).encode("utf-8")).hexdigest()[:20]


def table_digest(db: sqlite3.Connection, table: str) -> str:
    h = hashlib.sha256()
    for row in db.execute(f"SELECT * FROM {table} ORDER BY rowid"):
        h.update(json.dumps(list(row), ensure_ascii=False, separators=(",", ":")).encode() + b"\n")
    return h.hexdigest()


def schema(db: sqlite3.Connection) -> None:
    db.executescript("""
    CREATE TABLE IF NOT EXISTS p1_event_structure_assertion (
      assertion_id TEXT PRIMARY KEY,
      candidate_event_id TEXT NOT NULL,
      event_id TEXT REFERENCES event(event_id),
      candidate_id TEXT NOT NULL,
      route_sha256 TEXT NOT NULL REFERENCES p1_source_review_import(route_sha256),
      pmid TEXT NOT NULL,
      scientific_verdict TEXT NOT NULL,
      substrate_name TEXT NOT NULL,
      product_name TEXT NOT NULL,
      substrate_smiles TEXT NOT NULL,
      product_smiles TEXT NOT NULL,
      original_quote_sha256 TEXT NOT NULL,
      source_pdf_sha256 TEXT NOT NULL,
      assertion_scope TEXT NOT NULL CHECK(assertion_scope IN ('BOUND_EVENT','CANDIDATE_NO_EVENT')),
      structure_status TEXT NOT NULL,
      created_utc TEXT NOT NULL,
      UNIQUE(candidate_event_id, route_sha256)
    );
    CREATE INDEX IF NOT EXISTS p1_structure_assertion_event_idx ON p1_event_structure_assertion(event_id);

    CREATE TABLE IF NOT EXISTS p1_candidate_claim (
      candidate_claim_id TEXT PRIMARY KEY,
      candidate_event_id TEXT NOT NULL,
      candidate_id TEXT NOT NULL,
      route_sha256 TEXT NOT NULL REFERENCES p1_source_review_import(route_sha256),
      pmid TEXT NOT NULL,
      scientific_verdict TEXT NOT NULL,
      claim_role TEXT NOT NULL,
      reported_enzyme TEXT NOT NULL,
      reported_substrate TEXT NOT NULL,
      reported_product TEXT NOT NULL,
      exact_source_excerpt TEXT NOT NULL,
      source_location TEXT NOT NULL,
      original_quote_sha256 TEXT NOT NULL,
      source_pdf_sha256 TEXT NOT NULL,
      created_utc TEXT NOT NULL,
      UNIQUE(candidate_event_id, route_sha256)
    );

    CREATE TABLE IF NOT EXISTS p1_candidate_disposition (
      candidate_event_id TEXT PRIMARY KEY,
      candidate_id TEXT NOT NULL,
      route_sha256 TEXT NOT NULL REFERENCES p1_source_review_import(route_sha256),
      scientific_verdict TEXT NOT NULL,
      disposition TEXT NOT NULL,
      reason TEXT NOT NULL,
      next_action TEXT NOT NULL,
      created_utc TEXT NOT NULL
    );
    """)
    db.executescript("DROP VIEW IF EXISTS v1_event_structures_current;")
    db.executescript("""
    CREATE VIEW v1_event_structures_current AS
    SELECT e.event_id, e.reported_enzyme, e.source_organism,
           e.substrate_name, e.product_name,
           COALESCE(NULLIF(e.substrate_smiles,''), a.substrate_smiles) AS substrate_smiles_current,
           COALESCE(NULLIF(e.product_smiles,''), a.product_smiles) AS product_smiles_current,
           CASE WHEN a.assertion_id IS NULL THEN 'EVENT_ROW_ONLY' ELSE 'P1_VERSIONED_ASSERTION' END AS structure_provenance,
           a.assertion_id, a.scientific_verdict AS p1_scientific_verdict,
           a.original_quote_sha256, a.source_pdf_sha256
    FROM event e
    LEFT JOIN p1_event_structure_assertion a ON a.event_id=e.event_id
      AND a.assertion_scope='BOUND_EVENT';

    DROP VIEW IF EXISTS v1_p1_event_evidence_coverage;
    CREATE VIEW v1_p1_event_evidence_coverage AS
    SELECT a.event_id, a.candidate_event_id, a.candidate_id, a.pmid,
           a.scientific_verdict, a.substrate_name, a.product_name,
           a.substrate_smiles, a.product_smiles, a.original_quote_sha256,
           a.source_pdf_sha256,
           (SELECT b.claim_id FROM p1_formal_claim_binding b
            WHERE b.event_id=a.event_id AND b.route_sha256=a.route_sha256
              AND b.claim_kind='ORIGINAL_PDF' LIMIT 1) AS original_pdf_claim_id,
           CASE WHEN a.scientific_verdict IN ('VERIFIED','PARTIAL') THEN 1 ELSE 0 END AS positive_eligible
    FROM p1_event_structure_assertion a
    WHERE a.assertion_scope='BOUND_EVENT'
      AND EXISTS(SELECT 1 FROM p1_formal_claim_binding b WHERE b.event_id=a.event_id
                 AND b.route_sha256=a.route_sha256 AND b.claim_kind='ORIGINAL_PDF');

    DROP VIEW IF EXISTS v1_evidence_qualified_event;
    CREATE VIEW v1_evidence_qualified_event AS
    SELECT * FROM v1_p1_event_evidence_coverage
    WHERE positive_eligible=1;

    DROP VIEW IF EXISTS v1_p1_candidate_evidence_queue;
    CREATE VIEW v1_p1_candidate_evidence_queue AS
    SELECT q.candidate_event_id, q.candidate_id, q.scientific_verdict,
           q.disposition, q.reason, q.next_action,
           s.substrate_smiles, s.product_smiles, c.pmid, c.reported_enzyme,
           c.reported_substrate, c.reported_product, c.exact_source_excerpt,
           c.source_location, c.original_quote_sha256, c.source_pdf_sha256
    FROM p1_candidate_disposition q
    JOIN p1_event_structure_assertion s ON s.candidate_event_id=q.candidate_event_id
    JOIN p1_candidate_claim c ON c.candidate_event_id=q.candidate_event_id;
    """)


def role(verdict: str) -> str:
    return {
        "VERIFIED": "PRIMARY_DIRECT_CANDIDATE_PENDING_G6",
        "PARTIAL": "PRIMARY_PARTIAL_CONTEXT",
        "SECONDARY": "PRIMARY_SECONDARY_CONTEXT",
        "NEGATIVE": "PRIMARY_NEGATIVE_RESULT",
        "MISATTRIBUTED": "PRIMARY_MISATTRIBUTION",
        "UNRESOLVED": "PRIMARY_UNRESOLVED_CONTEXT",
    }[verdict]


def missing_disposition(verdict: str, external_status: str) -> tuple[str, str, str]:
    if verdict in {"NEGATIVE", "MISATTRIBUTED"}:
        return ("NONPOSITIVE_NO_EVENT_CREATED", "Original source is negative or misattributed; retain evidence without a positive Event.", "Keep in historical/nonpositive view.")
    if verdict == "SECONDARY":
        return ("SECONDARY_CONTEXT_NO_EVENT_CREATED", "Source context is secondary rather than direct catalysis.", "Seek direct experiment only if a future source is supplied.")
    if verdict == "UNRESOLVED":
        return ("UNRESOLVED_NO_EVENT_CREATED", "Original source cannot yet close the enzyme-substrate-product relationship.", "Resolve source experiment/identity before Event creation.")
    return ("TAXONOMY_OR_IDENTITY_PENDING", f"No current Event and external status={external_status}; do not infer source organism.", "Resolve source species with original paper or paper-linked external accession.")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    pointer = json.loads(CURRENT.read_text(encoding="utf-8"))
    db_path = ROOT / pointer["database"]
    before = sha256(db_path)
    if before != pointer["sha256"]:
        raise RuntimeError("current.json hash mismatch; another writer has changed the active library")
    backup = db_path.with_suffix(".before_p1_1873_structure_evidence.sqlite")
    if not backup.exists():
        shutil.copy2(db_path, backup)

    db = sqlite3.connect(db_path)
    db.execute("PRAGMA foreign_keys=ON")
    db.execute("PRAGMA busy_timeout=20000")
    old_event_digest = table_digest(db, "event")
    old_enzyme_digest = table_digest(db, "enzyme")
    old_claim_count = db.execute("SELECT COUNT(*) FROM evidence_claim").fetchone()[0]
    now = datetime.now(timezone.utc).isoformat()
    audit: list[dict[str, str]] = []
    counts = Counter()
    try:
        db.execute("BEGIN IMMEDIATE")
        schema(db)
        sql = """
        SELECT r.route_sha256,r.event_id,r.candidate_id,r.pmid,r.route_json,
               CASE WHEN e.event_id IS NULL THEN 0 ELSE 1 END AS event_exists
        FROM p1_source_review_current r
        LEFT JOIN event e ON e.event_id=r.event_id
        WHERE COALESCE(json_extract(r.route_json,'$.remediation_entity_coverage'),'')!='ENZYME_ONLY'
        ORDER BY r.event_id
        """
        rows = list(db.execute(sql))
        if len(rows) != 1873:
            raise RuntimeError(f"approved P1 scope changed: expected 1873, got {len(rows)}")
        for route_sha, event_id, candidate_id, pmid, route_json, event_exists in rows:
            route = json.loads(route_json)
            verdict = route["review"]["verdict"]
            excerpt = route.get("source_excerpt", "")
            pages = route.get("source_excerpt_pages", [])
            if not excerpt or not route.get("substrate_smiles") or not route.get("product_smiles"):
                raise RuntimeError(f"approved route lacks quote or dual SMILES: {event_id}")
            pdf_sha = route.get("quote_pdf_sha256", "")
            quote_sha = route.get("source_excerpt_sha256", "")
            assertion_id = stable_id("P1_STRUCT_", event_id, route_sha)
            scope = "BOUND_EVENT" if event_exists else "CANDIDATE_NO_EVENT"
            db.execute("""
                INSERT OR IGNORE INTO p1_event_structure_assertion
                VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)
            """, (assertion_id, event_id, event_id if event_exists else None, candidate_id,
                  route_sha, pmid, verdict, route["substrate"], route["product"],
                  route["substrate_smiles"], route["product_smiles"], quote_sha, pdf_sha,
                  scope, "P1_MASTER_DUAL_SMILES_ASSERTED", now))
            counts["structure_assertions"] += 1
            if event_exists:
                claim_id = stable_id("PCYP_P1_SRC_", event_id, quote_sha)
                exists = db.execute("SELECT 1 FROM evidence_claim WHERE claim_id=?", (claim_id,)).fetchone()
                if not exists:
                    location = f"PDF p.{pages[0] if pages else '?'}; SHA256 {pdf_sha}; {route['review']['locator']}"
                    db.execute("""
                    INSERT INTO evidence_claim
                    (claim_id,event_id,pmid,doi,title,evidence_type,claim_role,legacy_table,legacy_row_id,
                     reported_enzyme,reported_substrate,reported_product,v02_span_source,v02_source_location,v02_repair_status)
                    VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)
                    """, (claim_id,event_id,pmid,"","P1 literal original-source excerpt",
                          "ORIGINAL_PDF_EXACT_QUOTE",role(verdict),"P1_1907",candidate_id,
                          route["enzyme"],route["substrate"],route["product"],excerpt,location,
                          verdict+"; "+route["review"]["limitation"]))
                    counts["new_original_pdf_claims"] += 1
                db.execute("""
                    INSERT OR IGNORE INTO p1_formal_claim_binding
                    VALUES(?,?,?,?,?,?,?)
                    """, (claim_id,event_id,route_sha,"ORIGINAL_PDF",None,quote_sha,now))
                counts["bound_events"] += 1
                audit.append({"record_id":event_id,"action":"BOUND_EVENT_STRUCTURE_AND_ORIGINAL_PDF_CLAIM",
                              "verdict":verdict,"event_exists":"Y","claim_id":claim_id,
                              "disposition":"EVIDENCE_QUALIFIED" if verdict in {"VERIFIED","PARTIAL"} else "CONTEXT_ONLY"})
            else:
                claim_id = stable_id("PCYP_P1_CAND_", event_id, quote_sha)
                location = f"PDF p.{pages[0] if pages else '?'}; SHA256 {pdf_sha}; {route['review']['locator']}"
                db.execute("""
                    INSERT OR IGNORE INTO p1_candidate_claim
                    VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)
                    """, (claim_id,event_id,candidate_id,route_sha,pmid,verdict,role(verdict),
                          route["enzyme"],route["substrate"],route["product"],excerpt,location,
                          quote_sha,pdf_sha,now))
                disposition, reason, next_action = missing_disposition(verdict, route.get("external_support_status", ""))
                db.execute("""
                    INSERT OR REPLACE INTO p1_candidate_disposition
                    VALUES(?,?,?,?,?,?,?,?)
                    """, (event_id,candidate_id,route_sha,verdict,disposition,reason,next_action,now))
                counts["queued_candidates"] += 1
                counts["queue_" + disposition] += 1
                audit.append({"record_id":event_id,"action":"QUEUED_CANDIDATE_STRUCTURE_AND_SOURCE_CLAIM",
                              "verdict":verdict,"event_exists":"N","claim_id":claim_id,
                              "disposition":disposition})
        if table_digest(db, "event") != old_event_digest:
            raise RuntimeError("frozen/prior Event rows were changed")
        if table_digest(db, "enzyme") != old_enzyme_digest:
            raise RuntimeError("frozen/prior Enzyme rows were changed")
        if db.execute("PRAGMA foreign_key_check").fetchone():
            raise RuntimeError("foreign key violation")
        if db.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
            raise RuntimeError("integrity_check failed")
        db.commit()
    except Exception:
        db.rollback()
        raise
    finally:
        db.close()

    after = sha256(db_path)
    pointer["previous_sha256"] = before
    pointer["sha256"] = after
    pointer["last_operation"] = "P1_1873_VERSIONED_STRUCTURE_AND_EVIDENCE_SYNC"
    CURRENT.write_text(json.dumps(pointer, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (OUT / "P1_1873_STRUCTURE_EVIDENCE_AUDIT.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["record_id","action","verdict","event_exists","claim_id","disposition"], delimiter="\t")
        writer.writeheader(); writer.writerows(audit)
    receipt = {
        "approved_p1_routes": 1873, "excluded_enzyme_only_routes": 34,
        "counts": dict(counts), "db_before_sha256": before, "db_after_sha256": after,
        "backup": str(backup), "event_rows_unchanged": True, "enzyme_rows_unchanged": True,
        "evidence_claim_count_before": old_claim_count,
        "integrity_check": "ok", "foreign_key_violations": 0,
        "rule": "No new Event is created by this synchronizer; missing Events remain explicit candidates.",
    }
    (OUT / "P1_1873_STRUCTURE_EVIDENCE_SUMMARY.json").write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, ensure_ascii=False))


if __name__ == "__main__":
    main()
