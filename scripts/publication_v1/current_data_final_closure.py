#!/usr/bin/env python3
"""One-pass, non-destructive final-state consolidation for current PCYPCatDB data.

Scope:
* reads existing P1/P450RDB/888 evidence and frozen A/B1/B2/B3/NEG/UNRES grades;
* checks the genuine no-source/no-external Event gap against the local P450RDB
  snapshot by exact PMID + enzyme + species + directed-pair matching;
* materializes Event, fact, and audit state ledgers without re-extracting PDFs;
* retains UNRES and HOLD as explicit states rather than promoting them.

It does not edit frozen Event chemistry, Gold/G6, training data, or human
verdicts.  An external listing is always marked as corroboration, never as
direct primary-source proof.
"""
from __future__ import annotations

import csv
import fcntl
import hashlib
import json
import os
import re
import shutil
import sqlite3
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
MASTER = Path("/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_MASTER_FROZEN_20261127/PCYPCatDB_MASTER_TABLE_20261130_R6_V3_5.tsv")
STATE = ROOT / "work" / "current_data_final_closure"
OUT = ROOT / "outputs" / "current_data_final_closure_20261130"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for part in iter(lambda: handle.read(1 << 20), b""):
            h.update(part)
    return h.hexdigest()


def stable_id(prefix: str, *items: str) -> str:
    return prefix + hashlib.sha256("|".join(items).encode("utf-8")).hexdigest()[:24]


def normalize(value: str | None) -> str:
    return re.sub(r"[^a-z0-9]", "", (value or "").lower())


def binomial(value: str | None) -> str:
    words = re.findall(r"[A-Za-z]+", value or "")
    return " ".join(words[:2]).lower()


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def ensure_schema(db: sqlite3.Connection) -> None:
    db.executescript("""
    CREATE TABLE IF NOT EXISTS final_external_match_result (
      result_id TEXT PRIMARY KEY,
      batch_id TEXT NOT NULL,
      event_id TEXT NOT NULL REFERENCES event(event_id),
      source_row_id TEXT,
      match_status TEXT NOT NULL,
      match_basis TEXT NOT NULL,
      claim_id TEXT REFERENCES evidence_claim(claim_id),
      limitation TEXT NOT NULL,
      created_utc TEXT NOT NULL,
      UNIQUE(batch_id,event_id)
    );
    CREATE INDEX IF NOT EXISTS final_external_match_event_idx ON final_external_match_result(event_id);

    CREATE TABLE IF NOT EXISTS final_event_state_snapshot (
      snapshot_id TEXT PRIMARY KEY,
      batch_id TEXT NOT NULL,
      event_id TEXT NOT NULL REFERENCES event(event_id),
      frozen_policy_grade TEXT,
      record_type TEXT,
      original_claim_count INTEGER NOT NULL,
      exact_original_claim_count INTEGER NOT NULL,
      external_claim_count INTEGER NOT NULL,
      p1_claim_count INTEGER NOT NULL,
      p450rdb_claim_count INTEGER NOT NULL,
      fact_binding_count INTEGER NOT NULL,
      assessment_state TEXT,
      positive_disposition TEXT,
      public_candidate INTEGER NOT NULL,
      source_state TEXT NOT NULL,
      external_state TEXT NOT NULL,
      final_state TEXT NOT NULL,
      limitation TEXT NOT NULL,
      created_utc TEXT NOT NULL,
      UNIQUE(batch_id,event_id)
    );
    CREATE INDEX IF NOT EXISTS final_event_state_event_idx ON final_event_state_snapshot(event_id);

    CREATE TABLE IF NOT EXISTS final_fact_state_snapshot (
      snapshot_id TEXT PRIMARY KEY,
      batch_id TEXT NOT NULL,
      fact_id TEXT NOT NULL REFERENCES ai_fact_candidate(fact_id),
      document_key TEXT,
      current_disposition TEXT,
      current_evidence_grade TEXT,
      claim_binding_count INTEGER NOT NULL,
      mapping_state TEXT NOT NULL,
      limitation TEXT NOT NULL,
      created_utc TEXT NOT NULL,
      UNIQUE(batch_id,fact_id)
    );
    CREATE INDEX IF NOT EXISTS final_fact_state_fact_idx ON final_fact_state_snapshot(fact_id);

    CREATE TABLE IF NOT EXISTS final_open_audit_snapshot (
      audit_id TEXT PRIMARY KEY,
      batch_id TEXT NOT NULL,
      audit_scope TEXT NOT NULL,
      record_key TEXT NOT NULL,
      status TEXT NOT NULL,
      finding TEXT NOT NULL,
      required_resolution TEXT NOT NULL,
      created_utc TEXT NOT NULL,
      UNIQUE(batch_id,audit_scope,record_key)
    );
    """)


def main() -> int:
    STATE.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    with (STATE / "RUN.lock").open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print("current_data_final_closure is already running", file=sys.stderr)
            return 75
        lock.seek(0); lock.truncate(0); lock.write(str(os.getpid())); lock.flush()
        started = datetime.now(timezone.utc).isoformat()
        write_json(STATE / "PROGRESS.json", {"state": "RUNNING", "pid": os.getpid(), "started_utc": started})

        pointer = json.loads(CURRENT.read_text(encoding="utf-8"))
        db_path = ROOT / pointer["database"]
        before = sha256(db_path)
        if before != pointer["sha256"]:
            raise RuntimeError("active database hash differs from current.json; refusing concurrent or stale write")
        master_sha = sha256(MASTER)
        with MASTER.open(encoding="utf-8-sig", newline="") as handle:
            master_rows = list(csv.DictReader(handle, delimiter="\t"))
        if len(master_rows) != 2949:
            raise RuntimeError(f"unexpected frozen-master count: {len(master_rows)}")
        master_by_event = {row["Linked_Event_IDs"].strip(): row for row in master_rows}
        batch_id = stable_id("FINAL_STATE_", before, master_sha)
        backup_dir = STATE / "backups"; backup_dir.mkdir(exist_ok=True)
        backup = backup_dir / f"before_{batch_id}.sqlite"
        if not backup.exists():
            shutil.copy2(db_path, backup)

        db = sqlite3.connect(db_path, timeout=30)
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA foreign_keys=ON")
        db.execute("PRAGMA busy_timeout=30000")
        now = datetime.now(timezone.utc).isoformat()
        result_counts: Counter[str] = Counter()
        external_counts: Counter[str] = Counter()
        fact_counts: Counter[str] = Counter()
        try:
            db.execute("BEGIN IMMEDIATE")
            ensure_schema(db)

            # Events with neither a formal original-source Claim nor an existing exact external Claim.
            gap_rows = list(db.execute("""
              WITH original AS (
                SELECT DISTINCT event_id FROM evidence_claim
                WHERE evidence_type='ORIGINAL_PDF_EXACT_QUOTE' OR evidence_type IN ('In vitro','In vivo')
              ), ext AS (
                SELECT DISTINCT event_id FROM evidence_claim WHERE evidence_type LIKE 'EXTERNAL_DATABASE%'
              )
              SELECT e.event_id,e.reported_enzyme,e.source_organism,e.substrate_name,e.product_name,
                     e.substrate_smiles,e.product_smiles,
                     GROUP_CONCAT(DISTINCT p.pmid) AS pmids
              FROM event e
              LEFT JOIN paper_event pe ON pe.event_id=e.event_id
              LEFT JOIN paper p ON p.paper_id=pe.paper_id
              LEFT JOIN original o ON o.event_id=e.event_id
              LEFT JOIN ext x ON x.event_id=e.event_id
              WHERE o.event_id IS NULL AND x.event_id IS NULL
              GROUP BY e.event_id
              ORDER BY e.event_id
            """))
            sources = []
            for source in db.execute("SELECT * FROM p450rdb_external_source WHERE species_scope='PLANT'"):
                raw = json.loads(source["raw_row_json"])
                sources.append((source, raw))

            for event in gap_rows:
                pmids = {v.strip() for v in (event["pmids"] or "").split(",") if v.strip()}
                matches = []
                for source, raw in sources:
                    if source["reported_pmid"] not in pmids:
                        continue
                    if normalize(source["reported_enzyme"]) != normalize(event["reported_enzyme"]):
                        continue
                    if not binomial(event["source_organism"]) or binomial(source["reported_species"]) != binomial(event["source_organism"]):
                        continue
                    smiles_match = bool(event["substrate_smiles"] and event["product_smiles"] and
                                         event["substrate_smiles"] == raw.get("sub_Smiles1", "") and
                                         event["product_smiles"] == raw.get("pro_Smiles1", ""))
                    name_match = bool(normalize(event["substrate_name"]) == normalize(raw.get("Substrate1")) and
                                      normalize(event["product_name"]) == normalize(raw.get("Product1")))
                    if smiles_match or name_match:
                        matches.append((source, "PMID+enzyme+plant-binomial+" + ("directed_SMILES" if smiles_match else "directed_names")))
                if len(matches) == 1:
                    source, basis = matches[0]
                    claim_id = stable_id("PCYP_FINAL_EXT_", event["event_id"], source["source_row_id"])
                    db.execute("""INSERT OR IGNORE INTO evidence_claim
                    (claim_id,event_id,pmid,doi,title,evidence_type,claim_role,legacy_table,legacy_row_id,
                     reported_enzyme,reported_substrate,reported_product,v02_span_source,v02_source_location,v02_repair_status)
                    VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""", (
                        claim_id, event["event_id"], source["reported_pmid"], source["reported_doi"] or "",
                        source["reported_title"] or "P450RDB external reaction listing",
                        "EXTERNAL_DATABASE_EXACT_PMID_ENZYME_DIRECTED_PAIR",
                        "EXTERNAL_DB_CORROBORATION_NOT_DIRECT_PROOF", "P450RDB", source["source_row_id"],
                        event["reported_enzyme"], event["substrate_name"], event["product_name"],
                        "P450RDB external database row", f"{source['source_row_id']}; {basis}",
                        "Exact local external match only; not original-PDF direct proof."))
                    status, source_id, match_basis, claim = "EXACT_UNIQUE_LOCAL_MATCH", source["source_row_id"], basis, claim_id
                    limitation = "External corroboration is bound; original-source closure remains unresolved."
                elif len(matches) > 1:
                    status, source_id, match_basis, claim = "MULTIPLE_EXACT_LOCAL_MATCHES_CONFLICT", None, f"{len(matches)} exact candidates", None
                    limitation = "More than one local external row matched; no Claim was created."
                else:
                    status, source_id, match_basis, claim = "NO_EXACT_LOCAL_EXTERNAL_MATCH", None, "No exact PMID+enzyme+species+directed-pair match in local plant P450RDB snapshot", None
                    limitation = "Unresolved source retained; no external Claim was created."
                external_counts[status] += 1
                result_id = stable_id("EXT_RESULT_", batch_id, event["event_id"])
                db.execute("INSERT OR REPLACE INTO final_external_match_result VALUES (?,?,?,?,?,?,?,?,?)", (
                    result_id, batch_id, event["event_id"], source_id, status, match_basis, claim, limitation, now))

            # Final Event state uses all Claims after strict external matches above.
            states = list(db.execute("""
              WITH original AS (
                SELECT event_id,COUNT(*) n,
                  SUM(CASE WHEN evidence_type='ORIGINAL_PDF_EXACT_QUOTE' AND COALESCE(TRIM(v02_span_source),'')<>'' THEN 1 ELSE 0 END) exact_n
                FROM evidence_claim WHERE evidence_type='ORIGINAL_PDF_EXACT_QUOTE' OR evidence_type IN ('In vitro','In vivo') GROUP BY event_id
              ), ext AS (
                SELECT event_id,COUNT(*) n FROM evidence_claim WHERE evidence_type LIKE 'EXTERNAL_DATABASE%' GROUP BY event_id
              ), p1 AS (SELECT event_id,COUNT(*) n FROM p1_formal_claim_binding GROUP BY event_id),
              p450 AS (SELECT event_id,COUNT(*) n FROM p450rdb_original_claim_bridge GROUP BY event_id),
              facts AS (SELECT c.event_id,COUNT(DISTINCT b.fact_id) n FROM formal_claim_source_binding b JOIN evidence_claim c ON c.claim_id=b.claim_id GROUP BY c.event_id)
              SELECT e.*,COALESCE(o.n,0) original_n,COALESCE(o.exact_n,0) exact_n,COALESCE(x.n,0) external_n,
                COALESCE(p1.n,0) p1_n,COALESCE(p450.n,0) p450_n,COALESCE(f.n,0) fact_n,
                a.review_state,a.positive_disposition
              FROM event e LEFT JOIN original o ON o.event_id=e.event_id LEFT JOIN ext x ON x.event_id=e.event_id
                LEFT JOIN p1 ON p1.event_id=e.event_id LEFT JOIN p450 ON p450.event_id=e.event_id
                LEFT JOIN facts f ON f.event_id=e.event_id LEFT JOIN event_assessment a ON a.event_id=e.event_id
              ORDER BY e.event_id
            """))
            event_exports = []
            for row in states:
                master = master_by_event.get(row["event_id"], {})
                if row["original_n"]:
                    source_state = "ORIGINAL_SOURCE_CLAIM_PRESENT"
                else:
                    source_state = "UNRESOLVED_SOURCE_NO_FORMAL_ORIGINAL_CLAIM"
                if row["external_n"]:
                    external_state = "EXACT_EXTERNAL_CORROBORATION_PRESENT"
                else:
                    external_state = "NO_EXACT_EXTERNAL_CORROBORATION"
                if row["positive_disposition"] == "HOLD_FOR_HUMAN":
                    final_state, limitation = "HOLD_FOR_HUMAN", "Scientific conflict or provisional identity remains explicitly held."
                elif row["positive_disposition"] == "UNRESOLVED":
                    final_state, limitation = "UNRESOLVED", "Existing source material does not close all required scientific fields."
                elif row["original_n"]:
                    final_state, limitation = "SOURCE_COVERED", "Existing evidence grade and Claim role remain authoritative."
                elif row["external_n"]:
                    final_state, limitation = "EXTERNAL_CORROBORATION_WITH_UNRESOLVED_SOURCE", "External corroboration is not direct source proof."
                else:
                    final_state, limitation = "UNRESOLVED_SOURCE_AND_EXTERNAL_GAP", "No original or exact external Claim; no positive inference made."
                result_counts[final_state] += 1
                snap_id = stable_id("EVENT_STATE_", batch_id, row["event_id"])
                db.execute("INSERT OR REPLACE INTO final_event_state_snapshot VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", (
                    snap_id,batch_id,row["event_id"],master.get("Evidence_Policy_Grade"),master.get("Record_Type"),
                    row["original_n"],row["exact_n"],row["external_n"],row["p1_n"],row["p450_n"],row["fact_n"],
                    row["review_state"],row["positive_disposition"],row["is_public_candidate"],source_state,external_state,
                    final_state,limitation,now))
                event_exports.append(dict(row) | {"frozen_policy_grade": master.get("Evidence_Policy_Grade", ""), "record_type": master.get("Record_Type", ""), "source_state": source_state, "external_state": external_state, "final_state": final_state, "limitation": limitation})

            # 888 facts: retain existing source decisions and record whether a formal Claim binds each fact.
            facts = list(db.execute("""
              SELECT f.fact_id,f.document_key,d.disposition,d.evidence_grade,COUNT(b.binding_id) bindings
              FROM ai_fact_candidate f LEFT JOIN scientific_fact_current d ON d.fact_id=f.fact_id
              LEFT JOIN formal_claim_source_binding b ON b.fact_id=f.fact_id
              GROUP BY f.fact_id ORDER BY f.fact_id
            """))
            fact_exports = []
            for row in facts:
                if row["bindings"]:
                    state, limitation = "FORMAL_CLAIM_BOUND_TO_EVENT", "Existing fact-to-Claim binding retained."
                elif row["disposition"]:
                    state, limitation = "FIELD_EVIDENCE_DECIDED_UNBOUND", "Fact has a source decision but no unique formal Event Claim binding."
                else:
                    state, limitation = "FIELD_EVIDENCE_NO_CURRENT_DECISION_OR_BINDING", "Raw field evidence retained; no automatic Event inference made."
                fact_counts[state] += 1
                db.execute("INSERT OR REPLACE INTO final_fact_state_snapshot VALUES (?,?,?,?,?,?,?,?,?,?)", (
                    stable_id("FACT_STATE_", batch_id, row["fact_id"]),batch_id,row["fact_id"],row["document_key"],row["disposition"],
                    row["evidence_grade"],row["bindings"],state,limitation,now))
                fact_exports.append(dict(row) | {"mapping_state": state, "limitation": limitation})

            # One audit ledger for issues that intentionally remain visible rather than implicit.
            for issue in db.execute("SELECT issue_id,event_id,paper_id,issue_type,finding,required_resolution,status FROM curation_issue WHERE status NOT IN ('RESOLVED','CLOSED')"):
                key = f"CURATION_ISSUE:{issue['issue_id']}"
                db.execute("INSERT OR REPLACE INTO final_open_audit_snapshot VALUES (?,?,?,?,?,?,?,?)", (
                    stable_id("AUDIT_",batch_id,key),batch_id,"CURATION_ISSUE",key,issue["status"],issue["finding"],issue["required_resolution"],now))
            for paper in db.execute("SELECT paper_id,pmid FROM paper WHERE pmid LIKE '%;%' OR pmid LIKE '% %'"):
                key = f"MALFORMED_PAPER_IDENTIFIER:{paper['paper_id']}"
                db.execute("INSERT OR REPLACE INTO final_open_audit_snapshot VALUES (?,?,?,?,?,?,?,?)", (
                    stable_id("AUDIT_",batch_id,key),batch_id,"MALFORMED_PAPER_IDENTIFIER",key,"OPEN",f"Stored PMID is '{paper['pmid']}'", "Normalize identifier without losing original provenance.",now))
            for row in master_rows:
                if row["Record_Type"] == "Core-set candidate, not in database (pending review)":
                    key = f"MASTER_CANDIDATE:{row['Linked_Event_IDs']}"
                    db.execute("INSERT OR REPLACE INTO final_open_audit_snapshot VALUES (?,?,?,?,?,?,?,?)", (
                        stable_id("AUDIT_",batch_id,key),batch_id,"CANDIDATE_NOT_FORMAL_EVENT",key,"PENDING_REVIEW",
                        "Frozen-master candidate remains outside formal Event table.","Keep as candidate unless original standards are met.",now))

            integrity = db.execute("PRAGMA integrity_check").fetchone()[0]
            fk = list(db.execute("PRAGMA foreign_key_check"))
            if integrity != "ok" or fk:
                raise RuntimeError(f"validation failed: integrity={integrity}, foreign_keys={len(fk)}")
            db.commit()
        except Exception:
            db.rollback()
            raise
        finally:
            db.close()

        after = sha256(db_path)
        pointer["previous_sha256"] = before
        pointer["sha256"] = after
        pointer["last_operation"] = "CURRENT_DATA_FINAL_STATE_CLOSURE_20261130"
        pointer["updated_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(CURRENT, pointer)

        # Export the three durable ledgers for independent review.
        db = sqlite3.connect(db_path); db.row_factory = sqlite3.Row
        final_events = [dict(r) for r in db.execute("SELECT * FROM final_event_state_snapshot WHERE batch_id=? ORDER BY event_id", (batch_id,))]
        final_facts = [dict(r) for r in db.execute("SELECT * FROM final_fact_state_snapshot WHERE batch_id=? ORDER BY fact_id", (batch_id,))]
        final_audit = [dict(r) for r in db.execute("SELECT * FROM final_open_audit_snapshot WHERE batch_id=? ORDER BY audit_scope,record_key", (batch_id,))]
        db.close()
        for filename, rows in (("FINAL_EVENT_STATE.tsv",final_events),("FINAL_FACT_STATE.tsv",final_facts),("FINAL_OPEN_AUDIT.tsv",final_audit)):
            with (OUT / filename).open("w",encoding="utf-8",newline="") as handle:
                writer=csv.DictWriter(handle,fieldnames=rows[0].keys(),delimiter="\t")
                writer.writeheader(); writer.writerows(rows)
        summary = {
            "purpose":"One-pass current-data closure; existing evidence only, no original-source re-extraction.",
            "batch_id":batch_id,"started_utc":started,"finished_utc":datetime.now(timezone.utc).isoformat(),
            "db_before_sha256":before,"db_after_sha256":after,"frozen_master_sha256":master_sha,
            "formal_event_count":len(final_events),"frozen_master_records":len(master_rows),
            "event_final_state_counts":dict(result_counts),"external_gap_match_counts":dict(external_counts),
            "fact_mapping_counts":dict(fact_counts),"open_audit_count":len(final_audit),
            "integrity_check":"ok","foreign_key_violations":0,"backup":str(backup.relative_to(ROOT)),
        }
        write_json(OUT / "SUMMARY.json",summary)
        write_json(STATE / "PROGRESS.json",{"state":"COMPLETED",**summary})
        print(json.dumps(summary,ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
