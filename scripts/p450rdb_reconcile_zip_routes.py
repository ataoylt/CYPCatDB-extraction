"""Reconcile ZIP-scoped formal plant Event disposition with new original evidence.

Contradictory source findings suspend positive association. Direct candidates
remain pending G6. Decisions are superseded append-only; old frozen rows stay.
"""
import datetime as dt
import hashlib
import json
import os
import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
RECEIPT = ROOT / "work/p450rdb_newpdf_20261118/P450RDB_ROUTE_RECONCILIATION.json"


def sha_file(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def canon(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def sha(value):
    return hashlib.sha256(canon(value).encode()).hexdigest()


def target(route):
    if route == "CONFLICT_OR_NEGATIVE_REVIEW":
        return None, "P450RDB_ORIGINAL_CONFLICT_HOLD", "NOT_ASSESSED", "Y"
    if route == "ORIGINAL_DIRECT_CANDIDATE":
        return None, "P450RDB_ORIGINAL_SOURCE_PENDING_G6", "NOT_ASSESSED", "N"
    return "C", "P450RDB_SOURCE_ASSOCIATION_NOT_DIRECTLY_VERIFIED", "LITERATURE_ASSOCIATION", "N"


def main():
    pointer = json.loads(CURRENT.read_text())
    path = ROOT / pointer["database"]
    before = sha_file(path)
    if before != pointer["sha256"]:
        raise RuntimeError("current.json hash mismatch")
    db = sqlite3.connect(path, timeout=20)
    db.execute("PRAGMA foreign_keys=ON")
    now = dt.datetime.now(dt.timezone.utc).isoformat()
    changed = []
    try:
        db.execute("BEGIN IMMEDIATE")
        db.execute("""CREATE TABLE IF NOT EXISTS p450rdb_route_reconciliation_history (
          id INTEGER PRIMARY KEY,source_row_id TEXT NOT NULL,event_id TEXT NOT NULL,
          before_json TEXT NOT NULL,after_json TEXT NOT NULL,before_sha256 TEXT NOT NULL,
          after_sha256 TEXT NOT NULL,evidence_versions_json TEXT NOT NULL,
          old_decision_id INTEGER,new_decision_id INTEGER,created_utc TEXT NOT NULL
        )""")
        source = db.execute("""SELECT l.source_row_id,l.event_id,p.evidence_route
                               FROM p450rdb_zip_formal_link l
                               JOIN p450rdb_source_projection p USING(source_row_id)
                               JOIN event e ON e.event_id=l.event_id
                               WHERE e.source_event_version='v1.0_P450RDB_ZIP'
                               ORDER BY l.source_row_id""").fetchall()
        for sid, eid, route in source:
            desired = target(route)
            old = db.execute("""SELECT evidence_grade,review_state,positive_disposition,dispute,current_decision_ids
                                FROM event_assessment WHERE event_id=?""", (eid,)).fetchone()
            if tuple(old[:4]) == desired:
                continue
            old_decision = int(old[4]) if old[4] else None
            base = db.execute("SELECT * FROM review_decision WHERE decision_id=?", (old_decision,)).fetchone()
            cols = [x[1] for x in db.execute("PRAGMA table_info(review_decision)")]
            previous = dict(zip(cols, base))
            versions = [x[0] for x in db.execute("""SELECT evidence_version_sha256 FROM p450rdb_original_evidence
                                                  WHERE source_row_id=? ORDER BY rowid""", (sid,))]
            evidence = db.execute("""SELECT pdf_sha256,pdf_page,verbatim_quote,scientific_verdict
                                    FROM p450rdb_original_evidence WHERE source_row_id=?
                                    ORDER BY rowid DESC LIMIT 1""", (sid,)).fetchone()
            locator = previous["locator"]
            if evidence:
                locator += f"; latest original PDF p.{evidence[1]} SHA256 {evidence[0]}"
            new_finding = (f"Source route now {route}. "
                           "The external P450RDB listing remains traceable; original-source findings control "
                           "whether the positive reaction association is suspended or awaits G6.")
            decision_payload = dict(source_row_id=sid,event_id=eid,route=route,
                                    evidence_versions=versions,old_decision_id=old_decision,
                                    target=desired,created_utc=now)
            db.execute("""INSERT INTO review_decision
              (event_id,paper_id,evidence_grade,review_state,enzyme_identity,source_species,
               substrate_support,product_support,experiment_support,assay_system,locator,finding,boundary,
               reason_code,body_asset_sha256,si_scope,graph_status,construct_status,dispute,reviewer,
               human_signoff,created_utc,supersedes,decision_sha256)
              VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
              (eid,previous["paper_id"],desired[0],desired[1],
               "ORIGINAL_SOURCE_CONFLICT" if desired[3]=="Y" else previous["enzyme_identity"],
               previous["source_species"],previous["substrate_support"],previous["product_support"],
               "ORIGINAL_SOURCE_CONFLICT" if desired[3]=="Y" else "ORIGINAL_SOURCE_PENDING_G6",
               previous["assay_system"],locator,new_finding,
               "AI source extraction; no human signature; no Verified Core promotion by this reconciliation.",
               "P450RDB_SOURCE_ROUTE_RECONCILIATION",evidence[0] if evidence else previous["body_asset_sha256"],
               previous["si_scope"],previous["graph_status"],previous["construct_status"],desired[3],
               "CODEX_AI_ASSISTED_SOURCE_RECONCILIATION","NOT_RECORDED",now,old_decision,sha(decision_payload)))
            new_decision = db.execute("SELECT last_insert_rowid()").fetchone()[0]
            new_assessment = dict(zip(["evidence_grade","review_state","positive_disposition","dispute","current_decision_ids"],
                                      [*desired,str(new_decision)]))
            old_assessment = dict(zip(["evidence_grade","review_state","positive_disposition","dispute","current_decision_ids"],old))
            db.execute("""UPDATE event_assessment SET evidence_grade=?,review_state=?,positive_disposition=?,
                          dispute=?,current_decision_ids=?,updated_utc=? WHERE event_id=?""",
                       (*desired,str(new_decision),now,eid))
            db.execute("""INSERT INTO p450rdb_route_reconciliation_history
              (source_row_id,event_id,before_json,after_json,before_sha256,after_sha256,
               evidence_versions_json,old_decision_id,new_decision_id,created_utc)
              VALUES (?,?,?,?,?,?,?,?,?,?)""",
              (sid,eid,canon(old_assessment),canon(new_assessment),sha(old_assessment),sha(new_assessment),
               canon(versions),old_decision,new_decision,now))
            changed.append({"source_row_id":sid,"event_id":eid,"route":route,"old":old_assessment,"new":new_assessment})
        if db.execute("PRAGMA foreign_key_check").fetchone():
            raise RuntimeError("Foreign key violation")
        db.commit()
        integrity = db.execute("PRAGMA integrity_check").fetchone()[0]
        if integrity != "ok":
            raise RuntimeError(integrity)
    except Exception:
        db.rollback()
        raise
    finally:
        db.close()
    after = sha_file(path)
    pointer["sha256"] = after
    pointer["last_operation"] = "P450RDB_ZIP_SOURCE_ROUTE_RECONCILIATION"
    tmp = CURRENT.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(pointer,ensure_ascii=False,indent=2)+"\n")
    os.replace(tmp,CURRENT)
    receipt = {"before_sha256":before,"after_sha256":after,"changed":changed,
               "foreign_key_violations":0,"integrity_check":integrity,"utc":now}
    tmp = RECEIPT.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+"\n")
    os.replace(tmp,RECEIPT)
    print(json.dumps({"changed_count":len(changed),"changed_source_ids":[x["source_row_id"] for x in changed],
                      "after_sha256":after,"integrity_check":integrity},ensure_ascii=False))


if __name__ == "__main__":
    main()
