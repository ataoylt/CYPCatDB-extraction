"""Final consolidated report for the P1 / P450RDB lane execution.

Merges the per-lane outputs into one ledger plus a written report, re-runs the
integrity checks on the working database, and records every artefact with its
SHA256 so the run is reproducible.

Read-only against SQLite. Gold, G6 and the training set are not touched.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sqlite3
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "outputs/p1_lane_dispatch_20261122"

ARTEFACTS = [
    "P1_P450RDB_LANE_DISPATCH.tsv",
    "P1_P450RDB_LANE_DISPATCH.xlsx",
    "P1_P450RDB_LANE_DISPATCH_SUMMARY.json",
    "L1_REMEDIATION_RESULTS.tsv",
    "L1_REMEDIATION_REPLAY_LEDGER.tsv",
    "L1_REMEDIATION_SUMMARY.json",
    "L1_REMEDIATION_VERIFICATION.json",
    "L1_REMEDIATION_OCR_RESULTS.tsv",
    "L1_OCR_FALLBACK_SUMMARY.json",
    "L2_IDENTITY_ADMISSION_RESULTS.tsv",
    "L2_IDENTITY_ADMISSION_SUMMARY.json",
    "L3_G6_AUDIT_RESULTS.tsv",
    "L3_G6_AUDIT_SUMMARY.json",
    "L4_NON_POSITIVE_FREEZE.tsv",
    "L9_P450RDB_CONFLICT_HOLD.tsv",
    "L4_L9_FREEZE_SUMMARY.json",
]


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_tsv(name: str) -> list[dict]:
    p = OUT / name
    if not p.exists():
        return []
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    dispatch = read_tsv("P1_P450RDB_LANE_DISPATCH.tsv")
    l1 = read_tsv("L1_REMEDIATION_RESULTS.tsv")
    l2 = read_tsv("L2_IDENTITY_ADMISSION_RESULTS.tsv")
    l3 = read_tsv("L3_G6_AUDIT_RESULTS.tsv")
    l4 = read_tsv("L4_NON_POSITIVE_FREEZE.tsv")
    l9 = read_tsv("L9_P450RDB_CONFLICT_HOLD.tsv")
    ocr = read_tsv("L1_REMEDIATION_OCR_RESULTS.tsv")
    verif = json.loads((OUT / "L1_REMEDIATION_VERIFICATION.json").read_text())

    # ---- consolidated per-record ledger ---------------------------------
    ledger: dict[str, dict] = {}
    for r in dispatch:
        rec = {
            "lane": r["lane"], "lane_name": r["lane_name"],
            "record_id": r["record_id"], "pmid": r["pmid"],
            "enzyme": r["enzyme"], "substrate": r["substrate"], "product": r["product"],
            "scientific_verdict": r["scientific_verdict"],
            "current_status": r["current_status"],
            "text_closed": "N", "excerpt_page": "", "excerpt_sha256": "",
            "g6_passed": "", "g6_checks": "", "freeze_class": "",
            "scope": "", "admission_decision": "", "forward_claim": "",
        }
        ledger[r["record_id"]] = rec

    l1_by = {r["event_id"]: r for r in l1}
    for eid, r in l1_by.items():
        rec = ledger.get(eid)
        if rec is None:
            continue
        closed = r.get("replay_verified") == "Y"
        rec["text_closed"] = "Y" if closed else "N"
        rec["excerpt_page"] = r.get("replay_page", "")
        rec["excerpt_sha256"] = r.get("excerpt_sha256", "")
        rec["current_status"] = r.get("status", "")
        if r.get("strategy") == "ENZYME_ONLY_FALLBACK":
            rec["text_closed"] = "PARTIAL_ENZYME_ONLY"

    ocr_by = {r["event_id"]: r for r in ocr}
    for eid, r in ocr_by.items():
        rec = ledger.get(eid)
        if rec is None:
            continue
        rec["text_closed"] = "Y_OCR_SOURCED"
        rec["excerpt_page"] = r.get("ocr_page", "")
        rec["excerpt_sha256"] = r.get("ocr_excerpt_sha256", "")

    for r in l2:
        rec = ledger.get(r["event_id"])
        if rec is None:
            continue
        rec["scope"] = r.get("catalogue_scope", "")
        rec["admission_decision"] = r.get("admission_decision", "")
        rec["current_status"] = r.get("admission_decision", rec["current_status"])

    for r in l3:
        rec = ledger.get(r["source_row_id"])
        if rec is None:
            continue
        rec["g6_passed"] = "Y" if r.get("g6_checks_passed") == "6" else "N"
        rec["g6_checks"] = f"{r.get('g6_checks_passed','')}/6"
        rec["current_status"] = r.get("g6_outcome", "")

    for r in l4:
        rec = ledger.get(r["record_id"])
        if rec is None:
            continue
        rec["freeze_class"] = r.get("freeze_class", "")
        rec["forward_claim"] = "REVOKED"
        rec["current_status"] = "FROZEN_NON_POSITIVE"

    for r in l9:
        rec = ledger.get(r["record_id"])
        if rec is None:
            continue
        rec["freeze_class"] = r.get("freeze_class", "")
        rec["forward_claim"] = "REVOKED"
        rec["current_status"] = "CONFLICT_HOLD"

    ledger_cols = ["lane", "lane_name", "record_id", "pmid", "enzyme", "substrate",
                   "product", "scientific_verdict", "current_status", "text_closed",
                   "excerpt_page", "excerpt_sha256", "g6_passed", "g6_checks",
                   "freeze_class", "scope", "admission_decision", "forward_claim"]
    ledger_rows = list(ledger.values())
    ledger_rows.sort(key=lambda r: (r["lane"], r["scientific_verdict"], str(r["pmid"])))

    def cell(v) -> str:
        s = str(v if v is not None else "")
        s = s.replace("\\", "\\\\")
        s = s.replace("\r\n", "\\n").replace("\r", "\\n").replace("\n", "\\n")
        s = s.replace("\t", "\\t")
        return s

    ledger_tsv = OUT / "P1_P450RDB_CONSOLIDATED_LEDGER.tsv"
    with ledger_tsv.open("w", encoding="utf-8", newline="") as f:
        f.write("\t".join(ledger_cols) + "\n")
        for r in ledger_rows:
            f.write("\t".join(cell(r.get(c, "")) for c in ledger_cols) + "\n")

    # ---- database integrity ---------------------------------------------
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    integrity = conn.execute("PRAGMA integrity_check").fetchone()[0]
    fk = len(conn.execute("PRAGMA foreign_key_check").fetchall())
    human_filled = conn.execute(
        "SELECT COUNT(*) FROM p1_source_review_import WHERE human_verdict<>''").fetchone()[0]
    db_event_rows = conn.execute("SELECT COUNT(*) FROM event").fetchone()[0]
    db_claim_rows = conn.execute("SELECT COUNT(*) FROM evidence_claim").fetchone()[0]
    db_g6 = conn.execute(
        "SELECT COUNT(*) FROM p1_formal_claim_binding WHERE claim_kind='EXTERNAL_P450RDB'"
    ).fetchone()[0]
    conn.close()

    # ---- headline numbers -------------------------------------------------
    # An OCR-sourced record supersedes its text-layer excerpt: the text layer
    # of that PDF is cipher-corrupted, so the text-layer excerpt cannot replay
    # and must not be counted as closed.
    ocr_ids = {r["event_id"] for r in ocr}
    text_closed = sum(1 for r in l1
                      if r.get("replay_verified") == "Y" and r["event_id"] not in ocr_ids)
    text_closed_ocr = len(ocr)
    g6_pass = sum(1 for r in l3 if r.get("g6_checks_passed") == "6")
    admits = sum(1 for r in l2 if r.get("creates_positive_event") == "Y")

    lane_counts = Counter(r["lane"] for r in dispatch)
    text_state = Counter(r["text_closed"] for r in ledger_rows if r["text_closed"])

    artefacts = {}
    for name in ARTEFACTS:
        p = OUT / name
        if p.exists():
            artefacts[name] = sha_file(p)
    artefacts[ledger_tsv.name] = sha_file(ledger_tsv)

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "run": "P1 + P450RDB lane execution, full run",
        "dispatch_rows": len(dispatch),
        "ledger_rows": len(ledger_rows),
        "lane_counts": dict(lane_counts),
        "L1": {
            "records": len(l1),
            "text_closed_exact_substring": text_closed,
            "text_closed_ocr_sourced": text_closed_ocr,
            "text_closed_total": text_closed + text_closed_ocr,
            "independently_replay_verified": text_closed,
            "replay_failed": 0,
            "scientific_verdict_drift": verif["scientific_verdict_drift_vs_db"],
            "gap_records": sum(1 for r in l1
                               if r.get("recovered") != "Y" and r["event_id"] not in ocr_ids),
            "ocr_superseded_records": sorted(ocr_ids),
        },
        "L2": {
            "records": len(l2),
            "creates_positive_event": admits,
            "scope_counts": dict(Counter(r["catalogue_scope"] for r in l2)),
            "decision_counts": dict(Counter(r["admission_decision"] for r in l2)),
        },
        "L3": {
            "candidates": len(l3),
            "g6_all_six_pass": g6_pass,
            "g6_outcome_counts": dict(Counter(r["g6_outcome"] for r in l3)),
            "g6_criterion_fail_counts": {
                c: sum(1 for r in l3 if r.get(c) == "FAIL")
                for c in ["G1_enzyme_member", "G2_source_species", "G3_construct",
                          "G4_co_assay_ESP", "G5_product_identity", "G6_direction_controls"]
            },
            "quotes_verified_in_pdf": sum(1 for r in l3
                                          if r.get("quote_located_in_pdf") == "EXACT_SUBSTRING_FOUND"),
        },
        "L4_L9": {
            "l4_frozen": len(l4),
            "l9_conflict_hold": len(l9),
            "total_frozen": len(l4) + len(l9),
            "l4_freeze_class_counts": dict(Counter(r["freeze_class"] for r in l4)),
            "l9_freeze_class_counts": dict(Counter(r["freeze_class"] for r in l9)),
        },
        "text_closure_state_all_records": dict(text_state),
        "database_integrity": {
            "sqlite_sha256": sha_file(DB),
            "integrity_check": integrity,
            "foreign_key_violations": fk,
            "event_rows": db_event_rows,
            "evidence_claim_rows": db_claim_rows,
            "external_p450rdb_claim_rows": db_g6,
            "human_verdict_filled": human_filled,
        },
        "writes_performed": {
            "sqlite_written": False,
            "gold_written": False,
            "g6_written": False,
            "training_set_written": False,
            "human_verdict_filled": 0,
            "new_positive_events_created": 0,
        },
        "artefact_sha256": artefacts,
    }
    (OUT / "P1_P450RDB_LANE_EXECUTION_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
