"""Build the auditable repair queue for P1 rows without replayable PDF text.

This is deliberately read-only.  A queued row remains a working-layer record
until a later reviewer supplies a literal PDF excerpt and page, or records the
specific reason that such an excerpt cannot exist.  The queue also carries the
already-computed P450RDB matching status; it must not be re-matched loosely.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
OUT = ROOT / "work/P1_evidence_review_20261118"
DEST = OUT / "P1_NO_REPLAYABLE_EXCERPT_REMEDIATION_QUEUE.tsv"
SUMMARY = OUT / "P1_NO_REPLAYABLE_EXCERPT_REMEDIATION_SUMMARY.json"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    pointer = json.loads(CURRENT.read_text())
    db_path = ROOT / pointer["database"]
    with sqlite3.connect(db_path) as db:
        rows = db.execute(
            """SELECT event_id, candidate_id, pmid, scientific_verdict,
                      external_support_status, route_json
                 FROM p1_source_review_current
                WHERE COALESCE(json_extract(route_json,'$.source_excerpt_status'),'')
                      = 'NO_REPLAYABLE_EXCERPT'
                ORDER BY pmid, event_id"""
        ).fetchall()
    fields = [
        "event_id", "candidate_id", "pmid", "verdict", "enzyme", "substrate", "product",
        "pdf_path", "pdf_sha256", "locator", "basis", "limitation",
        "external_support_status", "external_source_row_id", "remediation_action",
        "formal_handling_after_remediation",
    ]
    rendered = []
    for event_id, candidate_id, pmid, verdict, external_status, raw in rows:
        route = json.loads(raw)
        review = route["review"]
        # Negative/misattributed rows need a literal contrary passage, not a positive rescue.
        if verdict in {"NEGATIVE", "MISATTRIBUTED"}:
            action = "LOCATE_LITERAL_CONTRARY_OR_NEGATIVE_PDF_PASSAGE"
            handling = "WRITE_ORIGINAL_CONTRARY_CLAIM_ONLY; NEVER_CREATE_POSITIVE_DIRECT_CATALYSIS_CLAIM"
        elif verdict == "SECONDARY":
            action = "LOCATE_CITED_PRIMARY_SOURCE_OR_RECORD_SECONDARY_LIMITATION"
            handling = "KEEP_SECONDARY_CONTEXT; EXTERNAL_CLAIM_ONLY_IF_PRECOMPUTED_EXACT_MATCH"
        elif verdict == "UNRESOLVED":
            action = "SEARCH_MAIN_TEXT_FIGURE_LEGEND_AND_LOCAL_SI_FOR_MEMBER_OR_EXPERIMENT_MAPPING"
            handling = "HOLD_UNTIL_LITERAL_SOURCE_OR_CONCRETE_GAP_RECORDED"
        else:
            action = "LOCATE_LITERAL_RESULT_METHOD_OR_FIGURE_LEGEND_PDF_PASSAGE"
            handling = "WRITE_ORIGINAL_CLAIM_ONLY_AFTER_LITERAL_REPLAY; EXTERNAL_CLAIM_REMAINS_SEPARATE"
        external = route.get("external_p450rdb_match") or {}
        rendered.append({
            "event_id": event_id, "candidate_id": candidate_id, "pmid": pmid,
            "verdict": verdict, "enzyme": route["enzyme"], "substrate": route["substrate"],
            "product": route["product"], "pdf_path": route["quote_pdf_path"],
            "pdf_sha256": route["quote_pdf_sha256"], "locator": review.get("locator", ""),
            "basis": review.get("basis", ""), "limitation": review.get("limitation", ""),
            "external_support_status": external_status,
            "external_source_row_id": external.get("source_id", ""),
            "remediation_action": action, "formal_handling_after_remediation": handling,
        })
    with DEST.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        writer.writeheader(); writer.writerows(rendered)
    by_verdict: dict[str, int] = {}
    by_external: dict[str, int] = {}
    for row in rendered:
        by_verdict[row["verdict"]] = by_verdict.get(row["verdict"], 0) + 1
        key = row["external_support_status"]
        by_external[key] = by_external.get(key, 0) + 1
    SUMMARY.write_text(json.dumps({
        "state": "READY_FOR_LITERAL_PDF_REMEDIATION",
        "rows": len(rendered), "by_verdict": by_verdict,
        "by_external_support_status": by_external,
        "source_database_sha256": pointer["sha256"],
        "queue_sha256": sha256(DEST),
        "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "rule": "External P450RDB evidence is attached only for precomputed UNIQUE_EXACT_PLANT_AND_SPECIES_MATCH rows; it never substitutes for a literal original-PDF passage or Verified Core admission.",
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(SUMMARY.read_text())


if __name__ == "__main__":
    main()
