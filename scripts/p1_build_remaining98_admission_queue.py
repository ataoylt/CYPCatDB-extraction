"""Render the non-destructive admission queue for the final 98 P1 routes.

The script only reads the active SQLite and completed P1 routes.  It makes the
important distinction between a missing literal excerpt (the remediation
queue) and a replayable excerpt whose Event is absent from the formal layer.
"""
from __future__ import annotations

import csv
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
ROUTES = ROOT / "work/P1_evidence_review_20261118/P1_FORMAL_SOURCE_ROUTES.jsonl"
REVIEW98 = ROOT / "outputs/p1_remaining98_review_20261122/P1_REMAINING_98_REVIEW_DETAIL.tsv"
OUT = ROOT / "outputs/p1_remaining98_review_20261122"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    pointer = json.loads(CURRENT.read_text())
    db_path = ROOT / pointer["database"]
    if sha256(db_path) != pointer["sha256"]:
        raise RuntimeError("current.json does not match the active SQLite")
    with REVIEW98.open(encoding="utf-8-sig", newline="") as handle:
        review98 = list(csv.DictReader(handle, delimiter="\t"))
    ids = {row["event_id"] for row in review98}
    routes = {
        row["event_id"]: row
        for row in (json.loads(line) for line in ROUTES.read_text(encoding="utf-8").splitlines() if line)
        if row["event_id"] in ids
    }
    if len(ids) != 98 or set(routes) != ids:
        raise RuntimeError("98-event source set does not match the formal routes")

    with sqlite3.connect(f"file:{db_path}?mode=ro", uri=True) as db:
        db.execute("PRAGMA query_only=ON")
        present = {row[0] for row in db.execute("SELECT event_id FROM event")}
        bindings: dict[str, set[str]] = {}
        for event_id, claim_kind in db.execute(
                """SELECT r.event_id, b.claim_kind
                     FROM p1_source_review_current r
                     JOIN p1_formal_claim_binding b ON b.route_sha256=r.route_sha256
                    WHERE r.event_id IN (%s)""" % ",".join("?" * len(ids)),
                tuple(ids),
            ):
            bindings.setdefault(event_id, set()).add(claim_kind)
        remediation_ids = {
            row[0]
            for row in db.execute(
                """SELECT event_id FROM p1_source_review_current
                    WHERE COALESCE(json_extract(route_json,'$.source_excerpt_status'),'')='NO_REPLAYABLE_EXCERPT'"""
            )
        }

    queue: list[dict[str, str]] = []
    counts: Counter[str] = Counter()
    for row in review98:
        event_id = row["event_id"]
        route = routes[event_id]
        verdict = route["review"]["verdict"]
        original_claim = "ORIGINAL_PDF" in bindings.get(event_id, set())
        if event_id in present:
            state = "FORMAL_ORIGINAL_CLAIM_WRITTEN" if original_claim else "FORMAL_EVENT_WITHOUT_NEW_ORIGINAL_CLAIM"
        else:
            state = "EVENT_ABSENT_IDENTITY_ADMISSION_QUEUE"
            if verdict == "VERIFIED":
                action = "RESOLVE_SOURCE_ORGANISM_AND_SCOPE; CREATE_EVIDENCE_LIMITED_EVENT_ONLY_IF_IN_SCOPE; THEN_BIND_EXISTING_REPLAYABLE_ORIGINAL_CLAIM"
            elif verdict == "PARTIAL":
                action = "RESOLVE_SOURCE_ORGANISM_AND_SCOPE; CREATE_FUNCTIONAL_OR_LIMITED_EVENT_ONLY_IF_IN_SCOPE; DO_NOT_CALL_DIRECT_CATALYSIS"
            else:
                action = "KEEP_SOURCE_REVIEW_ONLY; DO_NOT_CREATE_POSITIVE_CATALYTIC_EVENT"
            external = route.get("external_p450rdb_match") or {}
            queue.append({
                "event_id": event_id, "candidate_id": route["candidate_id"], "pmid": route["pmid"],
                "enzyme": route["enzyme"], "substrate": route["substrate"], "product": route["product"],
                "scientific_verdict": verdict, "source_excerpt_status": route["source_excerpt_status"],
                "source_excerpt_page": ";".join(str(x) for x in route["source_excerpt_pages"]),
                "external_support_status": route["external_support_status"],
                "external_source_row_id": external.get("source_id", ""),
                "admission_state": state, "next_action": action,
                "reason": "A literal PDF excerpt exists, but no formal SQLite Event currently accepts the Claim. This is not a no-excerpt remediation item.",
            })
        counts[state] += 1

    queue_path = OUT / "P1_REMAINING98_EVENT_IDENTITY_ADMISSION_QUEUE.tsv"
    fields = list(queue[0]) if queue else ["event_id"]
    with queue_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(queue)
    summary = {
        "scope": "P1_REMAINING_98_FORMALIZATION",
        "events": 98,
        "routes_staged": 98,
        "events_with_replayable_original_excerpt": sum(
            route["source_excerpt_status"] != "NO_REPLAYABLE_EXCERPT" for route in routes.values()
        ),
        "remaining98_added_to_no_replayable_remediation_queue": len(ids & remediation_ids),
        "formal_original_pdf_claims_written": sum(
            "ORIGINAL_PDF" in kinds for kinds in bindings.values()
        ),
        "formal_external_p450rdb_claims_written": sum(
            "EXTERNAL_P450RDB" in kinds for kinds in bindings.values()
        ),
        "event_identity_admission_queue_rows": len(queue),
        "event_identity_queue_by_verdict": dict(Counter(row["scientific_verdict"] for row in queue)),
        "active_sqlite_sha256": pointer["sha256"],
        "queue_sha256": sha256(queue_path),
    }
    (OUT / "P1_REMAINING98_FORMALIZATION_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
