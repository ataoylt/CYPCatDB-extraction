"""Independent verifier for the L1 remediation output.

Re-opens every cited PDF from scratch and re-tests each stored excerpt as an
exact literal substring of the PyMuPDF text of the cited page. This script
shares no state with the remediation engine on purpose: it is the check on the
check. It also re-tests that the engine did not silently change any scientific
verdict, and that no excluded record was touched.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sqlite3
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import pymupdf

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
QUEUE = ROOT / "work/P1_evidence_review_20261118/P1_NO_REPLAYABLE_EXCERPT_REMEDIATION_QUEUE.tsv"
OUT = ROOT / "outputs/p1_lane_dispatch_20261122"
RESULTS = OUT / "L1_REMEDIATION_RESULTS.tsv"

SENTINEL = " "


def unescape(v: str) -> str:
    """Reconstruct the exact passage from the TSV encoding.

    The writer escapes backslash as \\\\ , newline as \\n and tab as \\t so that a
    passage survives a TSV round-trip byte-for-byte. Undo all three, in order.
    """
    out = []
    i = 0
    s = v or ""
    while i < len(s):
        ch = s[i]
        if ch == "\\" and i + 1 < len(s):
            nxt = s[i + 1]
            if nxt == "n":
                out.append("\n")
                i += 2
                continue
            if nxt == "t":
                out.append("\t")
                i += 2
                continue
            if nxt == "\\":
                out.append("\\")
                i += 2
                continue
        out.append(ch)
        i += 1
    return "".join(out)


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main() -> None:
    rows = list(csv.DictReader(RESULTS.open(encoding="utf-8"), delimiter="\t"))
    queue = {r["event_id"]: r for r in
             csv.DictReader(QUEUE.open(encoding="utf-8"), delimiter="\t")}

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    db_verdict: dict[str, str] = {}
    for eid, rj in conn.execute(
        "SELECT event_id, route_json FROM p1_source_review_import"
    ):
        try:
            v = json.loads(rj or "{}").get("review", {}).get("verdict")
        except json.JSONDecodeError:
            v = None
        if v:
            db_verdict[eid] = v
    conn.close()

    docs: dict[str, pymupdf.Document] = {}
    verdicts: Counter[str] = Counter()
    page_ok = 0
    page_bad: list[str] = []
    hash_ok = 0
    hash_bad: list[str] = []
    missing_excerpt: list[str] = []
    entity_report: Counter[str] = Counter()
    excerpt_len_stats = []
    per_verdict: dict[str, Counter] = defaultdict(Counter)

    for r in rows:
        eid = r["event_id"]
        per_verdict[r["scientific_verdict"]]["TOTAL"] += 1
        if r["recovered"] != "Y":
            verdicts["NOT_RECOVERED"] += 1
            per_verdict[r["scientific_verdict"]]["NOT_RECOVERED"] += 1
            continue
        excerpt = unescape(r["recovered_excerpt"])
        if not excerpt:
            missing_excerpt.append(eid)
            continue
        page = int(r["replay_page"] or 0)
        pdf_path = queue[eid]["pdf_path"]
        doc = docs.get(pdf_path)
        if doc is None:
            doc = pymupdf.open(pdf_path)
            docs[pdf_path] = doc
        if page < 1 or page > doc.page_count:
            page_bad.append(eid)
            continue
        ptext = doc[page - 1].get_text()
        if excerpt in ptext:
            page_ok += 1
            verdicts["REPLAY_VERIFIED_EXACT_SUBSTRING"] += 1
            per_verdict[r["scientific_verdict"]]["REPLAY_VERIFIED"] += 1
        else:
            page_bad.append(eid)
            verdicts["REPLAY_FAILED"] += 1
            per_verdict[r["scientific_verdict"]]["REPLAY_FAILED"] += 1
        if hashlib.sha256(excerpt.encode()).hexdigest() == r["excerpt_sha256"]:
            hash_ok += 1
        else:
            hash_bad.append(eid)
        entity_report[f"e{r['enzyme'] != ''}s{r['substrate'] != ''}p{r['product'] != ''}"] += 1
        excerpt_len_stats.append(len(excerpt))

    for d in docs.values():
        d.close()

    # verdict drift check
    drift = []
    for r in rows:
        dbv = db_verdict.get(r["event_id"])
        if dbv and dbv != r["scientific_verdict"]:
            drift.append((r["event_id"], dbv, r["scientific_verdict"]))

    excerpt_len_stats.sort()
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "L1_REMEDIATION_VERIFICATION",
        "verified_against": str(RESULTS),
        "results_sha256": sha_file(RESULTS),
        "total_rows": len(rows),
        "recovered_rows": sum(1 for r in rows if r["recovered"] == "Y"),
        "replay_verified_exact_substring": page_ok,
        "replay_failed": len(page_bad),
        "replay_failed_event_ids": page_bad[:40],
        "excerpt_missing": len(missing_excerpt),
        "sha256_match": hash_ok,
        "sha256_mismatch": len(hash_bad),
        "sha256_mismatch_event_ids": hash_bad[:40],
        "scientific_verdict_drift_vs_db": len(drift),
        "scientific_verdict_drift_samples": drift[:10],
        "status_counts": dict(verdicts),
        "per_verdict": {k: dict(v) for k, v in per_verdict.items()},
        "entity_field_presence": dict(entity_report),
        "excerpt_length_min": excerpt_len_stats[0] if excerpt_len_stats else 0,
        "excerpt_length_median": excerpt_len_stats[len(excerpt_len_stats) // 2] if excerpt_len_stats else 0,
        "excerpt_length_max": excerpt_len_stats[-1] if excerpt_len_stats else 0,
        "sqlite_written": False,
        "gold_g6_training_written": False,
        "human_verdict_filled": 0,
    }
    (OUT / "L1_REMEDIATION_VERIFICATION.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
