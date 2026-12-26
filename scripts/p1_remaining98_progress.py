"""Summarise the P1 remaining-98 review progress into a compact report.

Read-only. Reads the per-paper JSONL outputs and the 98-row input list.
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
OUT = ROOT / "outputs/p1_remaining98_review_20261122"


def main() -> None:
    rows = R.load_remaining()
    by_pmid = R.group_by_pmid(rows)
    done_events: dict[str, dict] = {}
    paper_files: dict[str, Path] = {}
    for path in sorted(R.OUT.glob("P1_REVIEW_PMID*_AI独立复核.jsonl")):
        for line in path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            record = json.loads(line)
            if record["event_id"] in {r["event_id"] for r in rows}:
                done_events[record["event_id"]] = record
                paper_files[record["pmid"]] = path

    verdicts = Counter(r["p1_ai_review_verdict"] for r in done_events.values())
    papers_done = sorted(paper_files)
    remaining_pmids = sorted(set(by_pmid) - set(papers_done))
    # Only count papers whose output file was produced for this remaining-98 batch.
    # Older output files from the 1,809-row review can contain events that are also in
    # the remaining list only if the event set overlaps, which it does not; the guard
    # below keeps the paper count tied to actually reviewed events.
    papers_with_events = sorted({r["pmid"] for r in done_events.values()})

    OUT.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now(dt.timezone.utc).isoformat()

    detail = OUT / "P1_REMAINING_98_REVIEW_DETAIL.tsv"
    cols = [
        "event_id", "pmid", "enzyme", "substrate", "product",
        "verdict", "limitation_present", "excerpt_present", "page",
        "paper_output_file", "paper_output_sha256",
    ]
    with detail.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in rows:
            record = done_events.get(row["event_id"])
            if not record:
                continue
            fh.write("\t".join([
                row["event_id"], row["pmid_assigned"], row["enzyme"],
                row["substrate"], row["product"],
                record["p1_ai_review_verdict"],
                "Y" if record["p1_ai_limitation"].strip() else "N",
                "Y" if record["p1_ai_original_pdf_excerpt"].strip() else "N",
                str(record["p1_ai_original_pdf_page"]),
                str(paper_files[row["pmid_assigned"]].relative_to(ROOT)),
                R.sha_file(paper_files[row["pmid_assigned"]]),
            ]) + "\n")

    summary = {
        "scope": "P1_REMAINING_98_AI_SOURCE_REVIEW",
        "total_events": len(rows),
        "total_pmids": len(by_pmid),
        "reviewed_events": len(done_events),
        "reviewed_pmids": len(papers_with_events),
        "remaining_events": len(rows) - len(done_events),
        "remaining_pmids": len(remaining_pmids),
        "verdict_counts": dict(verdicts),
        "verdict_counts_semantics": {
            "VERIFIED": "same-experiment closure of enzyme, substrate, product and conversion",
            "PARTIAL": "source supports the transformation but a specific link or identity is missing",
            "MISATTRIBUTED": "enzyme, product or paper attribution is materially wrong",
            "SECONDARY": "background or citation to another study, not a direct experiment here",
            "NEGATIVE": "the tested condition explicitly lacked the claimed conversion",
            "UNRESOLVED": "concrete gap, not a generic default",
        },
        "human_verdict_rows_filled": sum(
            1 for r in done_events.values() if str(r.get("p1_human_verdict", "")).strip()
        ),
        "formal_db_written_rows": sum(
            1 for r in done_events.values() if str(r.get("formal_db_written", "N")) != "N"
        ),
        "auto_admit_rows": sum(
            1 for r in done_events.values() if str(r.get("auto_admit", "N")) != "N"
        ),
        "remaining_pmid_list": remaining_pmids,
        "detail_tsv": str(detail),
        "detail_tsv_sha256": R.sha_file(detail),
        "utc": stamp,
    }
    (OUT / "P1_REMAINING_98_REVIEW_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps({k: v for k, v in summary.items() if k != "remaining_pmid_list"},
                     ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
