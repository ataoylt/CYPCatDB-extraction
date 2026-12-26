#!/usr/bin/env python3
"""
Build provenance curation queues D1 / D2 / D3 / R / B-recoverable from Queue B.

Truthfulness-first taxonomy — rows in D1/D2/D3/R must not receive automated LLM span recovery.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

def _write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()), extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Build D1/D2/D3/R provenance curation queues")
    parser.add_argument("--queue-b", type=Path, default=None)
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from provenance_curation import (
        QUEUE_B,
        QUEUE_D1,
        QUEUE_D3,
        QUEUE_R,
        load_deepseek_reports,
        load_md_text,
        screen_row,
    )

    queue_path = args.queue_b or (repo / "output" / "provenance" / "queues" / "queue_b_span_recovery.csv")
    out_dir = args.out_dir or (repo / "output" / "provenance" / "queues")
    out_dir.mkdir(parents=True, exist_ok=True)

    with queue_path.open(encoding="utf-8-sig", newline="") as f:
        queue_b = list(csv.DictReader(f))
    if not queue_b:
        print("Queue B empty — run build_curation_queues.py first")
        return

    ds_reports = load_deepseek_reports(repo / "output" / "provenance")

    buckets: dict[str, list[dict[str, str]]] = defaultdict(list)
    by_status: Counter[str] = Counter()
    by_failure: Counter[str] = Counter()
    by_action: Counter[str] = Counter()

    for row in queue_b:
        rid = row.get("记录ID") or ""
        md_text, _ = load_md_text(row, repo)
        screen = screen_row(row, md_text, ds_reports.get(rid))
        q = screen["curation_queue"]
        out = {**row, **screen, "queue_reason": screen["provenance_failure_reason"]}
        buckets[q].append(out)
        by_status[screen["provenance_status"]] += 1
        by_failure[screen["provenance_failure_reason"]] += 1
        by_action[screen["recommended_action"]] += 1

    for data in buckets.values():
        data.sort(key=lambda r: float(r.get("queue_priority") or 0), reverse=True)

    paths = {
        "queue_d1_source_mismatch": out_dir / "queue_d1_source_mismatch.csv",
        "queue_d2_review_only": out_dir / "queue_d2_review_only.csv",
        "queue_d3_hallucinated_quote": out_dir / "queue_d3_hallucinated_quote.csv",
        "queue_r_review_derived": out_dir / "queue_r_review_derived.csv",
        "queue_b_recoverable": out_dir / "queue_b_recoverable.csv",
    }
    _write_csv(paths["queue_d1_source_mismatch"], buckets[QUEUE_D1])
    _write_csv(paths["queue_d2_review_only"], buckets[QUEUE_R])  # D2 alias
    _write_csv(paths["queue_d3_hallucinated_quote"], buckets[QUEUE_D3])
    _write_csv(paths["queue_r_review_derived"], buckets[QUEUE_R])
    _write_csv(paths["queue_b_recoverable"], buckets[QUEUE_B])

    # PMID clusters for manual curation (D1 + R + recoverable B)
    cluster_rows: list[dict[str, str]] = []
    cluster_source = buckets[QUEUE_D1] + buckets[QUEUE_R] + buckets[QUEUE_B]
    by_pmid: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in cluster_source:
        pmid = (r.get("PubMed_ID") or "").strip()
        if pmid:
            by_pmid[pmid].append(r)
    for pmid, rows in sorted(by_pmid.items(), key=lambda x: (-len(x[1]), x[0])):
        cluster_rows.append(
            {
                "PubMed_ID": pmid,
                "record_count": str(len(rows)),
                "queues": ",".join(sorted({r["curation_queue"] for r in rows})),
                "failure_reasons": ",".join(sorted({r["provenance_failure_reason"] for r in rows})),
                "record_ids": ";".join(r["记录ID"] for r in rows[:20]),
                "title": (rows[0].get("文献标题") or "")[:120],
                "recommended_action": "pmid_cluster_manual",
            }
        )
    pmid_path = out_dir / "pmid_curation_clusters.csv"
    _write_csv(pmid_path, cluster_rows)

    report = {
        "source_queue_b": str(queue_path),
        "queue_b_total": len(queue_b),
        "counts": {
            "D1_source_mismatch": len(buckets[QUEUE_D1]),
            "D2_review_only": len(buckets[QUEUE_R]),
            "D3_hallucinated_quote": len(buckets[QUEUE_D3]),
            "R_review_derived": len(buckets[QUEUE_R]),
            "B_recoverable": len(buckets[QUEUE_B]),
        },
        "by_provenance_status": dict(by_status),
        "by_provenance_failure_reason": dict(by_failure),
        "by_recommended_action": dict(by_action),
        "no_llm_recovery": len(buckets[QUEUE_D1]) + len(buckets[QUEUE_R]) + len(buckets[QUEUE_D3]),
        "files": {k: str(v) for k, v in paths.items()} | {"pmid_curation_clusters": str(pmid_path)},
        "policy": {
            "stop_llm_span_recovery": ["D1", "D2", "D3", "R"],
            "manual_pmid_cluster": ["D1", "R", "B"],
            "publication_cohort": "freeze PCYPCatDB-PUB-v2 separately",
        },
    }
    report_path = out_dir / "provenance_curation_queues.report.json"
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"Queue B screened: {len(queue_b)}")
    print(f"  D1 source_mismatch: {len(buckets[QUEUE_D1])}")
    print(f"  D2/R review_only:   {len(buckets[QUEUE_R])}")
    print(f"  D3 quote_rejected:  {len(buckets[QUEUE_D3])}")
    print(f"  B recoverable:      {len(buckets[QUEUE_B])}")
    print(f"  → no LLM recovery:  {report['no_llm_recovery']}")
    print(f"PMID clusters: {len(cluster_rows)} → {pmid_path}")
    print(f"Report → {report_path}")


if __name__ == "__main__":
    main()
