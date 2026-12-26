#!/usr/bin/env python3
"""
Quote verification QA report — LLM hallucination detection metrics for Methods.

Aggregates DeepSeek span-recovery runs: verified vs rejected quotes.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Build quote verification QA report")
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from provenance_curation import bucket_deepseek_reason, load_deepseek_reports

    provenance = repo / "output" / "provenance"
    merged = load_deepseek_reports(provenance)

    total = len(merged)
    recovered = sum(1 for r in merged.values() if r.get("ok"))
    buckets: Counter[str] = Counter()
    for r in merged.values():
        buckets[bucket_deepseek_reason(r.get("reason", ""))] += 1

    quote_rejected = buckets.get("quote_not_in_fulltext", 0)
    quote_verified = recovered  # passed local verifier + gate

    # Rows with human/auto resolved spans in SSOT
    from provenance_ssot import resolve_production_csv
    import csv

    ssot = resolve_production_csv(repo)
    rows = list(csv.DictReader(ssot.open(encoding="utf-8-sig")))
    gold = [r for r in rows if (r.get("gold_tier") or r.get("data_tier") or "").lower() == "gold"]
    from span_resolver import gold_span_gate

    gate_pass = sum(1 for r in gold if gold_span_gate(r)[0])
    span_resolved = sum(1 for r in gold if (r.get("evidence_span") or "").strip())

    report = {
        "deepseek_span_recovery": {
            "records_screened": total,
            "quote_verified_and_gate_pass": quote_verified,
            "quote_rejected_not_in_fulltext": quote_rejected,
            "hallucination_rejection_rate": round(quote_rejected / total, 4) if total else 0.0,
            "recovery_success_rate": round(recovered / total, 4) if total else 0.0,
            "failure_buckets": dict(buckets),
        },
        "ssot_gold": {
            "gold_total": len(gold),
            "span_resolved": span_resolved,
            "gold_gate_pass": gate_pass,
            "gold_gate_pass_rate": round(gate_pass / len(gold), 4) if gold else 0.0,
        },
        "methods_figure_suggestions": {
            "quote_verified": quote_verified,
            "quote_rejected": quote_rejected,
            "hallucinated_quote": quote_rejected,
            "source_mismatch_terminal": sum(
                1 for r in gold if (r.get("provenance_status") or "") == "source_mismatch"
            ),
        },
        "source_reports": sorted(p.name for p in provenance.glob("span_recovery_deepseek*.json")),
    }

    out = args.out or (provenance / "quote_verification_qa.report.json")
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    print("Quote verification QA")
    print(f"  DeepSeek screened: {total}")
    print(f"  quote verified (recovered): {quote_verified}")
    print(f"  quote rejected (hallucination): {quote_rejected}")
    print(f"  Gold gate pass: {gate_pass}/{len(gold)}")
    print(f"Report → {out}")


if __name__ == "__main__":
    main()
