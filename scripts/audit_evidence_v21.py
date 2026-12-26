#!/usr/bin/env python3
"""
Finalize PCYPCatDB Evidence Audit v2.1.

Adds non-destructive audit fields, normalizes evidence_status to five levels,
assigns curated evidence types and Gold-E/P/U, computes strict ML eligibility,
and exports QC/audit artifacts. Gold membership/data_tier is never changed.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
PRE_V2 = REPO / "output/provenance/PCYPCatDB_provenance_v3.bak_ev2_20260717_102300.csv"
QUEUE = REPO / "output/provenance/queues/queue_evidence_v2_experimental.csv"
OUT_DIR = REPO / "output/provenance/releases"

CANONICAL_STATUS = (
    "verified_span",
    "retrieved_span",
    "pathway_inferred",
    "no_direct_evidence",
    "unresolved",
)

CURATED_TYPES = (
    "direct_in_vitro",
    "heterologous_validation",
    "in_vivo_metabolic_validation",
    "expression_association",
    "pathway_inference",
    "review_only",
    "unknown",
)

HETEROLOGOUS_MARKERS = (
    "heterologous",
    "transient expression",
    "co-expression",
    "coexpression",
    "co-expressed",
    "n. benthamiana",
    "nicotiana benthamiana",
    "yeast expressing",
    "engineered yeast",
    "transformed strain",
    "agroinfiltrat",
)

DIRECT_ASSAY_MARKERS = (
    "purified",
    "enzyme assay",
    "in vitro",
    "incubated with",
    "microsomal fraction",
    "microsomes",
    "recombinant protein",
    "kinetic",
)


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    cols: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for key in row:
            if key not in seen:
                seen.add(key)
                cols.append(key)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def normalize_status(row: dict[str, str]) -> str:
    detail = (row.get("evidence_status_detail") or row.get("evidence_status") or "").strip()
    level = (row.get("evidence_level") or "").strip()
    span = (row.get("evidence_span") or "").strip()
    original_type = (row.get("original_evidence_type") or row.get("evidence_type") or "").strip()

    if original_type == "Pathway_inference" or detail == "pathway_inferred":
        return "pathway_inferred"
    if detail in ("no_direct_span", "no_direct_evidence"):
        return "no_direct_evidence"
    if level in ("retrieved_high", "retrieved_low", "retrieved_span") and span:
        return "retrieved_span"
    if detail in ("locate_failed", "pending", "rejected", "missing_source", "conflict"):
        return "unresolved"
    if span and (
        detail in ("auto_resolved", "human_curated", "verified_span")
        or level == "verified_span"
    ):
        return "verified_span"
    return "unresolved"


def curated_type(row: dict[str, str], status: str) -> str:
    original = (row.get("original_evidence_type") or row.get("evidence_type") or "").strip()
    level = (row.get("evidence_level") or "").strip()

    if status == "pathway_inferred":
        return "pathway_inference"
    if status == "no_direct_evidence":
        if original == "Review_summary":
            return "review_only"
        if level == "expression_correlation":
            return "expression_association"
        return "pathway_inference"
    if status == "unresolved":
        return "unknown"
    if original == "Review_summary":
        return "review_only"

    text = " ".join(
        str(row.get(k) or "")
        for k in ("supporting_sentence", "evidence_span", "evidence_claim", "ai_notes")
    ).lower()
    heterologous = any(marker in text for marker in HETEROLOGOUS_MARKERS)
    direct_assay = any(marker in text for marker in DIRECT_ASSAY_MARKERS)

    if original == "In vitro":
        if heterologous and not direct_assay:
            return "heterologous_validation"
        return "direct_in_vitro"
    if original == "In vivo":
        if heterologous:
            return "heterologous_validation"
        return "in_vivo_metabolic_validation"
    return "unknown"


def span_confidence(row: dict[str, str], status: str) -> str:
    if status == "retrieved_span":
        return "0.80" if (row.get("evidence_level") or "") == "retrieved_high" else "0.45"
    if status != "verified_span":
        return "0.00"
    raw = (row.get("extraction_confidence") or "").strip()
    try:
        value = float(raw)
        if 0.0 <= value <= 1.0:
            return f"{value:.2f}"
    except ValueError:
        pass
    method = (row.get("span_match_method") or "").strip()
    score = {
        "exact": 1.0,
        "human_curated": 1.0,
        "llm_quote": 0.95,
        "fuzzy": 0.75,
    }.get(method, 0.70)
    return f"{score:.2f}"


def gold_class(row: dict[str, str]) -> str:
    if (row.get("data_tier") or "").strip() != "Gold":
        return ""
    status = (row.get("evidence_status") or "").strip()
    curated = (row.get("curated_evidence_type") or "").strip()
    if status == "verified_span" and curated in {
        "direct_in_vitro",
        "heterologous_validation",
        "in_vivo_metabolic_validation",
    }:
        return "Gold-E"
    if curated in {
        "expression_association",
        "pathway_inference",
        "review_only",
    }:
        return "Gold-P"
    return "Gold-U"


def benchmark_eligible(row: dict[str, str]) -> str:
    both_smiles = bool(
        (row.get("substrate_smiles") or "").strip()
        and (row.get("product_smiles") or "").strip()
    )
    seq_ok = (row.get("gold_sequence_eligible") or "").strip().upper() == "Y"
    rc_ok = (row.get("rc_label_complete") or "").strip().upper() == "Y"
    return (
        "Y"
        if row.get("gold_evidence_class") == "Gold-E"
        and seq_ok
        and both_smiles
        and rc_ok
        else "N"
    )


def qc_report(rows: list[dict[str, str]]) -> dict[str, Any]:
    from sequence_provenance import fasta_sequence

    gold = [r for r in rows if (r.get("data_tier") or "") == "Gold"]
    status = Counter((r.get("evidence_status") or "unknown") for r in rows)
    curated = Counter((r.get("curated_evidence_type") or "unknown") for r in rows)
    gold_classes = Counter((r.get("gold_evidence_class") or "") for r in gold)
    return {
        "dataset": "PCYPCatDB-PUB-v2.1",
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "total_catalytic_events": len(rows),
        "sequence_available": sum(
            len(fasta_sequence(r.get("enzyme_fasta") or "")) >= 50 for r in rows
        ),
        "gold_events": len(gold),
        "direct_evidence_supported": sum(
            r.get("evidence_status") == "verified_span"
            and r.get("curated_evidence_type")
            in {
                "direct_in_vitro",
                "heterologous_validation",
                "in_vivo_metabolic_validation",
            }
            for r in rows
        ),
        "retrieved_span_pending_review": status["retrieved_span"],
        "pathway_inferred": curated["pathway_inference"],
        "expression_association": curated["expression_association"],
        "review_only": curated["review_only"],
        "no_direct_evidence": status["no_direct_evidence"],
        "unresolved": status["unresolved"],
        "both_smiles_available": sum(
            bool((r.get("substrate_smiles") or "").strip())
            and bool((r.get("product_smiles") or "").strip())
            for r in rows
        ),
        "reaction_center_complete": sum(
            (r.get("rc_label_complete") or "").upper() == "Y" for r in rows
        ),
        "gold_sequence_eligible": sum(
            (r.get("gold_sequence_eligible") or "").upper() == "Y" for r in gold
        ),
        "gold_evidence_class": dict(gold_classes),
        "ml_benchmark_eligible": sum(
            (r.get("ml_benchmark_eligible") or "") == "Y" for r in rows
        ),
        "evidence_status": dict(status),
        "curated_evidence_type": dict(curated),
    }


def write_reports(rows: list[dict[str, str]], qc: dict[str, Any]) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "PCYPCatDB-PUB-v2.1_QC.json").write_text(
        json.dumps(qc, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    metrics = [
        ("Total catalytic events", qc["total_catalytic_events"]),
        ("Sequence available (AA≥50)", qc["sequence_available"]),
        ("Gold events", qc["gold_events"]),
        ("Direct evidence supported", qc["direct_evidence_supported"]),
        ("Retrieved span (pending review)", qc["retrieved_span_pending_review"]),
        ("Pathway inferred", qc["pathway_inferred"]),
        ("Expression association", qc["expression_association"]),
        ("Review only", qc["review_only"]),
        ("No direct evidence", qc["no_direct_evidence"]),
        ("Unresolved", qc["unresolved"]),
        ("Both SMILES available", qc["both_smiles_available"]),
        ("Reaction center complete", qc["reaction_center_complete"]),
        ("Gold sequence eligible", qc["gold_sequence_eligible"]),
        ("Strict ML benchmark eligible", qc["ml_benchmark_eligible"]),
    ]
    lines = [
        "# PCYPCatDB-PUB-v2.1 Evidence Audit & QC",
        "",
        f"- Generated: {qc['generated_at']}",
        "- Gold membership is unchanged; Gold-E/P/U is an orthogonal evidence audit.",
        "",
        "## QC metrics",
        "",
        "| Metric | Count |",
        "|---|---:|",
    ]
    lines += [f"| {name} | {value} |" for name, value in metrics]
    lines += [
        "",
        "## Gold evidence classes",
        "",
        "| Class | Count | Definition |",
        "|---|---:|---|",
        f"| Gold-E | {qc['gold_evidence_class'].get('Gold-E', 0)} | Verified direct experimental span |",
        f"| Gold-P | {qc['gold_evidence_class'].get('Gold-P', 0)} | Indirect/pathway/expression/review support |",
        f"| Gold-U | {qc['gold_evidence_class'].get('Gold-U', 0)} | Evidence incomplete or pending audit |",
        "",
        "## Strict ML benchmark",
        "",
        "`Gold-E + gold sequence eligible + both SMILES + rc_label_complete=Y`",
        "",
        f"Eligible events: **{qc['ml_benchmark_eligible']}**",
        "",
    ]
    (OUT_DIR / "PCYPCatDB-PUB-v2.1_QC.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )

    queue_ids = {
        (r.get("记录ID") or "").strip()
        for r in load_csv(QUEUE)
        if (r.get("记录ID") or "").strip()
    }
    audit_cols = (
        "记录ID",
        "PubMed_ID",
        "酶",
        "底物",
        "产物",
        "original_evidence_type",
        "curated_evidence_type",
        "evidence_status",
        "evidence_status_detail",
        "retrieved_span",
        "supporting_sentence",
        "span_confidence",
        "gold_evidence_class",
        "data_tier",
    )
    audit = [
        {key: r.get(key, "") for key in audit_cols}
        for r in rows
        if (r.get("记录ID") or "").strip() in queue_ids
    ]
    write_csv(OUT_DIR / "PCYPCatDB-PUB-v2.1_evidence_audit_375.csv", audit)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()

    rows = load_csv(SSOT)
    original_rows = load_csv(PRE_V2) if PRE_V2.is_file() else rows
    original_by_id = {
        (r.get("记录ID") or "").strip(): r for r in original_rows
    }

    for row in rows:
        rid = (row.get("记录ID") or "").strip()
        if not (row.get("original_evidence_type") or "").strip():
            source = original_by_id.get(rid, row)
            row["original_evidence_type"] = (
                source.get("evidence_type") or row.get("evidence_type") or "Unknown"
            ).strip()
        if not (row.get("evidence_status_detail") or "").strip():
            row["evidence_status_detail"] = (row.get("evidence_status") or "").strip()
        status = normalize_status(row)
        row["evidence_status"] = status
        row["curated_evidence_type"] = curated_type(row, status)
        row["retrieved_span"] = (
            (row.get("evidence_span") or "").strip()
            if status == "retrieved_span"
            else ""
        )
        row["span_confidence"] = span_confidence(row, status)
        row["gold_evidence_class"] = gold_class(row)
        row["ml_benchmark_eligible"] = benchmark_eligible(row)

    qc = qc_report(rows)
    print(json.dumps(qc, ensure_ascii=False, indent=2))

    if not args.apply:
        print("(dry-run; add --apply to write SSOT and reports)")
        return

    backup = SSOT.with_name(
        f"{SSOT.stem}.bak_audit_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv"
    )
    shutil.copy2(SSOT, backup)
    write_csv(SSOT, rows)
    write_reports(rows, qc)
    print(f"SSOT → {SSOT}")
    print(f"backup → {backup}")
    print(f"reports → {OUT_DIR}/PCYPCatDB-PUB-v2.1_QC.*")


if __name__ == "__main__":
    main()
