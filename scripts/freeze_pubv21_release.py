#!/usr/bin/env python3
"""
PCYPCatDB-PUB-v2.1 release freeze.

- Writes the v2.1 evidence schema doc + FREEZE manifest (field semantics locked).
- Exports evidence-gated cohorts from the audited SSOT:
    * Gold-E cohort            (data_tier=Gold AND gold_evidence_class=Gold-E)
    * ML benchmark cohort      (ml_benchmark_eligible=Y)
- Computes an evidence-aware dataset overview (adds evidence_resolution_rate).
- Never mutates SSOT membership or data_tier.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
COHORT_DIR = REPO / "output/provenance/cohorts"
OUT_DIR = REPO / "output/provenance/releases"
MIRROR_DIR = Path("/Users/yangliantao/Desktop/程序设计报告/data/releases")

# v2.1 frozen evidence schema — DO NOT silently change field meanings after freeze.
EVIDENCE_SCHEMA = {
    "original_evidence_type": "Evidence type as first extracted (pre-audit). Immutable audit trail.",
    "curated_evidence_type": (
        "Post-audit type: direct_in_vitro | heterologous_validation | "
        "in_vivo_metabolic_validation | expression_association | pathway_inference | "
        "review_only | unknown."
    ),
    "evidence_status": (
        "Final evidence conclusion (5 levels): verified_span | retrieved_span | "
        "pathway_inferred | no_direct_evidence | unresolved."
    ),
    "evidence_status_detail": "Legacy extraction-lifecycle status kept for provenance audit.",
    "evidence_level": "Fine-grained audit tag (verified_span/retrieved_high/low/expression_correlation/...).",
    "evidence_level_code": "Orthogonal evidence strength: E3 direct | E2 correlation | E1 inference | E0 none.",
    "supporting_sentence": "Human-readable sentence (LLM-normalized) describing the catalytic event.",
    "retrieved_span": "Verbatim MD window located for retrieved_span rows (needs spot-check).",
    "span_confidence": "Localization confidence in [0,1] for the stored span.",
    "gold_evidence_class": "Within Gold only: Gold-E experimental | Gold-P inferred | Gold-U incomplete.",
    "ml_benchmark_eligible": "Y iff Gold-E AND gold sequence eligible AND both SMILES AND rc_label_complete=Y.",
}

E_LEVELS = ("E3", "E2", "E1", "E0")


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


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def overview(rows: list[dict[str, str]]) -> dict[str, Any]:
    from sequence_provenance import fasta_sequence

    total = len(rows)
    status = Counter(r.get("evidence_status") for r in rows)
    gold = [r for r in rows if (r.get("data_tier") or "") == "Gold"]
    gold_class = Counter(r.get("gold_evidence_class") for r in gold)
    # resolution rate = evidence-supported events / total (verified + retrieved reviewed)
    resolved = status["verified_span"] + status["retrieved_span"]
    return {
        "total_catalytic_events": total,
        "direct_evidence_supported": status["verified_span"],
        "retrieved_span_pending_review": status["retrieved_span"],
        "pathway_inferred": status["pathway_inferred"],
        "no_direct_evidence": status["no_direct_evidence"],
        "unresolved": status["unresolved"],
        "evidence_resolution_rate": round(resolved / total, 4) if total else 0.0,
        "direct_evidence_rate": round(status["verified_span"] / total, 4) if total else 0.0,
        "sequence_available": sum(
            len(fasta_sequence(r.get("enzyme_fasta") or "")) >= 50 for r in rows
        ),
        "gold_events": len(gold),
        "gold_E": gold_class.get("Gold-E", 0),
        "gold_P": gold_class.get("Gold-P", 0),
        "gold_U": gold_class.get("Gold-U", 0),
        "ml_benchmark_eligible": sum(
            (r.get("ml_benchmark_eligible") or "") == "Y" for r in rows
        ),
        "evidence_level_totals": {
            lv: sum(r.get("evidence_level_code") == lv for r in rows) for lv in E_LEVELS
        },
    }


COHORT_COLS = [
    "记录ID", "PubMed_ID", "酶", "基因", "底物", "产物",
    "substrate_smiles", "product_smiles", "reaction_type",
    "sub_atom_idx", "prod_atom_idx", "rc_changed_bonds", "rc_label_complete",
    "enzyme_fasta", "sequence_confidence", "gold_sequence_eligible",
    "accepted_organism_name", "source_organism",
    "data_tier", "gold_tier",
    "original_evidence_type", "curated_evidence_type",
    "evidence_status", "evidence_level_code", "supporting_sentence",
    "evidence_span", "span_confidence", "gold_evidence_class", "ml_benchmark_eligible",
]


def project(row: dict[str, str]) -> dict[str, str]:
    out = {c: row.get(c, "") for c in COHORT_COLS}
    out["cohort_id"] = "PCYPCatDB-PUB-v2.1"
    return out


def main() -> None:
    rows = load_csv(SSOT)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    COHORT_DIR.mkdir(parents=True, exist_ok=True)

    gold_e = [
        project(r)
        for r in rows
        if (r.get("data_tier") or "") == "Gold"
        and (r.get("gold_evidence_class") or "") == "Gold-E"
    ]
    benchmark = [
        project(r) for r in rows if (r.get("ml_benchmark_eligible") or "") == "Y"
    ]

    gold_e_path = COHORT_DIR / "PCYPCatDB-PUB-v2.1_Gold-E.csv"
    bench_path = COHORT_DIR / "PCYPCatDB-PUB-v2.1_benchmark.csv"
    write_csv(gold_e_path, gold_e)
    write_csv(bench_path, benchmark)

    ov = overview(rows)
    manifest = {
        "dataset": "PCYPCatDB-PUB-v2.1",
        "frozen_at": datetime.now(timezone.utc).isoformat(),
        "ssot": str(SSOT),
        "ssot_sha256": sha256_file(SSOT),
        "membership_policy": "PUB-v2 membership (1149) unchanged; data_tier unchanged.",
        "evidence_model": {
            "dimension_1_evidence_strength": ["E3", "E2", "E1", "E0"],
            "dimension_2_data_tier": ["Gold", "Silver", "Bronze", "Quarantine", "Special"],
            "gold_evidence_class": ["Gold-E", "Gold-P", "Gold-U"],
        },
        "evidence_schema": EVIDENCE_SCHEMA,
        "cohorts": {
            "Gold-E": {"path": str(gold_e_path), "n": len(gold_e),
                       "sha256": sha256_file(gold_e_path)},
            "benchmark": {"path": str(bench_path), "n": len(benchmark),
                          "sha256": sha256_file(bench_path),
                          "rule": "Gold-E AND gold_sequence_eligible AND both SMILES AND rc_label_complete=Y"},
        },
        "dataset_overview": ov,
    }
    manifest_path = OUT_DIR / "PCYPCatDB-PUB-v2.1_FREEZE.json"
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")

    # schema doc
    schema_lines = [
        "# PCYPCatDB-PUB-v2.1 Evidence Schema (frozen)",
        "",
        f"- Frozen at: {manifest['frozen_at']}",
        "- Two orthogonal dimensions: evidence strength (E0-E3) and data completeness (tier).",
        "- Gold membership and data_tier are frozen; the audit layer is additive.",
        "",
        "## Fields",
        "",
        "| Field | Meaning |",
        "|---|---|",
    ]
    schema_lines += [f"| `{k}` | {v} |" for k, v in EVIDENCE_SCHEMA.items()]
    schema_lines += [
        "",
        "## Cohorts",
        "",
        f"- `Gold-E`: {len(gold_e)} events (experimentally supported Gold).",
        f"- `benchmark`: {len(benchmark)} events (ML-ready, information-leakage split done downstream).",
        "",
        "## Dataset overview",
        "",
        "| Metric | Value |",
        "|---|---:|",
        f"| Total catalytic events | {ov['total_catalytic_events']} |",
        f"| Direct evidence supported | {ov['direct_evidence_supported']} |",
        f"| Evidence resolution rate | {ov['evidence_resolution_rate']:.1%} |",
        f"| Sequence available | {ov['sequence_available']} |",
        f"| Gold events | {ov['gold_events']} |",
        f"| Gold-E | {ov['gold_E']} |",
        f"| Gold-P | {ov['gold_P']} |",
        f"| Gold-U | {ov['gold_U']} |",
        f"| ML benchmark eligible | {ov['ml_benchmark_eligible']} |",
        "",
    ]
    schema_path = OUT_DIR / "PCYPCatDB-PUB-v2.1_SCHEMA.md"
    schema_path.write_text("\n".join(schema_lines), encoding="utf-8")

    # mirror cohorts + manifest to desktop project release dir
    mirrored = []
    if MIRROR_DIR.is_dir():
        import shutil

        for src in (gold_e_path, bench_path, manifest_path, schema_path):
            dst = MIRROR_DIR / src.name
            shutil.copy2(src, dst)
            mirrored.append(str(dst))

    print(json.dumps(ov, ensure_ascii=False, indent=2))
    print(f"\nGold-E cohort  → {gold_e_path} ({len(gold_e)})")
    print(f"benchmark cohort → {bench_path} ({len(benchmark)})")
    print(f"FREEZE manifest → {manifest_path}")
    print(f"schema doc → {schema_path}")
    if mirrored:
        print("mirrored →\n  " + "\n  ".join(mirrored))


if __name__ == "__main__":
    main()
