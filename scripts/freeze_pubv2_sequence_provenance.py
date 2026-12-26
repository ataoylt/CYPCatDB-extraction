#!/usr/bin/env python3
"""
PCYPCatDB-PUB-v2 quality freeze — sequence provenance + completeness reports.

Does NOT chase more sequences. Annotates:
  sequence_available / sequence_source / sequence_confidence /
  sequence_accession / sequence_retrieval_method / gold_sequence_eligible

Gold rule: gold_sequence_eligible = Y only for SEQ_T1|SEQ_T2 (Tier3 inferred excluded).

Also writes:
  - Sequence recovery supplementary table
  - Chemical / reaction completeness JSON
  - FREEZE manifest
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from sequence_provenance import (  # noqa: E402
    MIN_SEQ_AA,
    annotate_sequence_provenance,
    fasta_sequence,
    summarize_sequence_tiers,
    tier_label,
)

MIRROR = Path("/Users/yangliantao/Desktop/程序设计报告/data/releases")

PROV_COLS = [
    "sequence_available",
    "sequence_source",
    "sequence_confidence",
    "sequence_accession",
    "sequence_retrieval_method",
    "gold_sequence_eligible",
    "sequence_length",
]


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _nonempty(val: Any) -> bool:
    return bool(str(val or "").strip())


def chemical_completeness(rows: list[dict[str, str]]) -> dict[str, Any]:
    n = len(rows)
    sub_smi = sum(1 for r in rows if _nonempty(r.get("substrate_smiles")))
    prod_smi = sum(1 for r in rows if _nonempty(r.get("product_smiles")))
    both_smi = sum(
        1
        for r in rows
        if _nonempty(r.get("substrate_smiles")) and _nonempty(r.get("product_smiles"))
    )
    sub_atom = sum(1 for r in rows if _nonempty(r.get("sub_atom_idx")))
    prod_atom = sum(1 for r in rows if _nonempty(r.get("prod_atom_idx")))
    both_atom = sum(
        1 for r in rows if _nonempty(r.get("sub_atom_idx")) and _nonempty(r.get("prod_atom_idx"))
    )
    rc_complete = sum(1 for r in rows if (r.get("rc_label_complete") or "").strip().upper() == "Y")
    methods = Counter((r.get("rc_mapping_method") or "missing").strip() or "missing" for r in rows)
    sub_src = Counter((r.get("substrate_smiles_source") or "missing").strip() or "missing" for r in rows)
    prod_src = Counter((r.get("product_smiles_source") or "missing").strip() or "missing" for r in rows)

    def pct(x: int) -> float:
        return round(100.0 * x / n, 1) if n else 0.0

    return {
        "n_events": n,
        "substrate_smiles": {"filled": sub_smi, "pct": pct(sub_smi)},
        "product_smiles": {"filled": prod_smi, "pct": pct(prod_smi)},
        "both_smiles": {"filled": both_smi, "pct": pct(both_smi)},
        "reaction_center_substrate_atoms": {"filled": sub_atom, "pct": pct(sub_atom)},
        "reaction_center_product_atoms": {"filled": prod_atom, "pct": pct(prod_atom)},
        "atom_mapping_both_sides": {"filled": both_atom, "pct": pct(both_atom)},
        "rc_label_complete_Y": {"filled": rc_complete, "pct": pct(rc_complete)},
        "rc_mapping_method": dict(methods),
        "substrate_smiles_source": dict(sub_src),
        "product_smiles_source": dict(prod_src),
    }


def sequence_recovery_rows(summary: dict[str, Any]) -> list[dict[str, str]]:
    tr = summary["tier_recovery_counts"]
    by_c = summary["by_confidence"]
    return [
        {
            "Tier": "Tier1",
            "confidence": "SEQ_T1",
            "rule": "PDF/literature accession → NCBI/UniProt confirmed; curated UniProt/GenBank/local FASTA",
            "recovery_batch_count": str(tr["Tier1_pdf_accession"]),
            "events_in_cohort": str(by_c.get("SEQ_T1", 0)),
            "gold_eligible": "Y",
        },
        {
            "Tier": "Tier2",
            "confidence": "SEQ_T2",
            "rule": "NCBI Protein Name + Organism reverse search (species/family/length validated)",
            "recovery_batch_count": str(tr["Tier2_ncbi_reverse"]),
            "events_in_cohort": str(by_c.get("SEQ_T2", 0)),
            "gold_eligible": "Y",
        },
        {
            "Tier": "Tier3",
            "confidence": "SEQ_T3",
            "rule": "UniProt family-level inference (supplement only)",
            "recovery_batch_count": str(tr["Tier3_inferred"]),
            "events_in_cohort": str(by_c.get("SEQ_T3", 0)),
            "gold_eligible": "N",
        },
        {
            "Tier": "NONE",
            "confidence": "SEQ_NONE",
            "rule": "Unresolved or non-viable sequence (< min AA)",
            "recovery_batch_count": "",
            "events_in_cohort": str(by_c.get("SEQ_NONE", 0)),
            "gold_eligible": "N",
        },
    ]


def write_csv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cohort",
        type=Path,
        default=REPO / "output/provenance/cohorts/PCYPCatDB-PUB-v2.csv",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=REPO / "output/provenance/releases",
    )
    ap.add_argument("--min-aa", type=int, default=MIN_SEQ_AA)
    ap.add_argument(
        "--clear-nonviable-fasta",
        action="store_true",
        help="Blank enzyme_fasta when AA length < min-aa (keeps source for audit in sequence_source_raw)",
    )
    ap.add_argument("--rebuild-release", action="store_true")
    ap.add_argument("--no-mirror", action="store_true")
    args = ap.parse_args()

    with args.cohort.open(encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)

    # ensure provenance columns exist
    for col in PROV_COLS + ["sequence_source_raw"]:
        if col not in fieldnames:
            fieldnames.append(col)

    annotated: list[dict[str, str]] = []
    n_cleared = 0
    for row in rows:
        # preserve original source before rewrite
        if not (row.get("sequence_source_raw") or "").strip():
            row["sequence_source_raw"] = (row.get("sequence_source") or "").strip()
        ann = annotate_sequence_provenance(row, min_aa=args.min_aa)
        for k, v in ann.items():
            row[k] = v
        # write normalized source back (may be empty if never set)
        if ann["sequence_available"] == "YES":
            row["sequence_source"] = ann["sequence_source"]
        elif args.clear_nonviable_fasta:
            seq = fasta_sequence(row.get("enzyme_fasta") or "")
            if 0 < len(seq) < args.min_aa:
                row["enzyme_fasta"] = ""
                n_cleared += 1
            # keep sequence_source for audit trail of failed/nonviable attempts
            row["sequence_source"] = (row.get("sequence_source_raw") or row.get("sequence_source") or "").strip()
        annotated.append(row)

    # write cohort
    with args.cohort.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(annotated)

    summary = summarize_sequence_tiers(annotated, min_aa=args.min_aa)
    chem = chemical_completeness(annotated)

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    # Supplementary: sequence recovery report
    rec_rows = sequence_recovery_rows(summary)
    rec_csv = out_dir / "PCYPCatDB-PUB-v2_sequence_recovery_report.csv"
    write_csv(
        rec_csv,
        rec_rows,
        [
            "Tier",
            "confidence",
            "rule",
            "recovery_batch_count",
            "events_in_cohort",
            "gold_eligible",
        ],
    )
    rec_json = out_dir / "PCYPCatDB-PUB-v2_sequence_recovery_report.json"
    rec_json.write_text(
        json.dumps(
            {
                "generated_at": datetime.now(timezone.utc).isoformat(),
                "policy": {
                    "gold_excludes": ["SEQ_T3", "SEQ_NONE"],
                    "min_aa": args.min_aa,
                    "confidence_labels": {k: tier_label(k) for k in ("SEQ_T1", "SEQ_T2", "SEQ_T3", "SEQ_NONE")},
                },
                "summary": summary,
                "tiers": rec_rows,
            },
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )

    chem_path = out_dir / "PCYPCatDB-PUB-v2_chemical_completeness.json"
    chem_path.write_text(json.dumps(chem, ensure_ascii=False, indent=2), encoding="utf-8")

    freeze = {
        "cohort": "PCYPCatDB-PUB-v2",
        "frozen_at": datetime.now(timezone.utc).isoformat(),
        "cohort_path": str(args.cohort),
        "cohort_sha256": _sha256_file(args.cohort),
        "n_events": len(annotated),
        "membership_policy": "DO NOT change PUB-v2 membership without explicit authorization",
        "sequence_policy": {
            "stop_blind_coverage_chase": True,
            "min_aa": args.min_aa,
            "gold_sequence_rule": "sequence_available=YES AND sequence_confidence in {SEQ_T1, SEQ_T2}",
            "tier3_in_main_table": True,
            "tier3_in_gold": False,
            "nonviable_fasta_cleared": n_cleared if args.clear_nonviable_fasta else 0,
        },
        "sequence_summary": summary,
        "chemical_completeness": chem,
        "artifacts": {
            "sequence_recovery_csv": str(rec_csv),
            "sequence_recovery_json": str(rec_json),
            "chemical_completeness_json": str(chem_path),
        },
    }
    freeze_path = out_dir / "PCYPCatDB-PUB-v2_FREEZE.json"
    freeze_path.write_text(json.dumps(freeze, ensure_ascii=False, indent=2), encoding="utf-8")

    if args.rebuild_release:
        from export_pubv2_release_table import main as export_main

        # call via subprocess-like argv
        old = sys.argv
        sys.argv = [
            "export_pubv2_release_table.py",
            "--cohort",
            str(args.cohort),
            "--out",
            str(out_dir / "PCYPCatDB-PUB-v2_release_table.csv"),
            "--no-fetch",
        ]
        try:
            export_main()
        finally:
            sys.argv = old

    if not args.no_mirror and MIRROR.is_dir():
        for p in (
            rec_csv,
            rec_json,
            chem_path,
            freeze_path,
            out_dir / "PCYPCatDB-PUB-v2_release_table.csv",
            out_dir / "PCYPCatDB-PUB-v2_release_table.coverage.json",
        ):
            if p.is_file():
                shutil.copy2(p, MIRROR / p.name)

    print(json.dumps(
        {
            "cohort": str(args.cohort),
            "n": len(annotated),
            "sequence_available": summary["sequence_available"],
            "sequence_available_pct": summary["sequence_available_pct"],
            "gold_sequence_eligible": summary["gold_sequence_eligible"],
            "by_confidence": summary["by_confidence"],
            "nonviable_short_sequence": summary["nonviable_short_sequence"],
            "cleared_fasta": n_cleared,
            "freeze": str(freeze_path),
            "chemical": {
                "substrate_smiles_pct": chem["substrate_smiles"]["pct"],
                "product_smiles_pct": chem["product_smiles"]["pct"],
                "atom_mapping_both_pct": chem["atom_mapping_both_sides"]["pct"],
                "rc_label_complete_pct": chem["rc_label_complete_Y"]["pct"],
            },
        },
        ensure_ascii=False,
        indent=2,
    ))


if __name__ == "__main__":
    main()
