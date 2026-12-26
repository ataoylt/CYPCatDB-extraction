#!/usr/bin/env python3
"""Write model_input_manifest.tsv (no model training)."""

from __future__ import annotations

import csv
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
BENCH = REPO / "output/pcypcat_bench_v1.0/PCYPCat-Bench_v1.0.csv"
OUT = REPO / "output/pcypcat_bench_v1.0/model_input_manifest.tsv"


def main() -> None:
    rows = list(csv.DictReader(BENCH.open(encoding="utf-8")))
    fields = [
        "event_id",
        "sequence_id",
        "substrate_smiles",
        "label",
        "split_scaffold",
        "split_family",
        "split_paper",
        "evidence_tier",
        "label_source",
    ]
    with OUT.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(
                {
                    "event_id": r["event_id"],
                    "sequence_id": r["sequence_id"],
                    "substrate_smiles": r["substrate_smiles"],
                    "label": r["oxygenation_label"],
                    "split_scaffold": r["split_scaffold"],
                    "split_family": r["split_enzyme_family"],
                    "split_paper": r["split_paper"],
                    "evidence_tier": r["evidence_tier"],
                    "label_source": r.get("label_source", "inherited_from_event_reaction_type"),
                }
            )
    print("wrote", OUT, "n", len(rows))


if __name__ == "__main__":
    main()
