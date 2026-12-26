#!/usr/bin/env python3
"""Dataset statistics and per-split label distributions for PCYPCat-Bench v1.0."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def _write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", type=Path, default=REPO / "output/pcypcat_bench_v1.0/PCYPCat-Bench_v1.0.csv")
    ap.add_argument("--out", type=Path, default=REPO / "output/pcypcat_bench_v1.0")
    args = ap.parse_args()
    rows = list(csv.DictReader(args.bench.open(encoding="utf-8")))
    gold = [r for r in rows if r["evidence_tier"] == "Gold"]
    silver = [r for r in rows if r["evidence_tier"] == "Silver"]

    def n_ox(xs):
        return sum(r["oxygenation_label"] == "oxygenation" for r in xs)

    def n_nox(xs):
        return sum(r["oxygenation_label"] == "non_oxygenation" for r in xs)

    overview = [
        {"item": "supervised_pool", "n": len(rows), "note": "Gold+Silver training pool"},
        {"item": "gold_evaluation", "n": len(gold), "note": "Gold-only evaluation set"},
        {"item": "silver_train_only", "n": len(silver), "note": "never in test"},
        {"item": "gold_oxygenation", "n": n_ox(gold), "note": "majority class"},
        {"item": "gold_non_oxygenation", "n": n_nox(gold), "note": "reported non-oxygenation events, not inactive"},
        {"item": "pool_oxygenation", "n": n_ox(rows), "note": ""},
        {"item": "pool_non_oxygenation", "n": n_nox(rows), "note": ""},
        {"item": "unique_enzyme_name", "n": len({r["enzyme_name"] for r in rows}), "note": ""},
        {"item": "unique_enzyme_species", "n": len({(r["enzyme_name"], r["species"]) for r in rows}), "note": ""},
        {"item": "unique_sequence_id", "n": len({r["sequence_id"] for r in rows}), "note": ""},
        {"item": "unique_substrate_smiles", "n": len({r["substrate_smiles"] for r in rows}), "note": ""},
        {"item": "unique_scaffold", "n": len({r["scaffold"] for r in rows}), "note": ""},
        {"item": "unique_cyp_family", "n": len({r["cyp_family"] for r in rows}), "note": "split variable only"},
        {"item": "unique_pmid", "n": len({p for r in rows for p in r["pmids"].split("|") if p}), "note": ""},
        {"item": "label_source_values", "n": len(set(r.get("label_source", "") for r in rows)), "note": ";".join(sorted(set(r.get("label_source", "") for r in rows)))},
    ]
    _write_tsv(
        args.out / "dataset_statistics.tsv",
        overview,
        ["item", "n", "note"],
    )

    dist_rows = []
    for split in ("split_scaffold", "split_enzyme_family", "split_paper"):
        for subset in ("train", "test", "exclude"):
            sub = [r for r in split_rows(rows, split, subset)]
            g = [r for r in sub if r["evidence_tier"] == "Gold"]
            s = [r for r in sub if r["evidence_tier"] == "Silver"]
            dist_rows.append(
                {
                    "split": split,
                    "subset": subset,
                    "n": len(sub),
                    "gold": len(g),
                    "silver": len(s),
                    "oxygenation": n_ox(sub),
                    "non_oxygenation": n_nox(sub),
                    "gold_oxygenation": n_ox(g),
                    "gold_non_oxygenation": n_nox(g),
                    "silver_oxygenation": n_ox(s),
                    "silver_non_oxygenation": n_nox(s),
                    "gold_non_ox_fraction": f"{(n_nox(g) / len(g)):.4f}" if g else "",
                }
            )
            for fam, c in Counter(r["reaction_class"] for r in g).most_common():
                dist_rows.append(
                    {
                        "split": split,
                        "subset": f"{subset}:gold_reaction_class:{fam}",
                        "n": c,
                        "gold": c,
                        "silver": 0,
                        "oxygenation": c if fam == "oxygenation" else 0,
                        "non_oxygenation": 0 if fam == "oxygenation" else c,
                        "gold_oxygenation": c if fam == "oxygenation" else 0,
                        "gold_non_oxygenation": 0 if fam == "oxygenation" else c,
                        "silver_oxygenation": 0,
                        "silver_non_oxygenation": 0,
                        "gold_non_ox_fraction": "",
                    }
                )
    _write_tsv(
        args.out / "split_label_distribution.tsv",
        dist_rows,
        [
            "split",
            "subset",
            "n",
            "gold",
            "silver",
            "oxygenation",
            "non_oxygenation",
            "gold_oxygenation",
            "gold_non_oxygenation",
            "silver_oxygenation",
            "silver_non_oxygenation",
            "gold_non_ox_fraction",
        ],
    )
    print("wrote", args.out / "dataset_statistics.tsv")
    print("wrote", args.out / "split_label_distribution.tsv")


def split_rows(rows, col, subset):
    return (r for r in rows if r[col] == subset)


if __name__ == "__main__":
    main()
