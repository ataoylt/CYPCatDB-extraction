#!/usr/bin/env python3
"""Plot the auditable strict-M1 plant reference coverage summary.

This figure deliberately reports only what the completed KEGG plant reference
layer supports.  It does not treat M2 candidates or M3 curator decisions as
accepted mappings and never writes to frozen PCYPCatDB files.
"""
from __future__ import annotations

import csv
import json
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "outputs" / "reference_network_v2"
OUT = DATA / "figures"


def rows(filename: str) -> list[dict[str, str]]:
    with (DATA / filename).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    OUT.mkdir(exist_ok=True)
    reactions = rows("13_PLANT_REFERENCE_REACTIONS.tsv")
    scope = rows("11_KEGG_PLANT_SCOPE_CANDIDATES.tsv")
    availability = rows("12_PLANT_REFERENCE_PATHWAY_AVAILABILITY.tsv")
    mappings = rows("15_PLANT_M1_M2_MAPPING_ROWS.tsv")

    status = Counter(row["cyp_annotation_status"] for row in reactions)
    explicit = [row for row in reactions if row["cyp_annotation_status"] == "CYP_REFERENCE_EDGE_KEGG_GENE_KO"]
    m1 = [row for row in mappings if row["mapping_status"] == "ACCEPTED_M1"]
    m2 = [row for row in mappings if row["mapping_status"] == "CANDIDATE_REVIEW_REQUIRED"]
    by_species = Counter(row["pcyp_source_organism"] for row in explicit)
    by_pathway = Counter(row["reference_map_id"] for row in explicit)

    summary_rows = [
        {"metric": "Plant species with exact KEGG-binomial mapping", "value": sum(r["match_status"] == "EXACT_BINOMIAL_KEGG_PLANT" for r in scope)},
        {"metric": "Frozen PCYPCatDB events in exact-KEGG plant scope", "value": sum(int(r["frozen_event_count"]) for r in scope if r["match_status"] == "EXACT_BINOMIAL_KEGG_PLANT")},
        {"metric": "Plant species-pathway KGML maps", "value": len(availability)},
        {"metric": "Plant reference reaction edges", "value": len(reactions)},
        {"metric": "Explicit CYP reference edges", "value": len(explicit)},
        {"metric": "Accepted M1 mappings", "value": len(m1)},
        {"metric": "M2 review candidates", "value": len(m2)},
    ]
    with (OUT / "Figure_strict_plant_reference_coverage_source.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["metric", "value"], delimiter="\t")
        writer.writeheader(); writer.writerows(summary_rows)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.8})
    fig = plt.figure(figsize=(10.6, 6.8), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05])
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, 0])
    ax_d = fig.add_subplot(grid[1, 1])

    # A: full reference edge classification, with exact KEGG CYP calls only.
    labels = ["Explicit\nCYP", "Non-CYP\nKO", "Unresolved\nKO/gene"]
    values = [status["CYP_REFERENCE_EDGE_KEGG_GENE_KO"], status["NON_CYP_REFERENCE_EDGE_KEGG_GENE_KO"], status["UNRESOLVED_GENE_TO_KO"] + status["UNRESOLVED_NO_KEGG_GENE"]]
    colors = ["#C14D4D", "#AAB7B8", "#E4B363"]
    bars = ax_a.bar(labels, values, color=colors, width=0.62)
    for bar, value in zip(bars, values):
        ax_a.text(bar.get_x() + bar.get_width()/2, max(value, 50) * 1.08, f"{value:,}", ha="center", va="bottom", fontsize=8)
    ax_a.set_yscale("log")
    ax_a.set_ylim(1, max(values) * 6)
    ax_a.set_ylabel("Plant reference reaction edges (log scale)")
    ax_a.set_title("A  KEGG plant-reference edge annotation")
    ax_a.spines[["top", "right"]].set_visible(False)

    # B: this is a strict denominator, not an extrapolated database statistic.
    total_cyp = len(explicit)
    ax_b.barh(["Strict M1 coverage"], [total_cyp], color="#E8E8E8", height=0.48)
    ax_b.barh(["Strict M1 coverage"], [len(m1)], color="#377EB8", height=0.48)
    ax_b.text(total_cyp / 2, 0, f"{len(m1)}/{total_cyp} reference CYP edges\naccepted by M1", ha="center", va="center", fontsize=10, weight="bold")
    ax_b.set_xlim(0, max(1, total_cyp))
    ax_b.set_xlabel("Explicit KEGG CYP reference edges")
    ax_b.set_title("B  Exact, direction-preserving dual-structure mapping")
    ax_b.spines[["top", "right", "left"]].set_visible(False)
    ax_b.set_yticks([])

    # C: denominator construction rather than claim of global coverage.
    names = ["Exact KEGG\nplant species", "Scoped frozen\nEvents", "Species–pathway\nKGML maps"]
    values_c = [
        sum(r["match_status"] == "EXACT_BINOMIAL_KEGG_PLANT" for r in scope),
        sum(int(r["frozen_event_count"]) for r in scope if r["match_status"] == "EXACT_BINOMIAL_KEGG_PLANT"),
        len(availability),
    ]
    b_c = ax_c.bar(names, values_c, color=["#66C2A5", "#8DA0CB", "#FC8D62"], width=0.65)
    for bar, value in zip(b_c, values_c):
        ax_c.text(bar.get_x() + bar.get_width()/2, value * 1.035, f"{value:,}", ha="center", va="bottom")
    ax_c.set_ylim(0, max(values_c) * 1.2)
    ax_c.set_ylabel("Count")
    ax_c.set_title("C  Exact plant-scope construction")
    ax_c.spines[["top", "right"]].set_visible(False)

    # D: raw distribution of explicit CYP edges, preserving sparse result.
    species_labels = list(by_species) or ["None"]
    species_values = [by_species[x] for x in species_labels] or [0]
    d_bars = ax_d.bar(species_labels, species_values, color="#C14D4D", width=0.62)
    for bar, value in zip(d_bars, species_values):
        ax_d.text(bar.get_x() + bar.get_width()/2, value + 0.12, str(value), ha="center", va="bottom")
    ax_d.set_ylim(0, max(species_values + [1]) * 1.35)
    ax_d.set_ylabel("Explicit CYP reference edges")
    ax_d.set_title("D  CYP reference edges by plant species")
    ax_d.spines[["top", "right"]].set_visible(False)
    ax_d.tick_params(axis="x", rotation=20)

    fig.suptitle("PCYPCatDB: strict plant-reference coverage staging", fontsize=11.5, weight="bold")
    # PNG is the primary manuscript-review rendering.  Vector export is
    # intentionally left to a separate short conversion step, avoiding a
    # heavy renderer timeout on constrained local environments.
    fig.savefig(OUT / "Figure_strict_plant_reference_coverage.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    (OUT / "FIGURE_METHODS.md").write_text(
        "# Strict plant-reference coverage figure\n\n"
        "Source: organism-specific KEGG KGML maps for the exact-binomial KEGG plant scope, plus KEGG gene-to-KO links. "
        "An edge is CYP only when a linked gene maps to a KO returned by KEGG's `cytochrome P450` text query. "
        "Numerator: M1, full dual endpoint InChIKey equality in the same direction and species. "
        "M2 connectivity candidates and M3 manual decisions are not counted.\n",
        encoding="utf-8",
    )
    (OUT / "FIGURE_SUMMARY.json").write_text(json.dumps({
        "plant_reference_edges": len(reactions), "explicit_cyp_edges": total_cyp,
        "accepted_m1": len(m1), "m2_review_candidates": len(m2),
        "explicit_cyp_by_pathway": dict(by_pathway), "explicit_cyp_by_species": dict(by_species),
    }, ensure_ascii=False, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
