#!/usr/bin/env python3
"""Draw an evidence-bounded biosynthetic landscape from the frozen PCYPCatDB release.

This script deliberately does not calculate pathway coverage or ablation metrics:
the frozen release has no curated reference-pathway denominators.
"""
from __future__ import annotations
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path
import matplotlib
# Always use a non-interactive backend: this is a file-only publication figure.
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
TIERS = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_FIVE_TIER_RELEASE_2949.tsv"
PATHWAY = ROOT / "outputs/outputs/manuscript_figures_20261202/redrawn_current/source_data/Figure5_pathway_candidates.tsv"
DENOMS = ROOT / "outputs/outputs/manuscript_figures_20261202/redrawn_current/source_data/Figure5_pathway_denominators.tsv"
OUT = ROOT / "outputs/frozen_biosynthetic_landscape_20261202"

COLORS = {"GOLD": "#D55E00", "SILVER": "#E69F00", "BRONZE": "#56B4E9", "ISOLATED": "#999999", "EXCLUDED": "#4D4D4D"}
ROLE = {"substrate": "#3B73AF", "product": "#E69F00", "both": "#4E9C68"}

def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def event_id(row: dict) -> str:
    ids = [x.strip() for x in row.get("Linked_Event_IDs", "").split(";") if x.strip()]
    return ids[0] if len(ids) == 1 else ""

def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    master, tiers = read_tsv(MASTER), read_tsv(TIERS)
    print(f"Loaded frozen tables: master={len(master)}, release={len(tiers)}", flush=True)
    tier_by_id = {r["Linked_Event_ID"]: r["GOLD_FIVE_TIER"] for r in tiers}
    rows = [dict(r, tier=tier_by_id.get(event_id(r), "")) for r in master if event_id(r) in tier_by_id]
    gold = [r for r in rows if r["tier"] == "GOLD" and r["Substrate_Name"].strip() and r["Product_Name"].strip() and r["Substrate_Name"].strip() != r["Product_Name"].strip()]

    graph = nx.DiGraph()
    for r in gold:
        graph.add_edge(r["Substrate_Name"].strip(), r["Product_Name"].strip(), reaction_type=r["Reaction_Type"] or "Unclassified")
    components = sorted(nx.weakly_connected_components(graph), key=len, reverse=True)
    display_components = components[:12]
    display_nodes = set().union(*display_components)
    display = graph.subgraph(display_nodes).copy()
    # Component-aware circular placement is deterministic and keeps the figure
    # responsive on a workstation; it also avoids implying a quantitative
    # similarity geometry from a spring layout.
    pos = {}
    for idx, component in enumerate(display_components):
        nodes = sorted(component)
        cx, cy = (idx % 4) * 3.2, -(idx // 4) * 3.2
        radius = 0.65 + 0.045 * len(nodes)
        for j, node in enumerate(nodes):
            angle = 2 * math.pi * j / max(1, len(nodes))
            pos[node] = (cx + radius * math.cos(angle), cy + radius * math.sin(angle))
    substrate_nodes = {r["Substrate_Name"].strip() for r in gold}
    product_nodes = {r["Product_Name"].strip() for r in gold}

    tier_order = ["GOLD", "SILVER", "BRONZE", "ISOLATED", "EXCLUDED"]
    tier_counts = Counter(r["GOLD_FIVE_TIER"] for r in tiers)
    rt_order = ["Hydroxylation", "Oxidation", "Cyclization", "Demethylation", "Epoxidation", "Other"]
    rt_counts = defaultdict(Counter)
    for r in rows:
        label = r["Reaction_Type"] or "Other"
        if label in {"Unknown", "Unclassified", ""}: label = "Other"
        if label not in rt_order: label = "Other"
        rt_counts[label][r["tier"]] += 1
    candidates, denoms = read_tsv(PATHWAY), read_tsv(DENOMS)
    print(f"Prepared network and pathway ledger: gold={len(gold)}, candidates={len(candidates)}", flush=True)
    candidate_counts = Counter(r["pathway_id"] for r in candidates)
    denominator_rows = [{"pathway_name": r["pathway_name"], "biosynthetic_class": r["biosynthetic_class"], "rule_candidates": candidate_counts[r["pathway_id"]]} for r in denoms]

    mpl.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": .6, "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})
    fig = plt.figure(figsize=(183 / 25.4, 145 / 25.4), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, width_ratios=(1.35, 1), height_ratios=(1.1, 1))
    ax_a, ax_b, ax_c, ax_d = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[1, 1])

    # a: network (largest components only, distinctly labelled as such)
    nx.draw_networkx_edges(display, pos, ax=ax_a, edge_color="#B7C1CB", width=.35, alpha=.75, arrows=True, arrowsize=4, node_size=0)
    groups = {"substrate": [], "product": [], "both": []}
    for n in display:
        groups["both" if n in substrate_nodes and n in product_nodes else "substrate" if n in substrate_nodes else "product"].append(n)
    for name, nodes in groups.items():
        nx.draw_networkx_nodes(display, pos, nodelist=nodes, node_size=9, node_color=ROLE[name], ax=ax_a, label=name.capitalize() + (" roles" if name == "both" else " only"), linewidths=0)
    for n in sorted(display, key=lambda x: display.degree(x), reverse=True)[:8]:
        ax_a.text(*pos[n], n[:22], fontsize=5.5, ha="center", va="bottom")
    ax_a.legend(loc="lower left", frameon=False, fontsize=6, ncol=3, handlelength=.5, columnspacing=.8)
    ax_a.set_axis_off(); ax_a.text(0, 1.02, f"Largest 12 components: {len(display)} compounds; {display.number_of_edges()} directed transformations", transform=ax_a.transAxes, fontsize=6.2, color="#3F4A54")

    # b: five-grade composition
    values = [tier_counts[x] for x in tier_order]
    bars = ax_b.barh(tier_order[::-1], values[::-1], color=[COLORS[x] for x in tier_order[::-1]], height=.7)
    for bar, value in zip(bars, values[::-1]): ax_b.text(value + 22, bar.get_y() + bar.get_height()/2, f"{value:,}", va="center", fontsize=6.5)
    ax_b.set_xlabel("Frozen release records"); ax_b.set_xlim(0, max(values) * 1.18); ax_b.spines[["top", "right"]].set_visible(False)

    # c: reaction class by five-tier grading
    left = np.zeros(len(rt_order))
    for tier in tier_order:
        vals = np.array([rt_counts[r][tier] for r in rt_order])
        ax_c.barh(rt_order[::-1], vals[::-1], left=left[::-1], color=COLORS[tier], label=tier, height=.72)
        left += vals
    ax_c.set_xlabel("Frozen release records"); ax_c.spines[["top", "right"]].set_visible(False)
    ax_c.legend(frameon=False, fontsize=5.8, ncol=3, loc="lower right", title="Five-grade release", title_fontsize=5.8)

    # d: pathway mapping status, without denominator-based coverage claims
    names = [r["pathway_name"].replace(" biosynthesis", "") for r in denominator_rows]
    vals = [r["rule_candidates"] for r in denominator_rows]
    y = np.arange(len(names))
    ax_d.barh(y, vals, color="#8C72B4", height=.58, label="Rule candidate")
    for i, v in enumerate(vals):
        if v: ax_d.text(v + .08, i, str(v), va="center", fontsize=6.5, fontweight="bold")
    ax_d.set_yticks(y, names, fontsize=5.7); ax_d.invert_yaxis(); ax_d.set_xlabel("Candidate mappings (not curated)"); ax_d.set_xlim(0, max(vals + [1]) + 1); ax_d.spines[["top", "right"]].set_visible(False)
    ax_d.text(.01, -.16, "0 curated mappings; no reference-pathway denominators available.\nCoverage and ablation percentages are therefore not plotted.", transform=ax_d.transAxes, fontsize=6.2, color="#B44E4E", va="top")

    for label, ax in zip("abcd", (ax_a, ax_b, ax_c, ax_d)): ax.text(-.08, 1.08, label, transform=ax.transAxes, fontsize=9, fontweight="bold", va="top")
    for ext in ("svg", "pdf", "png"):
        print(f"Writing {ext}...", flush=True)
        fig.savefig(OUT / f"Figure_biosynthetic_landscape_frozen.{ext}", dpi=600 if ext == "png" else None, bbox_inches="tight")
    fig.savefig(OUT / "Figure_biosynthetic_landscape_frozen_preview.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    with (OUT / "source_data_network_summary.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=["metric", "value"], delimiter="\t"); writer.writeheader(); writer.writerows([
            {"metric":"frozen_release_records", "value":len(tiers)}, {"metric":"gold_records", "value":tier_counts["GOLD"]}, {"metric":"gold_usable_directed_transformations", "value":len(gold)}, {"metric":"gold_unique_compounds", "value":graph.number_of_nodes()}, {"metric":"gold_weak_components", "value":len(components)}, {"metric":"largest_component_compounds", "value":len(components[0])}, {"metric":"curated_pathway_mappings", "value":0}, {"metric":"rule_candidate_pathway_mappings", "value":len(candidates)}, {"metric":"target_pathways_without_curated_denominator", "value":len(denoms)}])
    with (OUT / "source_data_reaction_type_by_grade.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer=csv.DictWriter(fh,fieldnames=["reaction_type","grade","count"],delimiter="\t");writer.writeheader();writer.writerows({"reaction_type":r,"grade":t,"count":rt_counts[r][t]} for r in rt_order for t in tier_order)
    with (OUT / "FIGURE_METHODS.md").open("w", encoding="utf-8") as fh:
        fh.write("# Frozen biosynthetic landscape\n\nPanels a–c are calculated from the 2026-12-01 frozen master and five-grade release table. Panel d uses the existing frozen-release pathway candidate ledger. Candidate mappings are not curated mappings; no reference-pathway denominator is available. Accordingly, this figure does not report pathway coverage, CYP coverage, total-reaction coverage, network ablation, or biological indispensability.\n")

if __name__ == "__main__": main()
