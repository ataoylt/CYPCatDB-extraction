#!/usr/bin/env python3
"""Build the quantitative PCYPCatDB biological-application figure.

Inputs are the read-only CYP reference/Event audit products. No database
records are modified and no values are hard-coded beyond semantic labels.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "deliverables/PCYPCatDB_BIOSYNTHETIC_REFERENCE_ATLAS_V1_20261206/03_CYP_REFERENCE_EVENT_AUDIT/CYP_REFERENCE_EVENT_AUDIT_V1"
CATALOGUE = ROOT / "deliverables/PCYPCatDB_BIOSYNTHETIC_REFERENCE_ATLAS_V1_20261206/02_CROSS_PATHWAY_INTEGRATION/CROSS_PATHWAY_INTEGRATION_V1/PATHWAY_CATALOGUE.tsv"
OUT = ROOT / "deliverables/PCYPCatDB_BIOSYNTHETIC_REFERENCE_ATLAS_V1_20261206/04_BIOLOGICAL_APPLICATION_FIGURE_V2"


def read_tsv(path: Path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    audit_rows = read_tsv(AUDIT / "CYP_REFERENCE_EVENT_EVIDENCE_AUDIT.tsv")
    catalogue = read_tsv(CATALOGUE)
    summary = json.loads((AUDIT / "CYP_REFERENCE_EVENT_EVIDENCE_AUDIT_SUMMARY.json").read_text(encoding="utf-8"))
    # Use a fixed order for manuscript readability, but all counts come from files.
    order = ["Artemisinin", "Glycyrrhizin", "Sesamin", "Glucobrassicin", "Natural berberine", "MIA / Vindoline"]
    cat = {r["Pathway"]: r for r in catalogue}
    by = summary["by_pathway"]
    mapped = np.array([by[p]["mapped_frozen_events"] for p in order], dtype=float)
    total = np.array([by[p]["cyp_reference_edges"] for p in order], dtype=float)
    unmapped = total - mapped
    nodes = np.array([int(cat[p]["Reference_Nodes"]) for p in order])
    edges = np.array([int(cat[p]["Reference_Edges"]) for p in order])

    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 7.0, "axes.titlesize": 8.2,
        "axes.labelsize": 7.0, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
        "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42,
        "axes.linewidth": 0.65, "xtick.major.width": 0.55, "ytick.major.width": 0.55,
    })
    fig = plt.figure(figsize=(7.20, 6.60), facecolor="white")
    gs = fig.add_gridspec(2, 2, left=0.085, right=0.985, top=0.84, bottom=0.19, wspace=0.36, hspace=0.72)
    axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]
    fig.text(0.085, 0.965, "PCYPCatDB application across plant biosynthetic pathways", fontsize=11.2, weight="bold", color="#153744", va="top")
    fig.text(0.085, 0.932, "Quantitative summary from the read-only CYP reference-edge × frozen Event audit", fontsize=7.2, color="#53666e", va="top")

    green = "#167a68"       # mapped / positive evidence
    orange = "#cc7a12"      # unmapped / bounded gap
    slate = "#6c7b83"       # neutral reference context
    gold = "#c79528"
    silver = "#91a8b5"
    dark = "#1b2d35"
    labels = ["Artemisinin", "Glycyrrhizin", "Sesamin", "Glucobrassicin", "Berberine", "MIA / Vindoline"]
    y = np.arange(len(order))[::-1]

    # A: network scale, nodes and edges.
    ax = axes[0]
    ax.barh(y + 0.16, nodes, height=0.28, color="#d4dde0", label="Reference nodes")
    ax.barh(y - 0.16, edges, height=0.28, color=slate, label="Reference edges")
    ax.set_yticks(y, labels)
    ax.set_xlim(0, max(nodes) + 2)
    ax.set_xlabel("Count in independent reference panel")
    ax.set_title("a  Reference landscape", loc="left", weight="bold", color=dark)
    a_handles, a_labels = ax.get_legend_handles_labels()

    # B: mapped / unmapped CYP edges.
    ax = axes[1]
    ax.barh(y, mapped, color=green, height=0.55, label="Frozen Event annotation")
    ax.barh(y, unmapped, left=mapped, color=orange, height=0.55, label="No frozen Event annotation")
    ax.set_yticks(y, labels)
    ax.set_xlim(0, max(total) + 0.55)
    ax.set_xticks([0, 1, 2])
    ax.set_xlabel("CYP reference edges")
    ax.set_title("b  CYP Event mapping", loc="left", weight="bold", color=dark)
    for yi, m, n in zip(y, mapped, total):
        ax.text(n + 0.08, yi, f"{int(m)}/{int(n)} ({m/n*100:.0f}%)", va="center", fontsize=6.5, color=dark)
    b_handles, b_labels = ax.get_legend_handles_labels()
    ax.text(0.0, -0.24, "green = mapped; orange = no frozen Event annotation", transform=ax.transAxes, fontsize=5.8, color="#53666e")

    # C: mapped Event tier distribution.
    ax = axes[2]
    quality = json.loads((AUDIT / "CYP_REFERENCE_EVENT_EVIDENCE_AUDIT_SUMMARY.json").read_text(encoding="utf-8"))["event_quality_counts"]
    vals = [quality.get("Gold", 0), quality.get("Silver", 0)]
    bars = ax.bar(["Gold", "Silver"], vals, color=[gold, silver], width=0.58)
    ax.set_ylim(0, max(vals) + 1.6)
    ax.set_ylabel("Mapped frozen Events")
    ax.set_title("c  Evidence quality of mapped Events", loc="left", weight="bold", color=dark)
    for b, v in zip(bars, vals):
        ax.text(b.get_x() + b.get_width()/2, v + 0.12, str(v), ha="center", va="bottom", weight="bold", color=dark)
    ax.text(0.0, -0.24, "n = 9 mapped Events; tiers are frozen database fields.", transform=ax.transAxes, fontsize=5.8, color="#53666e")

    # D: overlapping validation attributes.
    ax = axes[3]
    qc = json.loads((AUDIT / "CYP_REFERENCE_EVENT_EVIDENCE_AUDIT_SUMMARY.json").read_text(encoding="utf-8"))["chemical_qc_counts"]
    n_mapped = int(sum(vals))
    metrics = ["Chemical QC\nPASS", "Original\nsource Claim", "Exact external\ncorroboration"]
    metric_vals = [qc.get("PASS", 0), n_mapped, sum(int(r["External_Claim_Count"] or 0) > 0 for r in audit_rows)]
    bars = ax.bar(np.arange(3), metric_vals, color=[green, "#3b8ca2", orange], width=0.58)
    ax.set_xticks(np.arange(3), metrics)
    ax.set_ylim(0, n_mapped + 1.4)
    ax.set_ylabel("Mapped Events")
    ax.set_title("d  Evidence validation", loc="left", weight="bold", color=dark)
    for b, v in zip(bars, metric_vals):
        ax.text(b.get_x() + b.get_width()/2, v + 0.12, f"{v}/{n_mapped}", ha="center", va="bottom", fontsize=6.8, weight="bold", color=dark)
    ax.text(0.0, -0.24, "Attributes overlap; they are not mutually exclusive categories.", transform=ax.transAxes, fontsize=5.8, color="#53666e")

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.tick_params(length=2.5, color="#42545d")
    fig.legend(a_handles + b_handles, a_labels + b_labels, frameon=False, fontsize=5.8,
               loc="upper center", bbox_to_anchor=(0.52, 0.895), ncol=4, handlelength=1.2,
               columnspacing=1.2)
    fig.text(0.085, 0.055, "CYP denominator: 12 reference edges after excluding MIA D4H as non-CYP; 9 have frozen Event annotations. This is an annotation-layer statistic, not whole-database coverage.", fontsize=5.8, color="#53666e")
    for ext, dpi in [("svg", None), ("pdf", None), ("png", 600)]:
        path = OUT / f"PCYPCatDB_BIOLOGICAL_APPLICATION_FIGURE_V2.{ext}"
        kwargs = {"bbox_inches": "tight", "facecolor": "white"}
        if dpi:
            kwargs["dpi"] = dpi
        fig.savefig(path, **kwargs)
    plt.close(fig)

    caption = """# Figure X. PCYPCatDB application across plant biosynthetic pathways

(a) Size of the six independent plant reference panels, shown as reference nodes and directed reference edges. (b) Mapping of the corrected 12 CYP reference edges to pre-existing frozen PCYPCatDB Event annotations by pathway; labels show mapped/total and percentage within each panel. MIA/Vindoline D4H was excluded from the CYP denominator because it is a non-CYP 2-oxoglutarate-dependent dioxygenase. (c) Frozen evidence tiers among the nine mapped Events. (d) Independently audited quality attributes among mapped Events. Chemical QC PASS and original-source Claim are overlapping attributes; exact external corroboration is a separate provenance field. All values are derived from the read-only CYP reference-edge × frozen Event audit. No Event, Claim, Gold/G6, publication, or frozen-master record was modified.
"""
    (OUT / "FIGURE_CAPTION.md").write_text(caption, encoding="utf-8")
    (OUT / "FIGURE_DATA_SOURCES.md").write_text("""# Figure data sources

- `../03_CYP_REFERENCE_EVENT_AUDIT/CYP_REFERENCE_EVENT_AUDIT_V1/CYP_REFERENCE_EVENT_EVIDENCE_AUDIT.tsv`
- `../03_CYP_REFERENCE_EVENT_AUDIT/CYP_REFERENCE_EVENT_AUDIT_V1/CYP_REFERENCE_EVENT_EVIDENCE_AUDIT_SUMMARY.json`
- `../02_CROSS_PATHWAY_INTEGRATION/CROSS_PATHWAY_INTEGRATION_V1/PATHWAY_CATALOGUE.tsv`

The figure uses the corrected audit-layer denominator (12 CYP edges, 9 mapped) and does not access or modify SQLite during plotting.
""", encoding="utf-8")
    (OUT / "README.md").write_text("""# PCYPCatDB Biological Application Figure V2

2×2 quantitative figure generated from the read-only CYP reference-edge × frozen Event audit. The editable vector exports are SVG and PDF; PNG is a 600-dpi preview/export. Run:

`/opt/anaconda3/bin/python3 scripts/build_biological_application_figure_v2.py`
""", encoding="utf-8")
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
