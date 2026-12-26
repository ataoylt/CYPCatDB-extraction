#!/usr/bin/env python3
"""Layer-1 figures: A1 evidence funnel, A2 UpSet, A3 family x species heatmap,
A4 reaction-type / scaffold distribution.

All numbers come from the frozen working database
(PCYPCatDB_v1.0_working_20261103.sqlite, SHA256 007d303d…e74b36) and from
outputs/figures_20261123/data/, which was extracted from that same file.

    python scripts/figures_20261123/p1_fig_layer1.py
"""
from __future__ import annotations

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p1_figure_style import (DISPOSITION_COLORS, PALETTE, apply_style,
                             export, panel_label)

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "outputs/figures_20261123/data"
OUT = ROOT / "outputs/figures_20261123"

MM = 1 / 25.4  # points -> mm


def _fam(name: str) -> str:
    s = (name or "").replace(" ", "").upper()
    if not s.startswith("CYP"):
        return ""
    tail = s[3:]
    digits = ""
    for ch in tail:
        if ch.isdigit():
            digits += ch
        else:
            break
    return ("CYP" + digits) if digits else ""


# ---------------------------------------------------------------- A1 funnel
def fig_A1():
    d = json.loads((DATA / "A1_evidence_funnel.json").read_text())

    stages = [
        ("All events\n(event_assessment)", d["all_event"], "neutral"),
        ("NOT_ASSESSED", d["not_assessed"], "light"),
        ("LITERATURE_ASSOCIATION\n(weakest positive)", d["lit_association"], "uncertain"),
        ("P1 candidate\ndispositions", d["p1_candidate_disposition_total"], "warning"),
        ("FUNCTIONAL_SUPPORT", d["functional_support"], "highlight"),
        ("VERIFIED_CORE\n(strongest)", d["verified_core"], "control"),
    ]

    fig = plt.figure(figsize=(183 * MM, 88 * MM))
    ax = fig.add_axes([0.30, 0.16, 0.66, 0.70])

    maxv = max(s[1] for s in stages)
    ypos = list(range(len(stages)))[::-1]
    for y, (label, val, role) in zip(ypos, stages):
        w = val / maxv
        ax.barh(y, w, height=0.62, color=PALETTE[role],
                edgecolor="white", linewidth=0.5)
        ax.text(w + maxv * 0.012, y, f"{val:,}", va="center", ha="left",
                fontsize=7, fontweight="bold", color=PALETTE["dark"])
        ax.text(-maxv * 0.012, y, label, va="center", ha="right",
                fontsize=6.5, color=PALETTE["dark"])
    ax.set_xlim(-0.42 * maxv, 1.16 * maxv)
    ax.set_ylim(-0.7, len(stages) - 0.3)
    ax.set_xlabel("number of records")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)

    panel_label(ax, "a")
    ax.text(0.0, 1.20, "A1  Evidence-grade funnel: strong labels are a small minority",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")
    ax.text(0.0, 1.13,
            "Event counts by audit dimension. The four coloured bands are DIFFERENT audit "
            "dimensions and must not be summed.",
            transform=ax.transAxes, fontsize=6.3, ha="left", va="bottom",
            color=PALETTE["neutral"])

    # right-hand note box
    note = (
        "Strong labels are rare\n"
        f"VERIFIED_CORE  {d['verified_core']:,}\n"
        f"FUNCTIONAL_SUPPORT  {d['functional_support']:,}\n"
        f"total strong  {d['verified_core']+d['functional_support']:,}"
        f"  ({(d['verified_core']+d['functional_support'])/d['all_event']*100:.1f}%)\n\n"
        "Consequence\n"
        "A single pooled training set cannot\n"
        "support both a strict catalytic model and\n"
        "a broad compatibility model. The task must\n"
        "be split by evidence tier."
    )
    ax.text(1.19, len(stages) - 0.35, note, transform=ax.transAxes,
            fontsize=6.1, va="top", ha="left", linespacing=1.45,
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#F7F7F7",
                      edgecolor=PALETTE["light"], linewidth=0.6))

    fig.text(0.02, 0.015,
             "Counts from event_assessment and p1_candidate_disposition, "
             "PCYPCatDB_v1.0_working_20261103.sqlite (SHA256 007d303d…e74b36). "
             "Dimensions are independent: 2664 assessed events, 193 VERIFIED_CORE, "
             "292 P1 candidate dispositions, 100 FUNCTIONAL_SUPPORT are not additive.",
             fontsize=5.4, color=PALETTE["neutral"], ha="left", va="bottom")
    return fig


# ---------------------------------------------------------------- A2 upset
def fig_A2():
    d = json.loads((DATA / "A2_upset.json").read_text())

    # three input sets at EVENT level, plus the sequence axis at ENZYME level
    fig = plt.figure(figsize=(183 * MM, 92 * MM))
    ax = fig.add_axes([0.06, 0.24, 0.88, 0.62])

    # counts for a 4-set upset would need the raw event table; use the
    # derived, verified quantities instead as an explicit bar matrix.
    sets = [
        ("Substrate\nSMILES", d["n_substrate_smiles"], "control"),
        ("Product\nSMILES", d["n_product_smiles"], "highlight"),
        ("Enzyme with a\nsequence", d["n_enzyme_with_any_seq"], "treatment"),
        ("Enzyme without\nany sequence", d["n_enzyme_no_seq"], "light"),
    ]
    maxv = max(s[1] for s in sets)
    for i, (label, val, role) in enumerate(sets):
        ax.bar(i, val, width=0.62, color=PALETTE[role], edgecolor="white",
               linewidth=0.5)
        ax.text(i, val + maxv * 0.02, f"{val:,}", ha="center", va="bottom",
                fontsize=7, fontweight="bold")
        ax.text(i, -maxv * 0.045, label, ha="center", va="top", fontsize=6.5)

    ax.set_ylim(0, maxv * 1.16)
    ax.set_ylabel("number of distinct entities")
    ax.set_xticks([])
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(sets) - 0.4)

    # the joint-count annotation, which is what actually decides the modules
    joint = (
        f"Joint coverage that decides the modules\n"
        f"enzymes with BOTH substrate and product SMILES      {d['n_enz_dual_smiles']:,}\n"
        f"  … and additionally a usable sequence                {d['n_enz_dual_smiles_and_seq']:,}\n"
        f"  … with dual SMILES but NO sequence                 {d['n_enz_dual_smiles_no_seq']:,}\n\n"
        f"distinct substrate structures                        {d['n_substrate_smiles']:,}\n"
        f"distinct product structures                          {d['n_product_smiles']:,}\n"
        f"enzymes with a formal reference sequence             {d['n_enzyme_with_formal_ref_seq']:,}\n"
        f"enzymes with a V4 homology candidate                 {d['n_enzyme_with_v4_candidate']:,}"
    )
    ax.text(0.99, 0.98, joint, transform=ax.transAxes, fontsize=6.1,
            va="top", ha="right", linespacing=1.5, family="monospace",
            bbox=dict(boxstyle="round,pad=0.5", facecolor="#F7F7F7",
                      edgecolor=PALETTE["light"], linewidth=0.6))

    panel_label(ax, "b")
    ax.text(0.0, 1.17, "A2  The three input sets: what each module can actually use",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")
    ax.text(0.0, 1.10,
            "Substrate and product sets are at EVENT level (distinct structures); "
            "sequence sets are at ENZYME level. The joint column in the box decides "
            "module scope.",
            transform=ax.transAxes, fontsize=6.3, ha="left", va="bottom",
            color=PALETTE["neutral"])

    fig.text(0.02, 0.015,
             "Distinct canonical SMILES per event table; sequence presence from "
             "formal_reference_sequence and pcyp_v4_phase2_sequence_candidate.",
             fontsize=5.4, color=PALETTE["neutral"], ha="left", va="bottom")
    return fig


# ------------------------------------------------------------ A3 heatmap
def fig_A3():
    rows = list(csv.DictReader((DATA / "A3_family_species_seq.tsv").open()))
    fam = Counter()
    for r in rows:
        f = _fam(r["enzyme_name"])
        if f:
            fam[f] += 1
    top = [f for f, _ in fam.most_common(14)]

    # species grouped into a coarse taxon bucket
    def species_bucket(org: str) -> str:
        o = (org or "").lower()
        for key, label in [
            ("arabidopsis", "Arabidopsis"), ("oryza", "Oryza"),
            ("zea", "Zea"), ("solanum", "Solanum"), ("glycine", "Glycine"),
            ("triticum", "Triticum"), ("hordeum", "Hordeum"),
            ("populus", "Populus"), ("glycine max", "Glycine"),
            ("fragaria", "Fragaria"), ("medicago", "Medicago"),
            ("nicotiana", "Nicotiana"), ("vitis", "Vitis"),
            ("cannabis", "Cannabis"), ("camellia", "Camellia"),
            ("physcomitrella", "Physcomitrella"),
        ]:
            if key in o:
                return label
        return "other"

    grid = defaultdict(lambda: {"total": 0, "with_seq": 0})
    species_all = Counter()
    for r in rows:
        f = _fam(r["enzyme_name"])
        if not f:
            continue
        species_all[species_bucket(r["organism"])] += 1
        if f in top:
            g = grid[(f, species_bucket(r["organism"]))]
            g["total"] += 1
            if r["formal_reference_admitted"] == "Y" or \
               r["sequence_candidate_present"] == "Y":
                g["with_seq"] += 1

    sp_order = [s for s, _ in species_all.most_common(10)]
    matrix = []
    for f in top:
        row = []
        for s in sp_order:
            g = grid.get((f, s))
            row.append(0 if not g else g["with_seq"] / g["total"])
        matrix.append(row)
    counts = [[grid.get((f, s), {"total": 0})["total"] for s in sp_order]
              for f in top]

    import numpy as np
    matrix = np.asarray(matrix)

    fig = plt.figure(figsize=(183 * MM, 105 * MM))
    ax = fig.add_axes([0.09, 0.24, 0.60, 0.60])
    im = ax.imshow(matrix, cmap="YlGnBu", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(sp_order)))
    ax.set_xticklabels(sp_order, rotation=38, ha="right", fontsize=6.2)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels(top, fontsize=6.5)
    ax.set_xlabel("species (coarse taxon bucket)", labelpad=6)
    ax.set_ylabel("CYP family")
    for i in range(len(top)):
        for j in range(len(sp_order)):
            if counts[i][j]:
                v = matrix[i, j]
                ax.text(j, i, f"{counts[i][j]}", ha="center", va="center",
                        fontsize=5.4,
                        color="white" if v > 0.55 else PALETTE["dark"])
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.set_label("fraction with a sequence", fontsize=6.2)
    cb.ax.tick_params(labelsize=6)

    # family-size bar, the bias the split must respect
    ax2 = fig.add_axes([0.76, 0.24, 0.20, 0.60])
    sizes = [fam[f] for f in top]
    ax2.barh(range(len(top))[::-1], sizes, height=0.66,
             color=PALETTE["treatment"], edgecolor="white", linewidth=0.5)
    for i, (f, v) in enumerate(zip(top, sizes)):
        ax2.text(v + max(sizes) * 0.02, len(top) - 1 - i, str(v),
                 va="center", fontsize=6, color=PALETTE["dark"])
    ax2.set_yticks(range(len(top))[::-1])
    ax2.set_yticklabels(top, fontsize=6.5)
    ax2.set_xlabel("enzymes in family")
    ax2.set_xlim(0, max(sizes) * 1.18)

    panel_label(ax, "c")
    ax.text(0.0, 1.15, "A3  Family x species coverage is heavily biased",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")
    ax.text(0.0, 1.08,
            "Cell labels are enzyme counts; colour is the fraction with a sequence. "
            "CYP71/716/76 alone dominate, so folds must be grouped by family, not random.",
            transform=ax.transAxes, fontsize=6.3, ha="left", va="bottom",
            color=PALETTE["neutral"])

    fig.text(0.02, 0.015,
             "Source: enzyme table joined to event counts. 14 most populated CYP families shown; "
             "1394 of 1573 enzymes carry a parseable family name.",
             fontsize=5.4, color=PALETTE["neutral"], ha="left", va="bottom")
    return fig


# ------------------------------------------------------------ A4 rxn type
def fig_A4():
    rx = json.loads((DATA / "A4_reaction_types.json").read_text())
    sc = json.loads((DATA / "A4_scaffolds.json").read_text())

    # normalise the long tail into a category
    main = {"Hydroxylation", "Oxidation", "Cyclization", "Demethylation",
            "Epoxidation", "Reduction", "Elimination"}
    buckets = Counter()
    for k, v in rx.items():
        key = k if k in main else ("Other (named)" if k not in
                                   ("Unknown", "Other", "(none)") else k)
        buckets[key] += v
    order = [k for k, _ in buckets.most_common()]

    fig = plt.figure(figsize=(183 * MM, 92 * MM))
    ax = fig.add_axes([0.07, 0.26, 0.44, 0.58])
    colors = []
    for k in order:
        if k == "Hydroxylation":
            colors.append(PALETTE["control"])
        elif k == "Oxidation":
            colors.append(PALETTE["treatment"])
        elif k in ("Cyclization", "Demethylation", "Epoxidation"):
            colors.append(PALETTE["highlight"])
        elif k in ("Unknown", "(none)", "Other"):
            colors.append(PALETTE["light"])
        else:
            colors.append(PALETTE["uncertain"])
    ax.barh(range(len(order))[::-1], [buckets[k] for k in order],
            height=0.66, color=colors, edgecolor="white", linewidth=0.5)
    for i, k in enumerate(order):
        ax.text(buckets[k] + 8, len(order) - 1 - i, f"{buckets[k]:,}",
                va="center", fontsize=6.2, color=PALETTE["dark"])
    ax.set_yticks(range(len(order))[::-1])
    ax.set_yticklabels(order, fontsize=6.5)
    ax.set_xlabel("events")
    ax.set_xlim(0, max(buckets.values()) * 1.16)
    ax.set_title("Reaction-type vocabulary in the database", fontsize=7,
                 loc="left", pad=6)

    # scaffold distribution
    ax2 = fig.add_axes([0.58, 0.26, 0.38, 0.58])
    rings = sc["ring_count"]
    rk = sorted(rings, key=lambda x: int(x))
    vals = [rings[k] for k in rk]
    ax2.bar(range(len(rk)), vals, width=0.66, color=PALETTE["control"],
            edgecolor="white", linewidth=0.5)
    for i, v in enumerate(vals):
        ax2.text(i, v + 1.2, str(v), ha="center", fontsize=6)
    ax2.set_xticks(range(len(rk)))
    ax2.set_xticklabels(rk, fontsize=6.5)
    ax2.set_xlabel("number of rings in the substrate")
    ax2.set_ylabel("distinct substrates")
    ax2.set_ylim(0, max(vals) * 1.18)
    ax2.set_title(f"Ring-system profile of {sc['n_unique_substrates']} distinct "
                  f"substrates\n({sc['n_scaffolds']} Bemis-Murcko frameworks)",
                  fontsize=7, loc="left", pad=6)

    # the conclusion
    ax3 = fig.add_axes([0.07, 0.05, 0.89, 0.14])
    ax3.axis("off")
    txt = (
        "Why the rule library must be re-estimated:  DeepMetab's 20 reaction rules were "
        "written for first-pass human drug metabolism.  The plant CYPs here are dominated by "
        "hydroxylation and oxidation, but 62 events are cyclisation, 28 demethylation and "
        "9 epoxidation — mechanisms with no counterpart in the human rule set — while "
        "194 events carry no usable type at all.  Ring systems run up to 7 rings, far outside "
        "the drug-like range the rules were designed for.  Model 1 must therefore be treated "
        "as an EXTERNAL PRIOR, not as this project's classifier."
    )
    ax3.text(0.0, 0.95, txt, transform=ax3.transAxes, fontsize=6.4,
             va="top", ha="left", wrap=True, linespacing=1.5,
             bbox=dict(boxstyle="round,pad=0.5", facecolor="#FFF8E8",
                       edgecolor=PALETTE["warning"], linewidth=0.7))

    panel_label(ax, "d")
    ax.text(0.0, 1.10, "A4  Reaction-type vocabulary and substrate complexity",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")
    return fig


def main() -> None:
    apply_style()
    OUT.mkdir(parents=True, exist_ok=True)
    for name, fn in [("A1_evidence_funnel", fig_A1), ("A2_input_sets", fig_A2),
                     ("A3_family_species_heatmap", fig_A3),
                     ("A4_reaction_type_scaffold", fig_A4)]:
        fig = fn()
        paths = export(fig, OUT, name)
        print(f"[ok] {name}: " + ", ".join(f"{k}={v.name}" for k, v in paths.items()))
        plt.close(fig)


if __name__ == "__main__":
    main()
