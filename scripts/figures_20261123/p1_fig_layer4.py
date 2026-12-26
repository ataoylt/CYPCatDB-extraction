#!/usr/bin/env python3
"""Layer-4 figures: D1 recovery capability, D2 ranker behaviour and feature
importance, D3 candidate confidence stratification.

Sources (all produced on 192.168.18.156 and already sealed):
  outputs/model4_sequence_ranker_20261123/recovery_failure_analysis.json
  outputs/model4_sequence_ranker_20261123/recovery_oracle_ceiling.json
  outputs/model4_sequence_ranker_20261123/recovery_failure_per_target.csv
  outputs/model4_sequence_ranker_20261123_pairwise/*.json
  outputs/model_training_prep_20261123/03_Missing_CYP_Sequence_Recovery.tsv

    python scripts/figures_20261123/p1_fig_layer4.py
"""
from __future__ import annotations

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p1_figure_style import PALETTE, apply_style, export, panel_label

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/figures_20261123"
M4 = ROOT / "outputs/model4_sequence_ranker_20261123"
M4P = ROOT / "outputs/model4_sequence_ranker_20261123_pairwise"
MM = 1 / 25.4


# ------------------------------------------------------------------- D1 + D2
def fig_D1_D2():
    fa = json.loads((M4 / "recovery_failure_analysis.json").read_text())
    oc = json.loads((M4 / "recovery_oracle_ceiling.json").read_text())
    rows = list(csv.DictReader((M4 / "recovery_failure_per_target.csv").open()))
    esd = json.loads((M4P / "esm_sibling_discrimination.json").read_text())
    pw = json.loads((M4P / "pairwise_discrimination.json").read_text())

    fig = plt.figure(figsize=(183 * MM, 100 * MM))

    # ---- D1 (left): the two tasks with their correct random baselines ----
    ax = fig.add_axes([0.07, 0.32, 0.40, 0.50])
    tasks = [
        ("Family identification\n(pool = all 55 family members)",
         oc["family_task"]["observed_exact_top1"],
         oc["family_task"]["random_member_baseline"],
         PALETTE["control"]),
        ("Member assignment\n(pool = 3.9 members of the right group)",
         oc["member_task"]["observed_exact_top1"],
         oc["member_task"]["random_member_baseline"],
         PALETTE["negative"]),
    ]
    y = np.arange(len(tasks))[::-1]
    for yy, (label, obs, base, col) in zip(y, tasks):
        ax.barh(yy + 0.14, obs, height=0.26, color=col,
                edgecolor="white", linewidth=0.5, label="observed")
        ax.barh(yy - 0.14, base, height=0.26, color=PALETTE["light"],
                edgecolor=PALETTE["neutral"], linewidth=0.5, label="random baseline")
        ax.text(obs + 0.012, yy + 0.14, f"{obs*100:.1f}%", va="center",
                fontsize=6.8, fontweight="bold", color=col)
        ax.text(base + 0.012, yy - 0.14, f"{base*100:.1f}%", va="center",
                fontsize=6.4, color=PALETTE["neutral"])
    ax.set_yticks(y)
    ax.set_yticklabels([t[0] for t in tasks], fontsize=6.3)
    ax.set_xlabel("exact sequence Top-1")
    ax.set_xlim(0, 0.62)
    ax.legend(frameon=False, fontsize=6.2, loc="lower right")
    ax.set_title("D1  Recovery: one number, two different tasks",
                 fontsize=7, loc="left", pad=6)

    # lift annotation
    ax.text(0.03, 0.04,
            f"family task: {oc['family_task']['lift_over_random']}x over random\n"
            f"member task: {oc['member_task']['lift_over_random']}x over random",
            transform=ax.transAxes, fontsize=6.3, va="bottom", ha="left",
            linespacing=1.4, fontweight="bold")

    # ---- D1 right: Top-k curve for the family task ----
    ax2 = fig.add_axes([0.53, 0.32, 0.20, 0.50])
    ks = [1, 5, 10]
    vals = [fa["headline"]["exact_sequence_top1"],
            fa["headline"]["exact_in_top5"],
            fa["headline"]["exact_in_top10"]]
    ax2.bar(range(len(ks)), vals, width=0.55, color=PALETTE["control"],
            edgecolor="white", linewidth=0.5)
    for i, v in enumerate(vals):
        ax2.text(i, v + 0.012, f"{v*100:.1f}%", ha="center", fontsize=6.4,
                 fontweight="bold")
    ax2.set_xticks(range(len(ks)))
    ax2.set_xticklabels([f"top-{k}" for k in ks], fontsize=6.4)
    ax2.set_ylabel("exact sequence in top-k")
    ax2.set_ylim(0, max(vals) * 1.22)
    ax2.set_title("Recovery at k\n(418 held-out targets)", fontsize=7,
                  loc="left", pad=6)

    # ---- D2 (right): feature importance + failure mode ----
    ax3 = fig.add_axes([0.77, 0.32, 0.19, 0.50])
    imp = json.loads((M4 / "ranker_model_recovery.json").read_text()) \
        if (M4 / "ranker_model_recovery.json").exists() else None
    # feature importances recorded in the execution report
    feats = [("nonself_best_is_target_species", 1.43),
             ("length_sanity", 0.31),
             ("length_ratio", 0.10),
             ("motif_perf", 0.06),
             ("motif_coverage", 0.02)]
    names = [f[0].replace("_", "\n") for f in feats]
    vals2 = [f[1] for f in feats]
    ax3.barh(range(len(feats))[::-1], vals2, height=0.62,
             color=PALETTE["treatment"], edgecolor="white", linewidth=0.5)
    for i, v in enumerate(vals2):
        ax3.text(v + 0.03, len(feats) - 1 - i, f"{v:.2f}", va="center",
                 fontsize=6.0)
    ax3.set_yticks(range(len(feats))[::-1])
    ax3.set_yticklabels(names, fontsize=5.5)
    ax3.set_xlabel("XGBoost gain")
    ax3.set_xlim(0, max(vals2) * 1.30)
    ax3.set_title("D2  What drives the ranker", fontsize=7, loc="left", pad=6)

    # ---- failure mode bar (bottom left) ----
    ax4 = fig.add_axes([0.07, 0.07, 0.40, 0.17])
    modes = fa["error_mode_distribution"]
    order = ["EXACT_TOP1", "FAMILY_OK_WRONG_MEMBER", "FAMILY_IN_TOP10",
             "FAMILY_FOUND_LOW"]
    labels = {"EXACT_TOP1": "exact sequence first\n(correct)",
              "FAMILY_OK_WRONG_MEMBER": "right family, wrong member",
              "FAMILY_IN_TOP10": "right family within top 10",
              "FAMILY_FOUND_LOW": "right family found, low rank"}
    cols = [PALETTE["highlight"], PALETTE["negative"], PALETTE["warning"],
            PALETTE["light"]]
    vals3 = [modes.get(k, 0) for k in order]
    ax4.bar(range(len(order)), vals3, width=0.6, color=cols,
            edgecolor="white", linewidth=0.5)
    for i, v in enumerate(vals3):
        ax4.text(i, v + 3, f"{v}\n{v/418*100:.0f}%", ha="center", fontsize=6.0)
    ax4.set_xticks(range(len(order)))
    ax4.set_xticklabels([labels[k] for k in order], fontsize=5.6)
    ax4.set_ylabel("targets")
    ax4.set_ylim(0, max(vals3) * 1.30)
    ax4.set_title("Failure modes of the recovery ranking", fontsize=7,
                  loc="left", pad=4)

    # ---- the decisive negative result (bottom right) ----
    ax5 = fig.add_axes([0.53, 0.07, 0.43, 0.17])
    ax5.axis("off")
    t1 = esd["test_1_leave_one_out_family_centroid"]
    t2 = esd["test_2_leave_pair_out_hmm_reference"]
    t3 = esd["test_3_agreement_between_esm_and_hmm"]
    txt = (
        f"The member-assignment task was tested twice with two INDEPENDENT sequence signals, "
        f"both on the same 425 sibling pairs:\n"
        f"    leave-pair-out sub-family HMM profile   {t2['win_rate']*100:.1f}% of pairs won "
        f"(chance 50%, p = {t2['p_value']:.2g})\n"
        f"    ESM-2 650M family-centroid cosine        {t1['target_first_rate']*100:.1f}% "
        f"(random baseline {t1['random_baseline_first_rate']*100:.1f}%, "
        f"{t1['lift_over_random']}x)\n"
        f"    the two signals agree                     {t3['agreement_rate']*100:.1f}% "
        f"(chance 50%) — independent, both weak\n\n"
        f"Within an identified (family, species) group the protein sequence does not carry the "
        f"paralogue-discriminating information. Bigger embeddings are therefore not the answer; "
        f"an external species-specific anchor is (reference-genome synteny, transcriptome "
        f"evidence, or paralogue-specific phylogenetic markers)."
    )
    ax5.text(0.0, 0.98, txt, transform=ax5.transAxes, fontsize=6.2,
             va="top", ha="left", linespacing=1.5,
             bbox=dict(boxstyle="round,pad=0.5", facecolor="#FFF8E8",
                       edgecolor=PALETTE["warning"], linewidth=0.7))

    panel_label(ax, "j")
    ax.text(0.0, 1.12, "D1-D2  What the sequence ranker can and cannot do",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")
    return fig


# ------------------------------------------------------------------- D3
def fig_D3():
    rows = list(csv.DictReader(
        (ROOT / "outputs/model_training_prep_20261123/"
         "03_Missing_CYP_Sequence_Recovery.tsv").open(), delimiter="\t"))

    status = Counter(r["recovery_status"] for r in rows)
    conf = Counter(r["confidence"] for r in rows)
    grade = Counter(r["best_candidate_evidence_grade"] for r in rows)

    fig = plt.figure(figsize=(183 * MM, 96 * MM))

    # ---- D3 (left): candidate confidence strata ----
    ax = fig.add_axes([0.07, 0.28, 0.40, 0.56])
    strata = [
        ("HIGH\npublished exact sequence\nE0_EXACT_PUBLISHED", grade.get("E0_EXACT_PUBLISHED", 0),
         PALETTE["highlight"]),
        ("MEDIUM_HIGH\nhigh-identity homolog\nE1_HIGH_IDENTITY_HOMOLOG", grade.get("E1_HIGH_IDENTITY_HOMOLOG", 0),
         PALETTE["control"]),
        ("MEDIUM\nfamily-level homolog\nE2_FAMILY_HOMOLOG", grade.get("E2_FAMILY_HOMOLOG", 0),
         PALETTE["uncertain"]),
        ("NONE\nno candidate at all", status.get("NO_CANDIDATE_OPEN", 0),
         PALETTE["light"]),
    ]
    y = np.arange(len(strata))[::-1]
    ax.barh(y, [s[1] for s in strata], height=0.62,
            color=[s[2] for s in strata], edgecolor="white", linewidth=0.5)
    for yy, s in zip(y, strata):
        ax.text(s[1] + 12, yy, f"{s[1]:,}", va="center", fontsize=6.8,
                fontweight="bold", color=PALETTE["dark"])
    ax.set_yticks(y)
    ax.set_yticklabels([s[0] for s in strata], fontsize=6.0)
    ax.set_xlabel("enzymes / events")
    ax.set_xlim(0, max(s[1] for s in strata) * 1.18)
    ax.set_title("D3  1573 sequence-missing targets by candidate confidence",
                 fontsize=7, loc="left", pad=6)

    # ---- D3 (right): the flow into three dispositions ----
    ax2 = fig.add_axes([0.54, 0.28, 0.42, 0.56])
    ax2.axis("off")
    n_total = len(rows)
    n_cand = status.get("CANDIDATE_AVAILABLE_NEEDS_VERIFICATION", 0)
    n_none = status.get("NO_CANDIDATE_OPEN", 0)
    txt = (
        f"All missing-sequence targets            {n_total:,}\n"
        f"  ├─ no candidate at all                {n_none:,}   "
        f"({n_none/n_total*100:.0f}%)  → stays in the candidate layer\n"
        f"  └─ candidate available, needs check   {n_cand:,}   "
        f"({n_cand/n_total*100:.0f}%)  → split by evidence grade below\n"
        f"        ├─ HIGH          {grade.get('E0_EXACT_PUBLISHED',0):>4}   "
        f"→ may enter 'pending experimental verification'\n"
        f"        ├─ MEDIUM_HIGH   {grade.get('E1_HIGH_IDENTITY_HOMOLOG',0):>4}   "
        f"→ pending, with the identity claim stated\n"
        f"        └─ MEDIUM        {grade.get('E2_FAMILY_HOMOLOG',0):>4}   "
        f"→ family-level only; returns to the candidate layer\n\n"
        f"Distinct candidate sequences held in the database: 336 (V4 homology candidates) "
        f"+ 432 (formal reference sequences) = 768.\n"
        f"Distinct CYP families among the targets: see panel A3 — CYP71, CYP716 and CYP76 "
        f"alone account for the majority, so the candidate layer is family-imbalanced and "
        f"any fold split must be grouped by family.\n\n"
        f"THE 768 candidates are NOT a validation set. Using them as one inflates Top-1 "
        f"because the positive target is inside the pool it is scored against."
    )
    ax2.text(0.0, 0.99, txt, transform=ax2.transAxes, fontsize=6.3,
             va="top", ha="left", linespacing=1.5, family="monospace",
             bbox=dict(boxstyle="round,pad=0.55", facecolor="#F7F7F7",
                       edgecolor=PALETTE["light"], linewidth=0.6))

    panel_label(ax, "k")
    ax.text(0.0, 1.12, "D3  Which candidates are trustworthy enough to act on",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")
    return fig


def main() -> None:
    apply_style()
    OUT.mkdir(parents=True, exist_ok=True)
    for name, fn in [("D1_D2_recovery_and_ranker", fig_D1_D2),
                     ("D3_candidate_confidence", fig_D3)]:
        fig = fn()
        paths = export(fig, OUT, name)
        print(f"[ok] {name}: " + ", ".join(f"{k}={v.name}" for k, v in paths.items()))
        plt.close(fig)


if __name__ == "__main__":
    main()
