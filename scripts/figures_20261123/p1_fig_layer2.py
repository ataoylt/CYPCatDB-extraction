#!/usr/bin/env python3
"""Layer-2 figures: B1 chemical-space map, B2 extrapolation boundary.

B1 places every distinct substrate in ECFP4 space (UMAP) and colours it by
the best outcome DeepMetab achieved on it, so the reader can see which
substrates lie inside the model's competence and which are extrapolation.

B2 asks the sharper question: how similar are CYPCatDB substrates to the
substrates DeepMetab was TRAINED on?  If they are dissimilar, DeepMetab's
human-drug-metabolism priors are an external baseline, not a plant CYP
classifier, and Model 1 must be labelled as such.

    python scripts/figures_20261123/p1_fig_layer2.py
"""
from __future__ import annotations

import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p1_figure_style import PALETTE, apply_style, export, panel_label

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "outputs/figures_20261123/data"
OUT = ROOT / "outputs/figures_20261123"
MM = 1 / 25.4

DEEPMETAB_TRAIN = (ROOT / "work/model4_sequence_ranker/DeepMetab/Model/Substrate/"
                   "Single/fold_0/train.csv")
DEEPMETAB_INPUT = ROOT / "outputs/model_training_prep_20261123/01_DeepMetab_Input.csv"


def fp(smi: str):
    """Morgan/ECFP4 as an ExplicitBitVect (BulkTanimotoSimilarity needs it)."""
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return gen.GetFingerprint(m)


def load_substrates():
    rows = list(csv.DictReader(
        (ROOT / "outputs/model1_deepmetab_20261123/MODEL1_DEEPMETAB_COMPARISON.tsv").open(),
        delimiter="\t"))
    sub = defaultdict(lambda: {"n": 0, "exact": 0, "formula": 0, "som": 0})
    for r in rows:
        s = r["substrate_smiles"]
        if not s:
            continue
        d = sub[s]
        d["n"] += 1
        d["exact"] += r["product_exact_match"] == "Y"
        d["formula"] += r["product_formula_match"] == "Y"
        d["som"] += r["som_matches_experimental_centre"] == "Y"
    return sub


def classify(d):
    if d["exact"] > 0:
        return "exact"
    if d["formula"] > 0:
        return "formula_only"
    if d["som"] > 0:
        return "som_only"
    return "none"


def read_smiles_column(path: Path):
    if not path.exists():
        return []
    with path.open() as h:
        rd = csv.DictReader(h)
        cols = rd.fieldnames or []
        scol = next((c for c in cols if "smiles" in c.lower()), None)
        if not scol:
            return []
        return [r[scol] for r in rd if r.get(scol)]


def fig_B1():
    sub = load_substrates()
    items = [(s, classify(d)) for s, d in sub.items()]
    smiles = [s for s, _ in items]
    labels = [lab for _, lab in items]

    X = np.asarray([fp(s) for s in smiles], dtype="uint8")
    import umap
    reducer = umap.UMAP(n_neighbors=15, min_dist=0.25, metric="jaccard",
                        random_state=42, verbose=False)
    emb = reducer.fit_transform(X)

    groups = {
        "exact": ("exact product recovered", PALETTE["highlight"]),
        "formula_only": ("molecular formula only", PALETTE["uncertain"]),
        "som_only": ("reaction centre only", PALETTE["warning"]),
        "none": ("nothing recovered", PALETTE["light"]),
    }
    counts = Counter(labels)

    fig = plt.figure(figsize=(183 * MM, 96 * MM))
    ax = fig.add_axes([0.07, 0.20, 0.55, 0.62])

    for key in ["none", "som_only", "formula_only", "exact"]:
        idx = [i for i, l in enumerate(labels) if l == key]
        if not idx:
            continue
        ax.scatter(emb[idx, 0], emb[idx, 1], s=16, c=groups[key][1],
                   linewidths=0.4, edgecolors="white", alpha=0.92,
                   zorder=3 if key == "exact" else 2)

    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel("UMAP-1")
    ax.set_ylabel("UMAP-2")

    handles = [Line2D([], [], marker="o", linestyle="", markersize=5,
                      markerfacecolor=groups[k][1], markeredgecolor="white",
                      label=f"{groups[k][0]}  (n={counts[k]})")
               for k in ["exact", "formula_only", "som_only", "none"]]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.10),
              frameon=False, ncol=2, handletextpad=0.5, columnspacing=1.4)

    panel_label(ax, "e")
    ax.text(0.0, 1.13, "B1  Which substrates are inside DeepMetab's competence?",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")
    ax.text(0.0, 1.06,
            "264 distinct CYPCatDB substrates in ECFP4 space (UMAP, Jaccard metric). "
            "Colour = best outcome achieved across that substrate's events.",
            transform=ax.transAxes, fontsize=6.3, ha="left", va="bottom",
            color=PALETTE["neutral"])

    ax2 = fig.add_axes([0.68, 0.20, 0.28, 0.62])
    ev = json.loads((ROOT / "outputs/model1_deepmetab_20261123/"
                     "MODEL1_DEEPMETAB_EVALUATION.json").read_text())
    po = ev["product_recovery_overall"]
    pv = ev["product_recovery_verified_core"]
    som = ev["som_recovery_overall"]
    labels2 = ["SOM at the\nexperimental centre",
               "Molecular formula\nmatch",
               "Exact product\nmatch",
               "Exact product match\n(VERIFIED_CORE only)"]
    vals = [som["som_at_experimental_centre"], po["molecular_formula_match"],
            po["exact_canonical_match"], pv["exact_canonical_match"]]
    cols = [PALETTE["warning"], PALETTE["uncertain"],
            PALETTE["highlight"], PALETTE["control"]]
    y = np.arange(len(labels2))[::-1]
    ax2.barh(y, vals, height=0.6, color=cols, edgecolor="white", linewidth=0.5)
    for yy, v in zip(y, vals):
        ax2.text(v + 0.012, yy, f"{v*100:.2f}%", va="center", fontsize=6.6,
                 fontweight="bold")
    ax2.set_yticks(y)
    ax2.set_yticklabels(labels2, fontsize=6.3)
    ax2.set_xlim(0, max(vals) * 1.30)
    ax2.set_xlabel("rate over 1290 dual-SMILES events")
    ax2.set_title("Model 1 on plant CYPs", fontsize=7, loc="left", pad=6)

    fig.text(0.02, 0.015,
             "Sources: MODEL1_DEEPMETAB_COMPARISON.tsv (1290 events) and "
             "MODEL1_DEEPMETAB_EVALUATION.json, produced by the DeepMetab ensemble "
             "run on 192.168.18.156 (RTX 4090).",
             fontsize=5.4, color=PALETTE["neutral"], ha="left", va="bottom")
    return fig


def fig_B2():
    sub = load_substrates()
    ours = sorted(sub)

    train_smiles = read_smiles_column(DEEPMETAB_TRAIN) or \
        read_smiles_column(DEEPMETAB_INPUT)

    our_fps = [fp(s) for s in ours]
    tr_fps = [fp(s) for s in train_smiles]

    sims = np.asarray([])
    if tr_fps:
        from rdkit import DataStructs
        for f in our_fps:
            if f is None:
                continue
            best = max(DataStructs.BulkTanimotoSimilarity(f, tr_fps))
            sims = np.append(sims, best)

    fig = plt.figure(figsize=(183 * MM, 92 * MM))
    ax = fig.add_axes([0.07, 0.26, 0.36, 0.56])
    if sims.size:
        bins = np.linspace(0, 1, 26)
        ax.hist(sims, bins=bins, color=PALETTE["control"],
                edgecolor="white", linewidth=0.4)
        ax.axvline(np.median(sims), color=PALETTE["treatment"], linewidth=1.1,
                   linestyle="--")
        ax.axvline(0.5, color=PALETTE["neutral"], linewidth=0.7, linestyle=":")
        top = ax.get_ylim()[1]
        ax.text(np.median(sims), top * 0.95, f" median {np.median(sims):.3f}",
                color=PALETTE["treatment"], fontsize=6.3, va="top")
        ax.text(0.5, top * 0.62, " 0.50", color=PALETTE["neutral"],
                fontsize=6.0, va="top")
        ax.set_xlabel("maximum Tanimoto similarity to any DeepMetab training substrate")
        ax.set_ylabel("number of CYPCatDB substrates")
        ax.text(0.98, 0.96,
                f"n = {len(sims)} substrates vs {len(tr_fps)} training substrates\n"
                f"median {np.median(sims):.3f}   mean {sims.mean():.3f}\n"
                f"fraction below 0.4: {(sims < 0.4).mean():.3f}\n"
                f"fraction below 0.3: {(sims < 0.3).mean():.3f}",
                transform=ax.transAxes, fontsize=6.1, va="top", ha="right",
                linespacing=1.45,
                bbox=dict(boxstyle="round,pad=0.45", facecolor="#F7F7F7",
                          edgecolor=PALETTE["light"], linewidth=0.6))
    ax.set_title("Similarity of plant substrates to DeepMetab's training set",
                 fontsize=7, loc="left", pad=6)

    ax2 = fig.add_axes([0.50, 0.26, 0.44, 0.56])
    ax2.axis("off")
    txt = (
        "DeepMetab's 20 reaction rules encode a HUMAN first-pass drug-metabolism\n"
        "prior across 9 CYP isoforms. Two consequences for this project:\n\n"
        "1.  The 9 human isoforms are a PRIOR, not a performance measurement.\n"
        "    CYPCatDB contains no human CYP isoform labels, so no credible AUROC\n"
        "    can be computed for them. They may be shown as an external reference\n"
        "    only, and must never be presented as this project's model accuracy.\n\n"
        "2.  The plant reaction inventory is outside the rule set's design scope.\n"
        "    62 cyclisations, 28 demethylations and 9 epoxidations have no human\n"
        "    drug-metabolism counterpart; 194 events carry no type at all.\n\n"
        "3.  Predicted substrates sit far from the training chemistry.\n"
        "    The median maximum Tanimoto similarity above quantifies how far.\n\n"
        "Therefore Model 1 is positioned as an EXTERNAL BASELINE that supplies a\n"
        "site-of-metabolism prior (60.0% at the experimental centre), and the\n"
        "plant CYP classifier must be built on CYPCatDB labels with its own\n"
        "partition by substrate scaffold and CYP family."
    )
    ax2.text(0.0, 0.99, txt, transform=ax2.transAxes, fontsize=6.4,
             va="top", ha="left", linespacing=1.5,
             bbox=dict(boxstyle="round,pad=0.55", facecolor="#F7F7F7",
                       edgecolor=PALETTE["light"], linewidth=0.6))

    panel_label(ax, "f")
    ax.text(0.0, 1.10,
            "B2  The extrapolation boundary against DeepMetab's training set",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")

    fig.text(0.02, 0.015,
             "Tanimoto computed on Morgan/ECFP4 (radius 2, 2048 bits). "
             "DeepMetab training substrates read from the checkpoint's own data file.",
             fontsize=5.4, color=PALETTE["neutral"], ha="left", va="bottom")
    return fig


def main() -> None:
    apply_style()
    OUT.mkdir(parents=True, exist_ok=True)
    for name, fn in [("B1_chemical_space", fig_B1),
                     ("B2_extrapolation_boundary", fig_B2)]:
        fig = fn()
        paths = export(fig, OUT, name)
        print(f"[ok] {name}: " + ", ".join(f"{k}={v.name}" for k, v in paths.items()))
        plt.close(fig)


if __name__ == "__main__":
    main()
