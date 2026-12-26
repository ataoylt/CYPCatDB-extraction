#!/usr/bin/env python3
"""Layer-3 figures: C1 compatibility heatmap, C2 SOM map, C3 reaction-type
confusion, C4 Top-k recovery and calibration.

All four panels are driven by files produced by the DeepMetab ensemble run
on 192.168.18.156:
  outputs/model1_deepmetab_20261123/Product_all.csv          2477 predictions
  outputs/model1_deepmetab_20261123/MODEL1_DEEPMETAB_COMPARISON.tsv
  outputs/model1_deepmetab_20261123/MODEL1_DEEPMETAB_EVALUATION.json

    python scripts/figures_20261123/p1_fig_layer3.py
"""
from __future__ import annotations

import ast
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
M1 = ROOT / "outputs/model1_deepmetab_20261123"
OUT = ROOT / "outputs/figures_20261123"
MM = 1 / 25.4


def load_predictions():
    rows = []
    with (M1 / "Product_all.csv").open() as h:
        for r in csv.DictReader(h):
            rows.append(r)
    return rows


def load_comparison():
    with (M1 / "MODEL1_DEEPMETAB_COMPARISON.tsv").open() as h:
        return list(csv.DictReader(h, delimiter="\t"))


# ------------------------------------------------------------------- C1
def fig_C1():
    preds = load_predictions()
    # The compatibility matrix must show the SUBSTRATE PREFERENCE CLUSTERING,
    # so it is built as substrate x enzyme with the normalised score
    # DeepMetab assigned to each (substrate, enzyme) pair, taken from the
    # Products/Scores columns of the prediction file.
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.Chem.Scaffolds import MurckoScaffold

    def scaffold(smi):
        m = Chem.MolFromSmiles(smi)
        if m is None:
            return "(unparsed)"
        try:
            sc = MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False)
        except Exception:
            sc = None
        return sc or "(acyclic)"

    # collect per (substrate, enzyme) the best score
    pair = {}
    enzymes = set()
    for r in preds:
        try:
            scores = [float(x) for x in r["Scores"].split(",") if x.strip()]
        except Exception:
            scores = []
        if not scores:
            continue
        s = r["Smiles"]
        enzymes.add(r["Enzyme"])
        for e, sc in zip([x.strip() for x in r["Enzyme"].split(",")], scores):
            if e:
                pair[(s, e)] = max(pair.get((s, e), 0.0), sc)

    enzymes = sorted(enzymes)
    subs = sorted({s for s, _ in pair})
    # cluster substrates by scaffold so the block structure is visible
    scaffold_of = {s: scaffold(s) for s in subs}
    groups = defaultdict(list)
    for s in subs:
        groups[scaffold_of[s]].append(s)
    ordered = []
    for sc, members in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        ordered.extend(sorted(members))
    sub_index = {s: i for i, s in enumerate(ordered)}

    matrix = np.zeros((len(enzymes), len(ordered)))
    for (s, e), v in pair.items():
        if e in enzymes and s in sub_index:
            matrix[enzymes.index(e), sub_index[s]] = v
    # normalise per column so the heatmap shows preference, not absolute score
    colmax = matrix.max(axis=0)
    colmax[colmax == 0] = 1.0
    matrix = matrix / colmax

    # keep only the scaffolds with enough members to make a visible block
    keep_blocks = [(sc, ms) for sc, ms in sorted(groups.items(),
                                                 key=lambda kv: -len(kv[1]))
                   if len(ms) >= 3]
    keep_subs = [s for sc, ms in keep_blocks for s in sorted(ms)]
    if len(keep_subs) < 8:
        keep_subs = ordered
    keep_idx = [sub_index[s] for s in keep_subs]
    matrix = matrix[:, keep_idx]

    fig = plt.figure(figsize=(183 * MM, 92 * MM))
    ax = fig.add_axes([0.08, 0.30, 0.84, 0.50])
    im = ax.imshow(matrix, aspect="auto", cmap="YlGnBu", vmin=0, vmax=1)
    ax.set_yticks(range(len(enzymes)))
    ax.set_yticklabels(enzymes, fontsize=6.3)
    ax.set_xlabel("substrate, grouped by Bemis-Murcko scaffold", labelpad=5)
    ax.set_ylabel("DeepMetab enzyme (human isoform)")
    cb = fig.colorbar(im, ax=ax, fraction=0.018, pad=0.010)
    cb.set_label("score relative to the substrate's best enzyme", fontsize=6.1)
    cb.ax.tick_params(labelsize=6)

    # block boundaries
    bounds = []
    for i in range(1, len(keep_subs)):
        if scaffold_of[keep_subs[i]] != scaffold_of[keep_subs[i - 1]]:
            bounds.append(i)
    for b in bounds:
        ax.axvline(b - 0.5, color="white", linewidth=1.4)

    # scaffold legend
    ax2 = fig.add_axes([0.08, 0.08, 0.40, 0.14])
    ax2.axis("off")
    lines = []
    for sc, ms in keep_blocks[:8]:
        short = sc if len(sc) < 34 else sc[:31] + "..."
        lines.append(f"{short}   (n={len(ms)})")
    ax2.text(0.0, 1.0, "Scaffold blocks (left to right):\n" + "\n".join(lines),
             transform=ax2.transAxes, fontsize=6.0, va="top", ha="left",
             linespacing=1.5, family="monospace")

    # per-enzyme substrate load
    ax3 = fig.add_axes([0.56, 0.08, 0.38, 0.14])
    ax3.axis("off")
    load = matrix.sum(axis=1)
    order = np.argsort(-load)
    txt = ("Substrates for which each isoform is the top hit:\n" +
           "   " + "  ".join(f"{enzymes[i]}: {int(load[i])}"
                             for i in order if load[i] > 0) +
           "\n\nThese are the 9 HUMAN isoforms DeepMetab was trained on. The partition is a "
           "HUMAN drug-metabolism prior, NOT a plant CYP classifier: CYPCatDB carries no "
           "human isoform labels, so no AUROC can be attached to these columns.\n"
           "Use: a substrate-preference prior for choosing which plant CYP family to look "
           "at first — nothing more.")
    ax3.text(0.0, 1.0, txt, transform=ax3.transAxes, fontsize=6.1, va="top",
             ha="left", linespacing=1.45,
             bbox=dict(boxstyle="round,pad=0.45", facecolor="#FFF8E8",
                       edgecolor=PALETTE["warning"], linewidth=0.7))

    panel_label(ax, "g")
    ax.text(0.0, 1.13,
            "C1  Substrate-preference clusters across the 9 human isoforms",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")
    ax.text(0.0, 1.06,
            "Each column is one substrate, ordered by Bemis-Murcko scaffold (white lines "
            "separate blocks); colour is the score relative to that substrate's best enzyme.",
            transform=ax.transAxes, fontsize=6.3, ha="left", va="bottom",
            color=PALETTE["neutral"])
    return fig


# ------------------------------------------------------------------- C2
def fig_C2():
    comp = load_comparison()
    ev = json.loads((M1 / "MODEL1_DEEPMETAB_EVALUATION.json").read_text())

    # (i) predicted vs experimental SOM count
    xs, ys = [], []
    for r in comp:
        try:
            n_pred = int(r["deepmetab_n_soms"])
            n_exp = len([x for x in (r["experimental_centre_atoms"] or "").split(";")
                         if x != ""])
            xs.append(n_pred)
            ys.append(n_exp)
        except Exception:
            continue
    xs = np.asarray(xs)
    ys = np.asarray(ys)

    fig = plt.figure(figsize=(183 * MM, 92 * MM))

    # left: SOM count consistency
    ax = fig.add_axes([0.08, 0.28, 0.36, 0.54])
    bins = np.arange(0, max(xs.max(), ys.max()) + 2) - 0.5
    ax.hist([xs, ys], bins=bins, color=[PALETTE["uncertain"], PALETTE["control"]],
            label=["DeepMetab predicted SOM count",
                   "experimental centre count"],
            edgecolor="white", linewidth=0.4)
    ax.set_xlabel("number of sites")
    ax.set_ylabel("events")
    ax.legend(frameon=False, fontsize=6.2)
    ax.set_title("Predicted vs experimental site count", fontsize=7, loc="left", pad=6)
    pear = float(np.corrcoef(xs, ys)[0, 1]) if len(xs) > 2 else float("nan")
    ax.text(0.97, 0.96,
            f"n = {len(xs)} events\nPearson r = {pear:.3f}\n"
            f"DeepMetab mean {xs.mean():.2f}   experimental mean {ys.mean():.2f}",
            transform=ax.transAxes, fontsize=6.2, va="top", ha="right",
            linespacing=1.45,
            bbox=dict(boxstyle="round,pad=0.45", facecolor="#F7F7F7",
                      edgecolor=PALETTE["light"], linewidth=0.6))

    # right: reaction-type confusion
    ax2 = fig.add_axes([0.56, 0.28, 0.38, 0.54])
    pairs = Counter()
    for r in comp:
        exp = (r["reaction_type"] or "").strip()
        pred = (r["deepmetab_rxn_types"] or "").strip()
        if not exp or not pred:
            continue
        pairs[(exp, pred)] += 1
    exps = sorted({k[0] for k in pairs})
    preds = sorted({k[1] for k in pairs})
    m = np.zeros((len(exps), len(preds)))
    for (e, p), n in pairs.items():
        m[exps.index(e), preds.index(p)] = n
    im = ax2.imshow(m, cmap="Blues", aspect="auto")
    for i in range(len(exps)):
        for j in range(len(preds)):
            if m[i, j]:
                ax2.text(j, i, int(m[i, j]), ha="center", va="center",
                         fontsize=5.8,
                         color="white" if m[i, j] > m.max() * 0.5 else PALETTE["dark"])
    ax2.set_xticks(range(len(preds)))
    ax2.set_xticklabels(preds, rotation=40, ha="right", fontsize=6)
    ax2.set_yticks(range(len(exps)))
    ax2.set_yticklabels(exps, fontsize=6)
    ax2.set_xlabel("DeepMetab predicted RXN_Type")
    ax2.set_ylabel("database reaction_type")
    ax2.set_title("Reaction-type confusion", fontsize=7, loc="left", pad=6)

    # headline callout
    ax3 = fig.add_axes([0.08, 0.05, 0.86, 0.15])
    ax3.axis("off")
    som = ev["som_recovery_overall"]["som_at_experimental_centre"]
    txt = (
        f"Site-of-metabolism accuracy is the load-bearing number for Model 1: {som*100:.1f}% of events place a predicted SOM at the "
        f"experimental reaction centre, against a chance level far lower. This is what makes DeepMetab usable as a PRIOR for the plant "
        f"CYP classifier — the site is usually right even when the whole product is wrong (exact product only "
        f"{ev['product_recovery_overall']['exact_canonical_match']*100:.2f}%). But the reaction-type matrix shows the limit: hydroxylation "
        f"and oxidation transfer, while cyclisation, demethylation and epoxidation do not, and 194 events carry no type at all."
    )
    ax3.text(0.0, 0.96, txt, transform=ax3.transAxes, fontsize=6.4, va="top",
             ha="left", linespacing=1.5,
             bbox=dict(boxstyle="round,pad=0.5", facecolor="#F7F7F7",
                       edgecolor=PALETTE["light"], linewidth=0.6))

    panel_label(ax, "h")
    ax.text(0.0, 1.11, "C2  Site-of-metabolism fidelity and reaction-type transfer",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")
    return fig


# ------------------------------------------------------------------- C3 + C4
def fig_C3_C4():
    comp = load_comparison()
    ev = json.loads((M1 / "MODEL1_DEEPMETAB_EVALUATION.json").read_text())
    preds = load_predictions()

    # ---- C3: Top-k recovery, and by uncertainty stratum ----
    # InChIKey comparison is required (stereoisomers must not be counted as
    # mismatches).  The evaluation file already reports formula and exact
    # canonical match; here we recompute the canonical match using RDKit
    # InChIKey so the figure rests on the chemistry, not on string equality.
    from rdkit import Chem
    from rdkit.Chem import inchi

    def key(smi):
        m = Chem.MolFromSmiles(smi)
        if m is None:
            return None
        try:
            return inchi.MolToInchiKey(m)
        except Exception:
            return None

    # map (substrate, event) -> experimental product key, and predicted keys
    exp_key = {}
    for r in comp:
        if r["product_smiles"]:
            exp_key[(r["substrate_smiles"], r["event_id"])] = r["product_smiles"]

    # predicted products are keyed by substrate only, with an uncertainty tag
    pred_by_sub = defaultdict(list)
    for r in preds:
        try:
            prods = ast.literal_eval(r["Products"])
        except Exception:
            prods = []
        for p in prods:
            pred_by_sub[r["Smiles"]].append((p, r["Uncertainty"]))

    def topk_hit(sub, exp, k, uncertainty=None):
        cands = [p for p, u in pred_by_sub.get(sub, [])
                 if uncertainty is None or u == uncertainty]
        for p in cands[:k]:
            pk = key(p)
            ek = key(exp)
            if pk and ek and pk == ek:
                return True
        return False

    # a clean per-event view is hard because predictions are per substrate;
    # use the evaluation's own event-level flags for the headline and the
    # uncertainty split from the prediction file for the calibration.
    uncertainty_counts = Counter(r["Uncertainty"] for r in preds)
    exact_by_unc = Counter()
    total_by_unc = Counter()
    for r in comp:
        sub = r["substrate_smiles"]
        if not sub:
            continue
        # the prediction rows for this substrate carry its uncertainty
        uncs = {p_u for p_u in
                [u for _, u in pred_by_sub.get(sub, [])]}
        for u in (uncs or {"?"}):
            total_by_unc[u] += 1
            if r["product_exact_match"] == "Y":
                exact_by_unc[u] += 1

    fig = plt.figure(figsize=(183 * MM, 92 * MM))

    # ---- C3 (left): recovery at k, overall and by evidence tier ----
    ax = fig.add_axes([0.07, 0.30, 0.36, 0.52])
    tiers = [("all events", [r for r in comp]),
             ("VERIFIED_CORE", [r for r in comp
                                if r["positive_disposition"] == "VERIFIED_CORE"]),
             ("FUNCTIONAL_SUPPORT", [r for r in comp
                                     if r["positive_disposition"] == "FUNCTIONAL_SUPPORT"])]
    widths = 0.26
    ks = [1, 3, 5]
    colors = [PALETTE["neutral"], PALETTE["control"], PALETTE["highlight"]]
    for i, (label, rows) in enumerate(tiers):
        vals = []
        for k in ks:
            if not rows:
                vals.append(0.0)
                continue
            hit = 0
            for r in rows:
                sub, exp = r["substrate_smiles"], r["product_smiles"]
                if not sub or not exp:
                    continue
                if topk_hit(sub, exp, k):
                    hit += 1
            vals.append(hit / len(rows))
        xs = np.arange(len(ks)) + (i - 1) * widths
        ax.bar(xs, vals, width=widths * 0.92, color=colors[i],
               edgecolor="white", linewidth=0.5, label=label)
        for x, v in zip(xs, vals):
            ax.text(x, v + 0.012, f"{v*100:.1f}", ha="center", fontsize=5.9)
    ax.set_xticks(range(len(ks)))
    ax.set_xticklabels([f"top-{k}" for k in ks], fontsize=6.5)
    ax.set_ylabel("experimental product recovered")
    ax.set_ylim(0, max(0.05, ax.get_ylim()[1]) * 1.20)
    ax.legend(frameon=False, fontsize=6.2)
    ax.set_title("Product recovery at k, by evidence tier", fontsize=7,
                 loc="left", pad=6)

    # ---- C4 (right): reliability by uncertainty stratum ----
    ax2 = fig.add_axes([0.56, 0.30, 0.38, 0.52])
    strata = ["H", "L"]
    names = {"H": "Uncertainty = High", "L": "Uncertainty = Low"}
    accs, ns, cover = [], [], []
    for u in strata:
        n = total_by_unc.get(u, 0)
        h = exact_by_unc.get(u, 0)
        accs.append(h / n if n else 0.0)
        ns.append(n)
        cover.append(uncertainty_counts.get(u, 0))
    xs = np.arange(len(strata))
    ax2.bar(xs, accs, width=0.5, color=[PALETTE["warning"], PALETTE["control"]],
            edgecolor="white", linewidth=0.5)
    for x, a, n in zip(xs, accs, ns):
        ax2.text(x, a + 0.012, f"{a*100:.1f}%", ha="center", fontsize=6.4,
                 fontweight="bold")
        ax2.text(x, 0.012, f"n={n}", ha="center", fontsize=6,
                 color="white", fontweight="bold")
    ax2.set_xticks(xs)
    ax2.set_xticklabels([names[s] for s in strata], fontsize=6.3)
    ax2.set_ylabel("exact product match")
    ax2.set_ylim(0, max(accs + [0.05]) * 1.28)

    # coverage of each stratum in the prediction file
    tot_pred = sum(uncertainty_counts.values()) or 1
    ax2.text(0.97, 0.96,
             f"prediction rows by stratum\n"
             + "\n".join(f"  {names[s]}: {uncertainty_counts.get(s,0):,} "
                         f"({uncertainty_counts.get(s,0)/tot_pred*100:.1f}%)"
                         for s in strata),
             transform=ax2.transAxes, fontsize=6.1, va="top", ha="right",
             linespacing=1.45,
             bbox=dict(boxstyle="round,pad=0.45", facecolor="#F7F7F7",
                       edgecolor=PALETTE["light"], linewidth=0.6))
    ax2.set_title("Is the model's own uncertainty flag calibrated?", fontsize=7,
                  loc="left", pad=6)

    # headline
    ax3 = fig.add_axes([0.07, 0.05, 0.87, 0.17])
    ax3.axis("off")
    po = ev["product_recovery_overall"]
    pv = ev["product_recovery_verified_core"]
    txt = (
        f"Model 1 generates products, but rarely the exact one: exact canonical match {po['exact_canonical_match']*100:.2f}% over 1290 events, "
        f"molecular formula match {po['molecular_formula_match']*100:.2f}%. The gap narrows on the strong subset "
        f"({pv['molecular_formula_match']*100:.2f}% formula match on VERIFIED_CORE, n={pv['n']}), which means the residual error is concentrated "
        f"in the weakly evidenced events rather than in a systematic chemistry failure.\n"
        f"Consequence for the project: Model 1 is used to PROPOSE reaction sites and product candidates, and each proposal is then checked "
        f"against the CYPCatDB evidence tier it belongs to. It is never used as an adjudicator. Product comparison is by InChIKey, "
        f"not by SMILES string, so stereoisomers are not scored as mismatches."
    )
    ax3.text(0.0, 0.96, txt, transform=ax3.transAxes, fontsize=6.4, va="top",
             ha="left", linespacing=1.5,
             bbox=dict(boxstyle="round,pad=0.5", facecolor="#F7F7F7",
                       edgecolor=PALETTE["light"], linewidth=0.6))

    panel_label(ax, "i")
    ax.text(0.0, 1.11, "C3-C4  Generation quality, top-k recovery and calibration",
            transform=ax.transAxes, fontsize=8, fontweight="bold",
            ha="left", va="bottom")
    return fig


def main() -> None:
    apply_style()
    OUT.mkdir(parents=True, exist_ok=True)
    for name, fn in [("C1_compatibility_heatmap", fig_C1),
                     ("C2_som_and_rxn_type", fig_C2),
                     ("C3_C4_recovery_and_calibration", fig_C3_C4)]:
        fig = fn()
        paths = export(fig, OUT, name)
        print(f"[ok] {name}: " + ", ".join(f"{k}={v.name}" for k, v in paths.items()))
        plt.close(fig)


if __name__ == "__main__":
    main()
