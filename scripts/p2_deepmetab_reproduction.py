#!/usr/bin/env python3
"""DeepMetab original-model reproduction — control experiment.

Purpose
-------
The CYPCatDB evaluation (`p1_deepmetab_evaluation.py`) applies the pretrained
DeepMetab to 189 plant substrates.  That is an extrapolation: the model was
trained on nine HUMAN CYP isoforms, so a hit there says nothing about a plant
CYP.  The number therefore cannot be read as "DeepMetab accuracy".

This script is the control experiment.  It evaluates the SAME pretrained
weights on the authors' OWN test sets, which ship with the repository:

  data/Substrate/test.csv   254 molecules, 9-column binary CYP labels
  data/SOM/test.csv          67 molecules, 18-column AOM/BOM one-hot labels
  data/Rule/rule.csv         67 rows, expected products for the rule module

If the reproduction lands on the paper's reported numbers, the environment,
the patched `SOM/Reaction.py` and the weight files are sound, and the
CYPCatDB numbers can be attributed to the domain gap rather than to a broken
setup.  If it does not, the CYPCatDB numbers are meaningless until the setup
is fixed.

Metrics (as defined in the paper, "The evaluation of DeepMetab")
------------------------------------------------------------------
Substrate module
  ACC   per isoform and weighted average over the 9 isoforms
  Jaccard, AUC, PRC, Recall, Precision, Sensitivity, Specificity
SOM module
  A  : metrics pooled over all molecules
  R  : metrics averaged per molecule
  ACC-A, ACC-R, Jaccard, TOP-1, TOP-2, AUC, PRC
Rules module
  product recovery by canonical SMILES; Jaccard and TOP-N over products

Everything reported here is computed from the shipped ground truth only.  No
number from the paper is hard-coded as a "result"; the paper values are kept
in a separate reference block for side-by-side comparison.

    python scripts/p2_deepmetab_reproduction.py --stage all
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

# The project root is taken from the environment when the script runs on a
# remote server, and falls back to the local layout otherwise.  Hard-coding
# the Mac path made the script fail on 156.
ROOT = Path(os.environ.get("PCYP_ROOT", "/Users/yangliantao/Desktop/p450/plant_cyp450_crew"))
DM = Path(os.environ.get("PCYP_DEEPMETAB_DIR", ROOT / "work/model4_sequence_ranker/DeepMetab"))
MODEL_ROOT = DM / "Model"
OUT = Path(os.environ.get("PCYP_OUT_DIR", ROOT / "outputs/p2_deepmetab_reproduction_20261124"))

ENZYMES = ['CYP1A2', 'CYP2A6', 'CYP2B6', 'CYP2C8', 'CYP2C9',
           'CYP2C19', 'CYP2D6', 'CYP2E1', 'CYP3A4']

# Values quoted from the paper for comparison only.
PAPER_REFERENCE = {
    "note": (
        "Numbers quoted from Zhou et al., Chem. Sci. 2025, 16, 18884. "
        "Used for side-by-side comparison only; they are never used as "
        "computed results."
    ),
    "substrate_module": {
        "description": "Fig. 4D / Fig. 5A: multi-task GNN, 5-fold CV on training set",
        "reported": "multi-task outperforms single-task on AUC, ACC, PRE, "
                    "Jaccard, SPEC; exact per-metric values are only in SI "
                    "Table S3.1 (not in the open PDF).",
        "test_set_composition": {
            "substrate_counts": {
                "CYP1A2": 40, "CYP2A6": 14, "CYP2B6": 12, "CYP2C8": 12,
                "CYP2C9": 33, "CYP2C19": 29, "CYP2D6": 27, "CYP2E1": 8,
                "CYP3A4": 63,
            },
            "non_substrate_counts": {
                "CYP1A2": 115, "CYP2A6": 120, "CYP2B6": 123, "CYP2C8": 120,
                "CYP2C9": 114, "CYP2C19": 120, "CYP2D6": 117, "CYP2E1": 122,
                "CYP3A4": 113,
            },
        },
    },
    "som_module": {
        "description": "Fig. 4A/C, 5-fold CV on the SOM training set",
        "reported": "multi-task > single-task on all metrics, average gain "
                    "2-3%; PRC-A gain ~5%.",
        "per_isoform_auc_single_task": {
            "CYP1A2": 0.92, "CYP2D6": 0.93, "CYP3A4": 0.94,
            "CYP2E1": "<0.90 (data scarcity)",
        },
        "ablation": "DeepMetab > (w/o atom), (w/o mol), (w/o atom, mol) on all "
                    "metrics except Jaccard, where (w/o mol) leads by 0.4%.",
    },
    "rules_module": {
        "description": "Fig. 5C: metabolite generation via reaction rules",
        "reported": "DeepMetab > GLORYx and CyProduct on Jaccard/TOP-1/TOP-2 "
                    "overall; exception: Jaccard for CYP2D6.",
    },
    "external_validation_18_drugs": {
        "TOP-1": "14/18 (~78%)",
        "TOP-2": "18/18 (100%)",
    },
}


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------
def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def weights_fingerprint() -> dict:
    """SHA256 of every weight file the loaders actually open.

    A name is not a fingerprint: if the weights are replaced or re-fetched,
    the reproduction must not silently look the same.
    """
    files = {}
    for d in ("Multi", "Multi+atom", "Multi+mol", "Multi+both"):
        for t in ("atom", "bond"):
            for i in range(1, 6):
                p = MODEL_ROOT / "SOM" / d / f"{t}_model_{i}.pt"
                if p.exists():
                    files[str(p.relative_to(MODEL_ROOT))] = {
                        "bytes": p.stat().st_size, "sha256": sha256(p)}
    for i in range(1, 6):
        p = MODEL_ROOT / "Substrate/Multi" / f"model_{i}.pt"
        if p.exists():
            files[str(p.relative_to(MODEL_ROOT))] = {
                "bytes": p.stat().st_size, "sha256": sha256(p)}
    agg = hashlib.sha256()
    for k in sorted(files):
        agg.update(f"{k}:{files[k]['sha256']}".encode())
    return {"per_file": files, "aggregate_sha256": agg.hexdigest(),
            "file_count": len(files)}


def code_fingerprint() -> dict:
    """SHA256 of the source files that were patched, so the reproduction can
    state exactly which code produced the numbers."""
    out = {}
    for rel in ("SOM/Reaction.py", "SOM/utils.py", "SOM/predit.py",
                "SOM/load_model.py", "SOM/descriptors.py",
                "Substrates/predict.py", "Substrates/load_model.py",
                "predict_main.py", "data/Substrate/test.csv",
                "data/SOM/test.csv", "data/Rule/rule.csv"):
        p = DM / rel
        if p.exists():
            out[rel] = {"bytes": p.stat().st_size, "sha256": sha256(p)}
    return out


def env_fingerprint() -> dict:
    def ver(mod):
        try:
            import importlib.metadata as md
            return md.version(mod)
        except Exception:
            return None
    info = {"python": sys.version.split()[0],
            "platform": sys.platform,
            "packages": {m: ver(m) for m in
                         ("chemprop", "torch", "rdkit", "numpy", "pandas",
                          "scikit-learn")}}
    try:
        import torch
        info["cuda_available"] = bool(torch.cuda.is_available())
        if torch.cuda.is_available():
            info["cuda_device"] = torch.cuda.get_device_name(0)
    except Exception:
        pass
    try:
        info["gpu"] = subprocess.run(
            ["nvidia-smi", "--query-gpu=name,memory.total",
             "--format=csv,noheader"],
            capture_output=True, text=True, timeout=30).stdout.strip()
    except Exception:
        pass
    return info


# --------------------------------------------------------------------------
# metrics
# --------------------------------------------------------------------------
def binary_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict:
    """Standard binary classification metrics, safe on degenerate inputs."""
    from sklearn.metrics import (roc_auc_score, average_precision_score,
                                 accuracy_score, precision_score,
                                 recall_score, jaccard_score)
    out = {}
    yt = np.asarray(y_true).ravel()
    yp = np.asarray(y_pred).ravel()
    out["n"] = int(yt.size)
    out["n_positive"] = int((yt == 1).sum())
    out["accuracy"] = float(accuracy_score(yt, yp))
    out["precision"] = float(precision_score(yt, yp, zero_division=0))
    out["recall"] = float(recall_score(yt, yp, zero_division=0))
    out["sensitivity"] = out["recall"]
    out["specificity"] = float(((yt == 0) & (yp == 0)).sum() /
                                max(1, (yt == 0).sum()))
    out["jaccard"] = float(jaccard_score(yt, yp, zero_division=0))
    if len(np.unique(yt)) > 1:
        out["auc"] = float(roc_auc_score(yt, yp))
        out["prc"] = float(average_precision_score(yt, yp))
    else:
        out["auc"] = None
        out["prc"] = None
    return out


def per_molecule_som_metrics(true_list: list, pred_list: list,
                             score_list: list | None = None) -> dict:
    """SOM module, 'R' variant: metrics averaged per molecule.

    TOP-1 / TOP-2 are RANKING metrics: the predicted sites are ordered by
    their predicted score (highest first), and the metric is hit when a true
    metabolic site appears first / within the first two.  Using the binary
    label order instead would make TOP-2 smaller than TOP-1, which is
    impossible for a ranking metric — that is how the bug was caught.

    When `score_list` is given it is used for the ranking; otherwise the
    binary prediction is used and TOP-N falls back to index order.
    """
    accs, jacs, top1, top2, nonempty = [], [], [], [], 0
    for i, (t, p) in enumerate(zip(true_list, pred_list)):
        t = np.asarray(t).ravel()
        p = np.asarray(p).ravel()
        if t.size == 0:
            continue
        pred_idx = np.where(p == 1)[0]
        true_idx = set(np.where(t == 1)[0].tolist())
        if pred_idx.size:
            nonempty += 1
        accs.append(float((t == p).mean()))
        inter = len(true_idx & set(pred_idx.tolist()))
        union = len(true_idx | set(pred_idx.tolist()))
        jacs.append(inter / union if union else 1.0)
        # rank the predicted sites by score, highest first
        if score_list is not None and i < len(score_list):
            sc = np.asarray(score_list[i], dtype=float).ravel()
            order = sorted(pred_idx.tolist(),
                           key=lambda k: (-sc[k] if k < sc.size else 0.0))
        else:
            order = pred_idx.tolist()
        # TOP-N is CUMULATIVE: the true site must appear among the N
        # highest-ranked predicted sites.  TOP-2 can therefore never be
        # smaller than TOP-1.  Counting only the N-th site (rather than any
        # of the first N) would make the two mutually exclusive and produce
        # the nonsensical TOP-2 < TOP-1.
        # TOP-N is CUMULATIVE and defined on the ranked prefix: the true site
        # must appear among the N highest-ranked predicted sites.  When the
        # model predicts fewer than N sites, the available prefix is used, so
        # a single correct prediction is a TOP-2 hit as well as a TOP-1 hit.
        # TOP-2 can therefore never be smaller than TOP-1.
        top1.append(1.0 if (order and int(order[0]) in true_idx) else 0.0)
        top2.append(1.0 if any(int(k) in true_idx for k in order[:2]) else 0.0)
    return {
        "n_molecules": len(accs),
        "ACC_R": float(np.mean(accs)) if accs else None,
        "Jaccard_R": float(np.mean(jacs)) if jacs else None,
        "TOP1": float(np.mean(top1)) if top1 else None,
        "TOP2": float(np.mean(top2)) if top2 else None,
        "molecules_with_any_prediction": nonempty,
    }


# --------------------------------------------------------------------------
# stage 1: substrate module
# --------------------------------------------------------------------------
def stage_substrate(args) -> dict:
    """Substrate recognition on the authors' own 254-molecule test set."""
    from Substrates import predict as sub_predict
    from Substrates import load_model as sub_model
    from SOM.utils import add_target_col_sub

    test_csv = DM / "data/Substrate/test.csv"
    df = pd.read_csv(test_csv)
    truth = df[ENZYMES].copy()

    work = OUT / "stage1_substrate"
    work.mkdir(parents=True, exist_ok=True)
    prep = work / "substrate_test_input.csv"
    # chemprop's get_data() requires every declared target column to be
    # present in the CSV, so the label columns are carried through.  They are
    # only read as extra features — the predictions come from the checkpoint,
    # not from the labels — and the ground truth used for scoring is the
    # original `truth` frame above, not what the model saw.
    df[["Smiles"] + ENZYMES].to_csv(prep, index=False)

    os.chdir(DM)  # the loaders use relative './Model/...' paths
    print("[stage1] running substrate ensemble inference ...", flush=True)
    t0 = time.time()
    pred_pd, vars_pd = sub_predict.ensemble_pred(
        modelpath_list=sub_model.multi_model, datapath=str(prep), varout=True)
    print(f"[stage1] done in {time.time()-t0:.1f}s", flush=True)

    pred_label = sub_predict.get_pred_label(pred_pd)
    pred_label.to_csv(work / "substrate_pred.csv")

    # align rows on the input order
    pred_label = pred_label.reset_index(drop=True)
    per_enzyme = {}
    for e in ENZYMES:
        # Blank cells in the shipped test set are NOT negative labels: 132 of
        # the 254 molecules have at least one blank enzyme label, and the
        # blank counts per enzyme (78-124) closely match the paper's
        # "Non-substrate" column (113-123) in Table 1.  A blank therefore
        # means "not annotated for this isoform", and scoring it as a
        # negative systematically inflates specificity and ACC.
        #
        # Both scorings are reported: `annotated_only` is the correct one,
        # `blank_as_negative` is kept only to show how much the choice moves
        # the numbers.
        s = truth[e]
        mask = s.notna().to_numpy()
        yt_full = s.fillna(0).astype(int).to_numpy()
        yp_full = pred_label[e].fillna(0).astype(int).to_numpy()
        yt = s[mask].astype(int).to_numpy()
        yp = pred_label[e][mask].fillna(0).astype(int).to_numpy()

        m_ann = binary_metrics(yt, yp) if yt.size else {}
        m_blank = binary_metrics(yt_full, yp_full)
        m_ann["n_positive_true"] = int((yt == 1).sum())
        m_ann["n_negative_true"] = int((yt == 0).sum())
        m_ann["n_positive_pred"] = int((yp == 1).sum())
        m_ann["n_blank_excluded"] = int((~mask).sum())
        m_ann["blank_as_negative_variant"] = {
            k: m_blank[k] for k in
            ("accuracy", "precision", "recall", "specificity", "jaccard",
             "auc", "prc")}
        per_enzyme[e] = m_ann

    # weighted average by number of true substrates (the paper's weighting)
    weights = np.array([per_enzyme[e]["n_positive_true"] for e in ENZYMES],
                       dtype=float)
    weights = weights / weights.sum() if weights.sum() else weights

    def wavg(key):
        vals = [(per_enzyme[e][key], weights[i]) for i, e in enumerate(ENZYMES)
                if per_enzyme[e].get(key) is not None]
        if not vals:
            return None
        return float(sum(v * w for v, w in vals) / sum(w for _, w in vals))

    overall = {k: wavg(k) for k in
               ("accuracy", "precision", "recall", "sensitivity", "specificity",
                "jaccard", "auc", "prc")}

    # the same weighted average under the (incorrect) blank-as-negative
    # reading, kept so the sensitivity of the result to this choice is
    # explicit rather than hidden
    def wavg_blank(k):
        vals = []
        for i, e in enumerate(ENZYMES):
            v = per_enzyme[e]["blank_as_negative_variant"].get(k)
            if v is None:
                continue
            vals.append((v, weights[i]))
        if not vals:
            return None
        return float(sum(v * w for v, w in vals) / sum(w for _, w in vals))
    overall_blank = {k: wavg_blank(k) for k in
                     ("accuracy", "precision", "recall", "sensitivity",
                      "specificity", "jaccard", "auc", "prc")}

    # dataset composition check against the paper's Table 1
    comp = {"substrate": {e: int((truth[e] == 1).sum()) for e in ENZYMES},
            "non_substrate": {e: int((truth[e] == 0).sum()) for e in ENZYMES},
            "unannotated_blank": {e: int(truth[e].isna().sum())
                                  for e in ENZYMES},
            "n_molecules": int(len(df)),
            "n_molecules_with_any_blank": int(
                truth[ENZYMES].isna().any(axis=1).sum())}

    return {"per_enzyme": per_enzyme, "weighted_average": overall,
            "weighted_average_blank_as_negative": overall_blank,
            "dataset_composition_computed": comp,
            "seconds": round(time.time() - t0, 1)}


# --------------------------------------------------------------------------
# stage 2: SOM module
# --------------------------------------------------------------------------
def stage_som(args) -> dict:
    """Site-of-metabolism on the authors' own 67-molecule labelled test set."""
    from SOM import predit as som_predict
    from SOM.utils import add_target_col

    test_csv = DM / "data/SOM/test.csv"
    df = pd.read_csv(test_csv)
    smi_col = "Smiles"

    # The ground-truth file names its columns by ENZYME (atom_CYP1A2, ...),
    # while the predictor emits them by INDEX (atom_0 .. atom_8).  Both sides
    # are mapped onto the same enzyme list here so that no enzyme can be
    # silently shifted by one position.
    truth_cols = ([f"atom_{e}" for e in ENZYMES] +
                   [f"bond_{e}" for e in ENZYMES])
    truth = df[[smi_col] + truth_cols].copy()
    for c in truth_cols:
        truth[c] = truth[c].apply(
            lambda s: [int(x) for x in
                       (s if isinstance(s, list) else
                        __import__("ast").literal_eval(s))])

    work = OUT / "stage2_som"
    work.mkdir(parents=True, exist_ok=True)
    prep = work / "som_test_input.csv"
    # same reason as stage 1: chemprop's get_data() requires the declared
    # target columns to exist in the CSV.  They are carried through but are
    # NOT used for scoring — the scores come from the checkpoint, and the
    # ground truth used for scoring is the `truth` frame above.
    # The SOM predictor declares its targets as atom_0..atom_8 / bond_0..bond_8
    # (index-named), so the input CSV is written with those names; the
    # enzyme-named truth columns are kept separately in `truth` for scoring.
    prep_df = df[[smi_col] + truth_cols].copy()
    for i, e in enumerate(ENZYMES):
        prep_df[f"atom_{i}"] = prep_df[f"atom_{e}"]
        prep_df[f"bond_{i}"] = prep_df[f"bond_{e}"]
    prep_df[[smi_col] + [f"atom_{i}" for i in range(9)] +
             [f"bond_{i}" for i in range(9)]].to_csv(prep, index=False)

    os.chdir(DM)
    print("[stage2] running SOM ensemble inference (5 atom + 5 bond models)...",
          flush=True)
    t0 = time.time()
    pred, pred_label, pred_var = som_predict.predict_csv(
        datapath=str(prep), savepathpkl=str(work),
        atom_descriptors=False, mol_descriptors=False,
        normalization=False, ensemble=True,
        threshold=som_predict.threshold)
    print(f"[stage2] done in {time.time()-t0:.1f}s", flush=True)
    pred.to_csv(work / "som_scores.csv", index=False)
    pred_label.to_csv(work / "som_labels.csv", index=False)

    # The predictor names its columns atom_0..atom_8 / bond_0..bond_8
    # (zero-based, as chemprop emits task_1..task_9 -> index 0..8), while the
    # ground-truth file uses atom_1..atom_9 (one-based).  The mapping is
    # explicit here rather than positional, so a mismatch cannot silently
    # shift every enzyme by one.
    per_enzyme = {}
    for i, e in enumerate(ENZYMES):
        per_enzyme[e] = {}
        for kind, tcol, pcol in (("atom", f"atom_{e}", f"atom_{i}"),
                                 ("bond", f"bond_{e}", f"bond_{i}")):
            yt = truth[tcol].tolist()
            yp = pred_label[pcol].tolist()
            sc = pred[pcol].tolist()
            # A: pooled over all sites of all molecules
            ytp = np.concatenate([np.asarray(x) for x in yt]) if yt else np.array([])
            ypp = np.concatenate([np.asarray(x) for x in yp]) if yp else np.array([])
            pooled = binary_metrics(ytp, ypp) if ytp.size else {}
            # R: averaged per molecule
            permol = per_molecule_som_metrics(yt, yp, score_list=sc)
            per_enzyme[e][kind] = {"pooled_A": pooled, "per_molecule_R": permol}

    return {"per_enzyme": per_enzyme, "n_molecules": int(len(df)),
            "seconds": round(time.time() - t0, 1)}


# --------------------------------------------------------------------------
# stage 3: rules module (metabolite generation)
# --------------------------------------------------------------------------
def stage_rules(args) -> dict:
    """Metabolite generation: run the rule module over the SOM test set and
    compare the generated products with the authors' expected products."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    from SOM.utils import add_target_col, get_reaction_type
    from SOM.Reaction import get_products_all

    df = pd.read_csv(DM / "data/Rule/rule.csv")
    rule_df = pd.read_csv(DM / "data/SOM/test.csv")
    smi_col = "Smiles"

    # the rule file carries the expected products as a python list literal
    import ast
    expected = {}
    for _, r in df.iterrows():
        try:
            prods = r["Products"]
            if isinstance(prods, str):
                prods = ast.literal_eval(prods)
            expected[int(r["SMI_Idx"])] = [str(p) for p in prods]
        except Exception:
            expected[int(r["SMI_Idx"])] = []

    work = OUT / "stage3_rules"
    work.mkdir(parents=True, exist_ok=True)

    # the true labelled sites per molecule (from the SOM ground truth) drive
    # the rule application — this tests the RULES module in isolation, which
    # is what the paper's Fig. 5C measures.
    rows = []
    n_hit = n_total = 0
    top1_hit = top2_hit = 0
    for idx, r in rule_df.iterrows():
        smi = r[smi_col]
        exp = expected.get(idx, [])
        exp_canon = set()
        for p in exp:
            m = Chem.MolFromSmiles(p)
            if m:
                exp_canon.add(Chem.MolToSmiles(m))
        generated = []
        for i, e in enumerate(ENZYMES):
            a = r[f"atom_{e}"]
            b = r[f"bond_{e}"]
            a = [int(x) for x in (a if isinstance(a, list)
                                 else ast.literal_eval(a))]
            b = [int(x) for x in (b if isinstance(b, list)
                                 else ast.literal_eval(b))]
            if sum(a) == 0 and sum(b) == 0:
                continue
            try:
                prods = get_products_all(smi, a, b)
            except Exception:
                continue
            if not prods:
                continue
            for (site, rtype), prod in prods.items():
                if prod is None:
                    continue
                if isinstance(prod, (list, tuple)):
                    generated.extend((site, rtype, x) for x in prod)
                else:
                    generated.append((site, rtype, prod))
        # canonicalise in generation order — TOP-1/TOP-2 need the RANK of
        # the generated products, so the order must be preserved and must
        # not be replaced by a set.
        gen_canon = []
        for _, _, p in generated:
            m = Chem.MolFromSmiles(p)
            if m:
                gen_canon.append(Chem.MolToSmiles(m))
        gen_set = set(gen_canon)
        inter = len(gen_set & exp_canon)
        union = len(gen_set | exp_canon)
        rows.append({
            "smiles_idx": idx, "smiles": smi,
            "n_expected": len(exp_canon), "n_generated": len(gen_set),
            "n_match": inter,
            "exact_any_hit": int(inter > 0),
            "jaccard": inter / union if union else (1.0 if not exp_canon else 0.0),
            "expected": ";".join(sorted(exp_canon)),
            "generated": ";".join(gen_canon),
        })
        n_total += 1
        if inter > 0:
            n_hit += 1
        # TOP-1: the FIRST generated product is an expected one.
        # TOP-2: an expected product is among the first TWO generated.
        # (TOP-2 can never be smaller than TOP-1 — if it is, the ordering is
        # broken and the metric would be meaningless.)
        # cumulative TOP-N over the ranked generated products
        if gen_canon:
            if gen_canon[0] in exp_canon:
                top1_hit += 1
            if any(g in exp_canon for g in gen_canon[:2]):
                top2_hit += 1

    out_df = pd.DataFrame(rows)
    out_df.to_csv(work / "rules_products.tsv", sep="\t", index=False)
    return {
        "n_molecules": n_total,
        "exact_any_hit": n_hit,
        "exact_any_hit_rate": n_hit / n_total if n_total else None,
        "mean_jaccard": float(out_df["jaccard"].mean()) if n_total else None,
        "TOP1": top1_hit / n_total if n_total else None,
        "TOP2": top2_hit / n_total if n_total else None,
        "seconds": 0,
    }


# --------------------------------------------------------------------------
# stage 4: single-task models + the authors' own CV artefacts
# --------------------------------------------------------------------------
def stage_singletask(args) -> dict:
    """Single-task SOM models on the authors' own test set.

    The paper's headline per-isoform AUC numbers (CYP1A2 0.92, CYP2D6 0.93,
    CYP3A4 0.94) are stated for the SINGLE-TASK framework.  The repository
    ships those single-task checkpoints under
    `Model/SOM/single_model/{atom,bond}_result/result_{i}/model_0/model.pt`,
    so the claim can be tested directly instead of being inferred from the
    multi-task ensemble.

    The repository also ships the authors' own cross-validation results
    (`auc_*.json`, one per fold).  Those are the numbers behind Fig. 4; they
    are read here as an independent reference, never as our own result.
    """
    from chemprop.utils import load_checkpoint
    from chemprop.train import predict
    from chemprop.args import TrainArgs
    from chemprop.data import get_data, get_task_names, MoleculeDataLoader
    from rdkit import Chem

    df = pd.read_csv(DM / "data/SOM/test.csv")
    smi_col = "Smiles"
    truth_cols = ([f"atom_{e}" for e in ENZYMES] +
                   [f"bond_{e}" for e in ENZYMES])
    import ast as _ast

    def _onehot(s):
        return [int(x) for x in (s if isinstance(s, list)
                                 else _ast.literal_eval(s))]

    truth = {c: [_onehot(v) for v in df[c]] for c in truth_cols}

    work = OUT / "stage4_singletask"
    work.mkdir(parents=True, exist_ok=True)
    # chemprop's get_data() requires the declared target column to exist in
    # the CSV.  The single-task checkpoints are per-enzyme, so the input is
    # rewritten per enzyme with that enzyme's own label column present.
    os.chdir(DM)
    per_enzyme = {}
    for kind in ("atom", "bond"):
        for i, e in enumerate(ENZYMES):
            prep = work / f"som_test_input_{kind}_{i}.csv"
            # the checkpoint's task is named by INDEX (atom_0), the truth file
            # by ENZYME (atom_CYP1A2); both are written so that chemprop
            # finds the declared target column
            sub = df[[smi_col]].copy()
            sub[f"{kind}_{e}"] = df[f"{kind}_{e}"]
            sub[f"{kind}_{i}"] = df[f"{kind}_{e}"]
            sub.to_csv(prep, index=False)
            model_path = (f"./Model/SOM/single_model/{kind}_result/"
                          f"result_{i}/model_0/model.pt")
            if not os.path.exists(model_path):
                per_enzyme.setdefault(e, {})[kind] = {"status": "NO_CHECKPOINT"}
                continue
            arguments = ['--data_path', str(prep),
                         '--dataset_type', 'classification']
            a = TrainArgs().parse_args(arguments)
            a.data_path = str(prep)
            a.smiles_columns = [smi_col]
            a.target_columns = [f"{kind}_{i}"]
            a.is_atom_bond_targets = True
            if kind == "atom":
                a.atom_targets = [f"atom_{i}"]
                a.bond_targets = []
            else:
                a.bond_targets = [f"bond_{i}"]
                a.atom_targets = []
            a.task_names = get_task_names(path=str(prep),
                                         smiles_columns=[smi_col],
                                         target_columns=[f"{kind}_{i}"],
                                         ignore_columns=a.ignore_columns)
            a.atom_descriptors = None
            data = get_data(path=str(prep), args=a,
                            atom_descriptors_path=None, skip_none_targets=True)
            loader = MoleculeDataLoader(dataset=data, batch_size=1,
                                        num_workers=0)
            model = load_checkpoint(path=model_path)
            preds = predict(model=model, data_loader=loader)

            flat = np.asarray(preds[0]).ravel()
            yp_list, sc_list = [], []
            off = 0
            for smi in df[smi_col]:
                mol = Chem.MolFromSmiles(smi)
                n = mol.GetNumAtoms() if kind == "atom" else mol.GetNumBonds()
                chunk = flat[off:off + n]
                off += n
                yp_list.append([1 if v >= 0.5 else 0 for v in chunk])
                sc_list.append([float(v) for v in chunk])

            tcol = f"{kind}_{e}"
            yt = truth[tcol]
            pooled = binary_metrics(np.concatenate([np.asarray(x) for x in yt]),
                                    np.concatenate([np.asarray(x) for x in yp_list]))
            permol = per_molecule_som_metrics(yt, yp_list, score_list=sc_list)
            per_enzyme.setdefault(e, {})[kind] = {
                "pooled_A": pooled, "per_molecule_R": permol}

    # ---- the authors' own CV artefacts, read as an external reference ----
    author_cv = {}
    for kind, sub in (("bond", "bond_result"), ("atom", "atom_result")):
        base = MODEL_ROOT / "SOM/single_model" / sub
        files = sorted(base.glob("auc_*.json"))
        if not files:
            author_cv[kind] = {"status": "NO_AUC_JSON"}
            continue
        folds = []
        for f in files:
            j = json.loads(f.read_text())
            folds.append(j)
        keys = list(folds[0].keys())
        per_key = {}
        for k in keys:
            arr = np.array([[x for x in fold[k][:9]] for fold in folds],
                           dtype=float)
            per_key[k] = {"mean": arr.mean(axis=0).tolist(),
                          "std": arr.std(axis=0).tolist(),
                          "n_folds": int(arr.shape[0])}
        author_cv[kind] = {
            "files": [f.name for f in files],
            "per_enzyme": {
                e: {k: {"mean": per_key[k]["mean"][i],
                        "std": per_key[k]["std"][i]}
                    for k in keys if k in per_key}
                for i, e in enumerate(ENZYMES)},
            "note": "These are the AUTHORS' own cross-validation numbers, "
                    "shipped in the repository.  They are an external "
                    "reference for the paper's Fig. 4, not a result "
                    "produced by this script.",
        }

    return {"per_enzyme": per_enzyme, "author_cv_reference": author_cv,
            "n_molecules": int(len(df)), "seconds": 0}


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all",
                    choices=["all", "substrate", "som", "rules", "singletask"])
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    print("=== environment ===")
    env = env_fingerprint()
    print(json.dumps(env, indent=2))

    print("=== fingerprints ===")
    wf = weights_fingerprint()
    cf = code_fingerprint()
    print(f"weights: {wf['file_count']} files, aggregate "
          f"{wf['aggregate_sha256'][:16]}...")

    results = {"scope": "P2_DEEPMETAB_ORIGINAL_MODEL_REPRODUCTION",
               "generated_utc": datetime.now(timezone.utc).isoformat(),
               "environment": env,
               "weights_fingerprint": wf,
               "code_fingerprint": cf,
               "paper_reference": PAPER_REFERENCE}

    sys.path.insert(0, str(DM))
    if args.stage in ("all", "substrate"):
        print("\n=== stage 1: substrate module ===", flush=True)
        results["stage1_substrate"] = stage_substrate(args)
    if args.stage in ("all", "som"):
        print("\n=== stage 2: SOM module ===", flush=True)
        results["stage2_som"] = stage_som(args)
    if args.stage in ("all", "rules"):
        print("\n=== stage 3: rules module ===", flush=True)
        results["stage3_rules"] = stage_rules(args)
    if args.stage in ("all", "singletask"):
        print("\n=== stage 4: single-task models + author CV artefacts ===",
              flush=True)
        results["stage4_singletask"] = stage_singletask(args)

    out_file = OUT / "P2_DEEPMETAB_REPRODUCTION.json"
    out_file.write_text(json.dumps(results, ensure_ascii=False, indent=2),
                        encoding="utf-8")
    print(f"\nsaved -> {out_file}")


if __name__ == "__main__":
    main()
