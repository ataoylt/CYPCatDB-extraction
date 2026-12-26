#!/usr/bin/env python3
"""M1 baseline: Morgan fingerprint + Random Forest (substrate only)."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    balanced_accuracy_score,
    f1_score,
    matthews_corrcoef,
)

REPO = Path(__file__).resolve().parents[1]
SPLITS = ("split_scaffold", "split_enzyme_family", "split_paper")
SILVER_WEIGHTS = (("W1", 0.0), ("W2", 0.25), ("W3", 0.5), ("W4", 1.0))
POS = "oxygenation"
NEG = "non_oxygenation"


def morgan_matrix(smiles: list[str], n_bits: int = 2048, radius: int = 2) -> np.ndarray:
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
    X = np.zeros((len(smiles), n_bits), dtype=np.uint8)
    for i, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        X[i] = gen.GetFingerprint(mol)
    return X


def labels(rows: list[dict[str, str]]) -> np.ndarray:
    return np.array([1 if r["oxygenation_label"] == POS else 0 for r in rows], dtype=np.int64)


def evidence_weights(rows: list[dict[str, str]], silver_w: float) -> np.ndarray:
    w = np.ones(len(rows), dtype=np.float64)
    for i, r in enumerate(rows):
        if r["evidence_tier"] != "Gold":
            w[i] = silver_w
    return w


def class_weights(y: np.ndarray, sw: np.ndarray) -> np.ndarray:
    """Inverse-frequency weights from evidence-weighted counts; orthogonal to Silver W."""
    pos = float(sw[y == 1].sum()) if np.any(y == 1) else 0.0
    neg = float(sw[y == 0].sum()) if np.any(y == 0) else 0.0
    tot = pos + neg
    out = np.ones(len(y), dtype=np.float64)
    if pos <= 0 or neg <= 0 or tot <= 0:
        return out
    out[y == 1] = tot / (2.0 * pos)
    out[y == 0] = tot / (2.0 * neg)
    return out


def metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    return {
        "mcc": float(matthews_corrcoef(y_true, y_pred)) if len(set(y_true)) > 1 else 0.0,
        "balanced_accuracy": float(balanced_accuracy_score(y_true, y_pred)),
        "macro_f1": float(f1_score(y_true, y_pred, average="macro", zero_division=0)),
        "minority_f1": float(f1_score(y_true, y_pred, pos_label=0, zero_division=0)),
        "oxygenation_f1": float(f1_score(y_true, y_pred, pos_label=1, zero_division=0)),
        "n_pred_oxygenation": int((y_pred == 1).sum()),
        "n_pred_non_oxygenation": int((y_pred == 0).sum()),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", type=Path, default=REPO / "output/pcypcat_bench_v1.0/PCYPCat-Bench_v1.0.csv")
    ap.add_argument("--out", type=Path, default=REPO / "output/pcypcat_bench_v1.0/results/m1_morgan_rf.tsv")
    ap.add_argument("--n-estimators", type=int, default=400)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    rows = list(csv.DictReader(args.bench.open(encoding="utf-8")))
    smiles = [r["substrate_smiles"] for r in rows]
    X_all = morgan_matrix(smiles)
    idx = {r["event_id"]: i for i, r in enumerate(rows)}

    out_rows: list[dict[str, object]] = []
    fields = [
        "model",
        "split",
        "evidence_scheme",
        "silver_weight",
        "class_weight",
        "n_train",
        "n_train_gold",
        "n_train_silver",
        "n_test_gold",
        "n_test_gold_non_oxygenation",
        "mcc",
        "balanced_accuracy",
        "macro_f1",
        "minority_f1",
        "oxygenation_f1",
        "n_pred_oxygenation",
        "n_pred_non_oxygenation",
    ]

    for split in SPLITS:
        train = [r for r in rows if r[split] == "train"]
        test = [r for r in rows if r[split] == "test" and r["evidence_tier"] == "Gold"]
        y_test = labels(test)
        X_test = X_all[[idx[r["event_id"]] for r in test]]

        # Majority baseline: always oxygenation
        maj = np.ones_like(y_test)
        m = metrics(y_test, maj)
        out_rows.append(
            {
                "model": "M0_majority_oxygenation",
                "split": split,
                "evidence_scheme": "NA",
                "silver_weight": "",
                "class_weight": "NA",
                "n_train": 0,
                "n_train_gold": 0,
                "n_train_silver": 0,
                "n_test_gold": len(test),
                "n_test_gold_non_oxygenation": int((y_test == 0).sum()),
                **m,
            }
        )

        for scheme, silver_w in SILVER_WEIGHTS:
            if silver_w == 0.0:
                use = [r for r in train if r["evidence_tier"] == "Gold"]
            else:
                use = train
            y_train = labels(use)
            X_train = X_all[[idx[r["event_id"]] for r in use]]
            sw = evidence_weights(use, silver_w)
            cw = class_weights(y_train, sw)
            final_w = sw * cw
            clf = RandomForestClassifier(
                n_estimators=args.n_estimators,
                random_state=args.seed,
                n_jobs=-1,
                min_samples_leaf=2,
            )
            clf.fit(X_train, y_train, sample_weight=final_w)
            pred = clf.predict(X_test)
            m = metrics(y_test, pred)
            out_rows.append(
                {
                    "model": "M1_morgan_rf",
                    "split": split,
                    "evidence_scheme": scheme,
                    "silver_weight": silver_w,
                    "class_weight": "balanced_from_weighted_counts",
                    "n_train": len(use),
                    "n_train_gold": sum(r["evidence_tier"] == "Gold" for r in use),
                    "n_train_silver": sum(r["evidence_tier"] != "Gold" for r in use),
                    "n_test_gold": len(test),
                    "n_test_gold_non_oxygenation": int((y_test == 0).sum()),
                    **m,
                }
            )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)
    print("wrote", args.out)
    for r in out_rows:
        if r["model"].startswith("M0") or r["evidence_scheme"] in {"NA", "W1", "W3"}:
            print(
                f"{r['model']}\t{r['split']}\t{r['evidence_scheme']}\t"
                f"MCC={r['mcc']:.3f}\tBAcc={r['balanced_accuracy']:.3f}\t"
                f"macroF1={r['macro_f1']:.3f}\tminF1={r['minority_f1']:.3f}"
            )


if __name__ == "__main__":
    main()
