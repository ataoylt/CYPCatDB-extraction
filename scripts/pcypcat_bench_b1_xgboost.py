#!/usr/bin/env python3
"""B1: Morgan + XGBoost on the same Gold test / W1 / three splits as M1–M4."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem
from sklearn.metrics import (
    balanced_accuracy_score,
    f1_score,
    matthews_corrcoef,
)
from sklearn.ensemble import HistGradientBoostingClassifier

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pcypcat_bench_common import SPLITS, class_weights, labels  # noqa: E402


def morgan_matrix(smiles: list[str], n_bits: int = 2048, radius: int = 2) -> np.ndarray:
    try:
        from rdkit.Chem import rdFingerprintGenerator

        gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits)
        use_gen = True
    except Exception:
        from rdkit.Chem import AllChem

        gen = None
        use_gen = False
    X = np.zeros((len(smiles), n_bits), dtype=np.float32)
    for i, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        if use_gen:
            on = list(gen.GetFingerprint(mol).GetOnBits())
        else:
            on = list(AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits).GetOnBits())
        X[i, on] = 1.0
    return X


def metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    return {
        "mcc": float(matthews_corrcoef(y_true, y_pred)) if len(set(y_true.tolist())) > 1 else 0.0,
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
    ap.add_argument("--out", type=Path, default=REPO / "output/pcypcat_bench_v1.0/results/b1_morgan_histgbdt.tsv")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    rows = list(csv.DictReader(args.bench.open(encoding="utf-8")))
    X = morgan_matrix([r["substrate_smiles"] for r in rows])
    y = labels(rows)
    idx = {r["event_id"]: i for i, r in enumerate(rows)}

    fields = [
        "model",
        "split",
        "evidence_scheme",
        "n_train",
        "n_test_gold",
        "mcc",
        "balanced_accuracy",
        "macro_f1",
        "minority_f1",
        "oxygenation_f1",
        "n_pred_oxygenation",
        "n_pred_non_oxygenation",
    ]
    out_rows = []
    for split in SPLITS:
        train = [r for r in rows if r[split] == "train" and r["evidence_tier"] == "Gold"]
        test = [r for r in rows if r[split] == "test" and r["evidence_tier"] == "Gold"]
        tr = [idx[r["event_id"]] for r in train]
        te = [idx[r["event_id"]] for r in test]
        y_tr, y_te = y[tr], y[te]
        sw = np.ones(len(y_tr))
        cw = class_weights(y_tr, sw)
        sample_w = np.array([cw[k] for k in range(len(y_tr))])
        # scale_pos_weight still set from counts; sample_weight carries class balance
        clf = HistGradientBoostingClassifier(
            max_iter=400,
            learning_rate=0.05,
            max_depth=6,
            l2_regularization=0.1,
            random_state=args.seed,
        )
        clf.fit(X[tr], y_tr, sample_weight=sample_w)
        pred = clf.predict(X[te])
        m = metrics(y_te, pred)
        rec = {
            "model": "B1_morgan_histgbdt",
            "split": split,
            "evidence_scheme": "W1",
            "n_train": len(train),
            "n_test_gold": len(test),
            **m,
        }
        out_rows.append(rec)
        print(
            f"B1-HGB {split} MCC={m['mcc']:.3f} BAcc={m['balanced_accuracy']:.3f} "
            f"macroF1={m['macro_f1']:.3f} minF1={m['minority_f1']:.3f}",
            flush=True,
        )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
