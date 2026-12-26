#!/usr/bin/env python3
"""M4 frozen late fusion on PCYPCat-Bench v1.0.

M4-A (primary): Morgan + ESM-2, fusion MLP only.
M4-B (exploratory): retrain GIN as in M3 (W1), freeze it, concat graph embedding + ESM, fusion MLP.

CUDA host only (192.168.18.156). Primary scheme is W1.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import random
import sys
from pathlib import Path

import numpy as np
import torch
from rdkit import Chem
from sklearn.metrics import (
    balanced_accuracy_score,
    f1_score,
    matthews_corrcoef,
)
from torch import nn

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pcypcat_bench_common import (  # noqa: E402
    SPLITS,
    class_weights,
    clean_protein_sequence,
    evidence_weights,
    labels,
)
from pcypcat_bench_m3_gin import (  # noqa: E402
    FEAT_DIM,
    SubstrateGIN,
    mol_graph,
)


def morgan_row(smiles: str, n_bits: int = 2048, radius: int = 2) -> np.ndarray:
    mol = Chem.MolFromSmiles(smiles)
    x = np.zeros(n_bits, dtype=np.float32)
    if mol is None:
        return x
    try:
        from rdkit.Chem import rdFingerprintGenerator

        fp = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits).GetFingerprint(mol)
        on = list(fp.GetOnBits())
    except Exception:
        from rdkit.Chem import AllChem

        bv = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
        on = list(bv.GetOnBits())
    x[on] = 1.0
    return x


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


class FusionMLP(nn.Module):
    def __init__(self, dim: int, hidden: int = 256, dropout: float = 0.2):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(dim, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.net(x).squeeze(-1)


def train_mlp(X: np.ndarray, y: np.ndarray, w: np.ndarray, device: torch.device, seed: int, epochs: int) -> FusionMLP:
    torch.manual_seed(seed)
    np.random.seed(seed)
    random.seed(seed)
    model = FusionMLP(X.shape[1]).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
    loss_fn = nn.BCEWithLogitsLoss(reduction="none")
    xt = torch.tensor(X, dtype=torch.float32, device=device)
    yt = torch.tensor(y, dtype=torch.float32, device=device)
    wt = torch.tensor(w, dtype=torch.float32, device=device)
    n = len(y)
    for _ in range(epochs):
        perm = torch.randperm(n, device=device)
        model.train()
        for start in range(0, n, 64):
            idx = perm[start : start + 64]
            opt.zero_grad()
            loss = (loss_fn(model(xt[idx]), yt[idx]) * wt[idx]).mean()
            loss.backward()
            opt.step()
    model.eval()
    return model


@torch.no_grad()
def predict_mlp(model: FusionMLP, X: np.ndarray, device: torch.device) -> np.ndarray:
    logit = model(torch.tensor(X, dtype=torch.float32, device=device))
    return (logit.sigmoid() >= 0.5).cpu().numpy().astype(np.int64)


def gin_embed(model: SubstrateGIN, graphs: list, device: torch.device) -> np.ndarray:
    model.eval()
    out = []
    with torch.no_grad():
        for x, adj in graphs:
            x, adj = x.to(device), adj.to(device)
            h = torch.relu(model.lin0(x))
            for layer in model.gnn:
                h = torch.relu(layer(h, adj))
            out.append(h.sum(dim=0).cpu().numpy())
    return np.stack(out).astype(np.float32)


def train_gin_w1(graphs, y, train_idx, device, epochs, seed) -> SubstrateGIN:
    random.seed(seed)
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = SubstrateGIN(FEAT_DIM).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
    loss_fn = nn.BCEWithLogitsLoss(reduction="none")
    y_tr = y[train_idx]
    sw = np.ones(len(train_idx), dtype=np.float64)
    cw = class_weights(y_tr, sw)
    w_map = {i: cw[k] for k, i in enumerate(train_idx)}
    order = list(train_idx)
    for _ in range(epochs):
        random.shuffle(order)
        model.train()
        for i in order:
            x, adj = graphs[i]
            x, adj = x.to(device), adj.to(device)
            opt.zero_grad()
            logit = model(x, adj)
            target = torch.tensor(float(y[i]), device=device)
            (loss_fn(logit, target) * float(w_map[i])).backward()
            opt.step()
    model.eval()
    return model


def load_esm(rows: list[dict], cache: Path) -> np.ndarray:
    blob = np.load(cache, allow_pickle=True)
    cached = {k: blob[k] for k in blob.files}
    vecs = []
    missing = 0
    for r in rows:
        key = hashlib.sha256(r["clean_seq"].encode()).hexdigest()[:16]
        if key not in cached:
            missing += 1
            vecs.append(np.zeros(1280, dtype=np.float32))
        else:
            vecs.append(np.asarray(cached[key], dtype=np.float32))
    if missing:
        raise SystemExit(f"ESM cache missing {missing} sequences; expected {cache}")
    return np.stack(vecs)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", type=Path, required=True)
    ap.add_argument("--esm-cache", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--gin-epochs", type=int, default=80)
    ap.add_argument("--mlp-epochs", type=int, default=40)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    if not torch.cuda.is_available():
        raise SystemExit("Refuse non-CUDA run; use 192.168.18.156")
    device = torch.device("cuda")

    rows = list(csv.DictReader(args.bench.open(encoding="utf-8")))
    for r in rows:
        r["clean_seq"] = clean_protein_sequence(r["protein_sequence"])
    graphs = [mol_graph(r["substrate_smiles"]) for r in rows]
    if any(g is None for g in graphs):
        raise SystemExit("unparseable substrate in bench")
    y = labels(rows)
    X_esm = load_esm(rows, args.esm_cache)
    print("morgan...", flush=True)
    X_morgan = np.stack([morgan_row(r["substrate_smiles"]) for r in rows])
    print("n", len(rows), "morgan", X_morgan.shape, "esm", X_esm.shape, flush=True)

    fields = [
        "model",
        "input",
        "split",
        "evidence_scheme",
        "primary_result",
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

    def run_fusion(name, input_desc, X, split, train_idx, test_idx):
        y_tr, y_te = y[train_idx], y[test_idx]
        sw = np.ones(len(train_idx), dtype=np.float64)
        cw = class_weights(y_tr, sw)
        model = train_mlp(X[train_idx], y_tr, cw, device, args.seed, args.mlp_epochs)
        pred = predict_mlp(model, X[test_idx], device)
        m = metrics(y_te, pred)
        rec = {
            "model": name,
            "input": input_desc,
            "split": split,
            "evidence_scheme": "W1",
            "primary_result": "Y",
            "n_train": len(train_idx),
            "n_test_gold": len(test_idx),
            **m,
        }
        out_rows.append(rec)
        print(
            f"{name} {split} MCC={m['mcc']:.3f} BAcc={m['balanced_accuracy']:.3f} "
            f"macroF1={m['macro_f1']:.3f} minF1={m['minority_f1']:.3f}",
            flush=True,
        )

    for split in SPLITS:
        train_idx = [i for i, r in enumerate(rows) if r[split] == "train" and r["evidence_tier"] == "Gold"]
        test_idx = [i for i, r in enumerate(rows) if r[split] == "test" and r["evidence_tier"] == "Gold"]
        X_a = np.concatenate([X_morgan, X_esm], axis=1)
        run_fusion("M4A_morgan_esm", "morgan+esm_frozen", X_a, split, train_idx, test_idx)

        print(f"train frozen GIN for {split}...", flush=True)
        gin = train_gin_w1(graphs, y, train_idx, device, args.gin_epochs, args.seed)
        X_gin = gin_embed(gin, graphs, device)
        X_b = np.concatenate([X_gin, X_esm], axis=1)
        run_fusion("M4B_gin_esm", "gin_frozen+esm_frozen", X_b, split, train_idx, test_idx)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)
    args.out.with_suffix(".meta.json").write_text(
        json.dumps(
            {
                "primary": "M4A_morgan_esm",
                "exploratory": "M4B_gin_esm",
                "encoders": "frozen; fusion MLP only",
                "evidence": "W1 Gold-only",
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print("wrote", args.out)


if __name__ == "__main__":
    main()
