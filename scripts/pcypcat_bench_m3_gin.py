#!/usr/bin/env python3
"""M3: substrate GIN-only oxygenation recognition (no sequence / family / species).

Main result: W1 Gold-only. Silver W2–W4 are sensitivity rows.
Intended to run on 192.168.18.156 (CUDA), not the laptop.
"""

from __future__ import annotations

import argparse
import csv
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
    SILVER_WEIGHTS,
    SPLITS,
    class_weights,
    evidence_weights,
    labels,
)

ATOMS = ("C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B", "Si", "Se", "other")
HYB = {
    Chem.rdchem.HybridizationType.SP: 0,
    Chem.rdchem.HybridizationType.SP2: 1,
    Chem.rdchem.HybridizationType.SP3: 2,
}


def atom_features(atom: Chem.Atom) -> list[float]:
    sym = atom.GetSymbol()
    one = [1.0 if (sym == a or (a == "other" and sym not in ATOMS[:-1])) else 0.0 for a in ATOMS]
    deg = [0.0] * 7
    deg[min(atom.GetDegree(), 6)] = 1.0
    ch = [0.0] * 5
    ch[min(max(atom.GetFormalCharge() + 2, 0), 4)] = 1.0
    arom = [1.0 if atom.GetIsAromatic() else 0.0]
    hy = [0.0] * 4
    hy[HYB.get(atom.GetHybridization(), 3)] = 1.0
    return one + deg + ch + arom + hy


FEAT_DIM = len(atom_features(Chem.MolFromSmiles("C").GetAtomWithIdx(0)))


def mol_graph(smiles: str) -> tuple[torch.Tensor, torch.Tensor] | None:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    x = torch.tensor([atom_features(a) for a in mol.GetAtoms()], dtype=torch.float32)
    n = x.size(0)
    adj = torch.zeros(n, n, dtype=torch.float32)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        adj[i, j] = 1.0
        adj[j, i] = 1.0
    return x, adj


class GINLayer(nn.Module):
    def __init__(self, dim: int, hidden: int, eps: float = 0.0):
        super().__init__()
        self.eps = eps
        self.mlp = nn.Sequential(
            nn.Linear(dim, hidden),
            nn.ReLU(),
            nn.Linear(hidden, dim),
        )

    def forward(self, h: torch.Tensor, adj: torch.Tensor) -> torch.Tensor:
        neigh = adj @ h
        return self.mlp((1.0 + self.eps) * h + neigh)


class SubstrateGIN(nn.Module):
    def __init__(self, in_dim: int, hidden: int = 64, layers: int = 3, dropout: float = 0.2):
        super().__init__()
        self.lin0 = nn.Linear(in_dim, hidden)
        self.gnn = nn.ModuleList([GINLayer(hidden, hidden) for _ in range(layers)])
        self.dropout = dropout
        self.cls = nn.Sequential(
            nn.Linear(hidden, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )

    def forward(self, x: torch.Tensor, adj: torch.Tensor) -> torch.Tensor:
        h = torch.relu(self.lin0(x))
        for layer in self.gnn:
            h = torch.relu(layer(h, adj))
            h = torch.dropout(h, self.dropout, self.training)
        g = h.sum(dim=0)
        return self.cls(g).squeeze(-1)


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


def train_eval(
    graphs: list[tuple[torch.Tensor, torch.Tensor]],
    y: np.ndarray,
    w: np.ndarray,
    train_idx: list[int],
    test_idx: list[int],
    device: torch.device,
    epochs: int,
    lr: float,
    seed: int,
) -> np.ndarray:
    random.seed(seed)
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = SubstrateGIN(FEAT_DIM).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=1e-4)
    loss_fn = nn.BCEWithLogitsLoss(reduction="none")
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
            loss = loss_fn(logit, target) * float(w[i])
            loss.backward()
            opt.step()
    model.eval()
    pred = []
    with torch.no_grad():
        for i in test_idx:
            x, adj = graphs[i]
            logit = model(x.to(device), adj.to(device))
            pred.append(int(logit.sigmoid().item() >= 0.5))
    return np.array(pred, dtype=np.int64)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--epochs", type=int, default=80)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--primary-only-w1", action="store_true")
    args = ap.parse_args()

    rows = list(csv.DictReader(args.bench.open(encoding="utf-8")))
    graphs = []
    keep = []
    for r in rows:
        g = mol_graph(r["substrate_smiles"])
        if g is None:
            continue
        graphs.append(g)
        keep.append(r)
    rows = keep
    y_all = labels(rows)
    schemes = (("W1", 0.0),) if args.primary_only_w1 else SILVER_WEIGHTS

    if torch.cuda.is_available():
        device = torch.device("cuda")
    elif torch.backends.mps.is_available():
        raise SystemExit("Refuse MPS/laptop run: use CUDA host 192.168.18.156")
    else:
        device = torch.device("cpu")
        print("WARNING: CUDA not found; training on CPU", flush=True)

    print("n", len(rows), "feat_dim", FEAT_DIM, "device", device, "rdkit", Chem.rdBase.rdkitVersion, flush=True)
    out_rows = []
    fields = [
        "model",
        "split",
        "evidence_scheme",
        "silver_weight",
        "primary_result",
        "n_train",
        "n_train_gold",
        "n_test_gold",
        "n_test_gold_non_oxygenation",
        "mcc",
        "balanced_accuracy",
        "macro_f1",
        "minority_f1",
        "oxygenation_f1",
        "n_pred_oxygenation",
        "n_pred_non_oxygenation",
        "rdkit_version",
        "torch_version",
        "device",
    ]
    for split in SPLITS:
        train_pos = [i for i, r in enumerate(rows) if r[split] == "train"]
        test_pos = [i for i, r in enumerate(rows) if r[split] == "test" and r["evidence_tier"] == "Gold"]
        y_test = y_all[test_pos]
        for scheme, silver_w in schemes:
            if silver_w == 0.0:
                use = [i for i in train_pos if rows[i]["evidence_tier"] == "Gold"]
            else:
                use = train_pos
            y_tr = y_all[use]
            sw = evidence_weights([rows[i] for i in use], silver_w)
            cw = class_weights(y_tr, sw)
            w_full = np.zeros(len(rows), dtype=np.float64)
            for k, i in enumerate(use):
                w_full[i] = sw[k] * cw[k]
            pred = train_eval(graphs, y_all, w_full, use, test_pos, device, args.epochs, 1e-3, args.seed)
            m = metrics(y_test, pred)
            rec = {
                "model": "M3_substrate_gin",
                "split": split,
                "evidence_scheme": scheme,
                "silver_weight": silver_w,
                "primary_result": "Y" if scheme == "W1" else "N",
                "n_train": len(use),
                "n_train_gold": sum(rows[i]["evidence_tier"] == "Gold" for i in use),
                "n_test_gold": len(test_pos),
                "n_test_gold_non_oxygenation": int((y_test == 0).sum()),
                **m,
                "rdkit_version": Chem.rdBase.rdkitVersion,
                "torch_version": torch.__version__,
                "device": str(device),
            }
            out_rows.append(rec)
            print(
                f"M3 {split} {scheme} MCC={m['mcc']:.3f} BAcc={m['balanced_accuracy']:.3f} "
                f"macroF1={m['macro_f1']:.3f} minF1={m['minority_f1']:.3f}",
                flush=True,
            )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)
    meta = {
        "comparison_focus": "M3 vs M1 (learned graph vs Morgan), not M3 vs M2",
        "primary_evidence_scheme": "W1",
        "feat_dim": FEAT_DIM,
        "n_graphs": len(rows),
    }
    args.out.with_suffix(".meta.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print("wrote", args.out)


if __name__ == "__main__":
    main()
