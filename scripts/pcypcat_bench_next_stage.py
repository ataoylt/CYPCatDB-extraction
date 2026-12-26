#!/usr/bin/env python3
"""Next-stage PCYPCat-Bench models on CUDA (192.168.18.156).

B1 Morgan+XGBoost
B3 frozen ChemBERTa + MLP
B4 DrugBAN-style bilinear attention on ChemBERTa tokens × ESM residues (encoders frozen)
Proposed: cross-attention fusion, encoders frozen

B2 = existing M2 (not retrained). W1 Gold-only, three grouped splits, Gold test.

B3/B4/Proposed share one frozen ChemBERTa snapshot (local_files_only) and one
token cache. Difference is only the interaction/fusion head.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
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
from torch.utils.data import DataLoader, TensorDataset

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pcypcat_bench_common import (  # noqa: E402
    SPLITS,
    class_weights,
    clean_protein_sequence,
    labels,
)

CHEMBERTA_REPO = "seyonec/ChemBERTa-zinc-base-v1"
ESM_REPO = "facebook/esm2_t33_650M_UR50D"
MOL_MAX = 128
PROT_MAX = 256
DECISION_THRESHOLD = 0.5
FIELDS = [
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
    "mcc_boot_mean",
    "mcc_boot_ci95_lo",
    "mcc_boot_ci95_hi",
]
PRED_FIELDS = [
    "model",
    "split",
    "evidence_scheme",
    "event_id",
    "y_true",
    "y_pred",
    "y_prob",
]


def force_offline() -> None:
    os.environ["HF_HUB_OFFLINE"] = "1"
    os.environ["TRANSFORMERS_OFFLINE"] = "1"
    os.environ["HF_HUB_DISABLE_TELEMETRY"] = "1"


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


def bootstrap_mcc(y_true: np.ndarray, y_pred: np.ndarray, n: int = 1000, seed: int = 42) -> tuple[float, float, float]:
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n):
        ix = rng.integers(0, len(y_true), len(y_true))
        yt, yp = y_true[ix], y_pred[ix]
        if len(set(yt.tolist())) < 2:
            continue
        vals.append(matthews_corrcoef(yt, yp))
    if not vals:
        return 0.0, 0.0, 0.0
    a = np.array(vals, dtype=np.float64)
    return float(np.quantile(a, 0.025)), float(np.mean(a)), float(np.quantile(a, 0.975))


def morgan_matrix(smiles: list[str], n_bits: int = 2048, radius: int = 2) -> np.ndarray:
    from rdkit.Chem import AllChem

    X = np.zeros((len(smiles), n_bits), dtype=np.float32)
    for i, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        bv = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
        X[i, list(bv.GetOnBits())] = 1.0
    return X


def gold_split(rows: list[dict], split: str) -> tuple[list[int], list[int]]:
    tr = [i for i, r in enumerate(rows) if r[split] == "train" and r["evidence_tier"] == "Gold"]
    te = [i for i, r in enumerate(rows) if r[split] == "test" and r["evidence_tier"] == "Gold"]
    return tr, te


class MLP(nn.Module):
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


def train_mlp(X: np.ndarray, y: np.ndarray, w: np.ndarray, device: torch.device, seed: int, epochs: int = 40) -> MLP:
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = MLP(X.shape[1]).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
    loss_fn = nn.BCEWithLogitsLoss(reduction="none")
    ds = TensorDataset(
        torch.tensor(X, dtype=torch.float32),
        torch.tensor(y, dtype=torch.float32),
        torch.tensor(w, dtype=torch.float32),
    )
    loader = DataLoader(ds, batch_size=min(64, len(ds)), shuffle=True)
    model.train()
    for _ in range(epochs):
        for xb, yb, wb in loader:
            xb, yb, wb = xb.to(device), yb.to(device), wb.to(device)
            opt.zero_grad()
            (loss_fn(model(xb), yb) * wb).mean().backward()
            opt.step()
    model.eval()
    return model


@torch.no_grad()
def pred_mlp_prob(model: MLP, X: np.ndarray, device: torch.device) -> np.ndarray:
    out = model(torch.tensor(X, dtype=torch.float32, device=device))
    return out.sigmoid().cpu().numpy().astype(np.float64)


def load_local_encoder(path: Path, device: torch.device):
    from transformers import AutoModel, AutoTokenizer

    if not path.is_dir():
        raise SystemExit(f"missing local encoder directory: {path}")
    tok = AutoTokenizer.from_pretrained(str(path), local_files_only=True)
    model = AutoModel.from_pretrained(str(path), local_files_only=True).to(device).eval()
    for p in model.parameters():
        p.requires_grad = False
    return tok, model


def embed_chemberta(
    smiles: list[str],
    device: torch.device,
    cache: Path,
    chemberta_dir: Path,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """One frozen encode pass for B3 (CLS) and B4/Proposed (tokens)."""
    cache.parent.mkdir(parents=True, exist_ok=True)
    if cache.is_file():
        blob = np.load(cache)
        cls = blob["cls"].astype(np.float32)
        tokens = blob["tokens"].astype(np.float32)
        mask = blob["mask"].astype(np.float32)
        if len(cls) == len(smiles):
            print("loaded shared ChemBERTa cache", cache, cls.shape, tokens.shape, flush=True)
            return cls, tokens, mask
    tok, model = load_local_encoder(chemberta_dir, device)
    cls = np.zeros((len(smiles), model.config.hidden_size), dtype=np.float32)
    tokens = np.zeros((len(smiles), MOL_MAX, model.config.hidden_size), dtype=np.float32)
    mask = np.zeros((len(smiles), MOL_MAX), dtype=np.float32)
    with torch.no_grad():
        for i, smi in enumerate(smiles):
            batch = tok(smi, return_tensors="pt", truncation=True, max_length=MOL_MAX, padding=False)
            batch = {k: v.to(device) for k, v in batch.items()}
            h = model(**batch).last_hidden_state[0].cpu().numpy().astype(np.float32)
            m = batch["attention_mask"][0].cpu().numpy().astype(np.float32)
            n = min(h.shape[0], MOL_MAX)
            cls[i] = h[0]
            tokens[i, :n] = h[:n]
            mask[i, :n] = m[:n]
            if (i + 1) % 200 == 0:
                print(f"  ChemBERTa {i+1}/{len(smiles)}", flush=True)
    np.savez_compressed(cache, cls=cls, tokens=tokens, mask=mask)
    print("wrote", cache, cls.shape, flush=True)
    return cls, tokens, mask


def embed_esm_residues(
    seqs_unique: dict[str, str],
    device: torch.device,
    cache: Path,
    esm_dir: Path,
) -> dict[str, np.ndarray]:
    if cache.is_file():
        blob = np.load(cache, allow_pickle=True)
        out = {k: blob[k] for k in blob.files}
        if set(seqs_unique) <= set(out):
            print("loaded ESM residue cache", cache, flush=True)
            return out
    print("encoding ESM residues from", esm_dir, flush=True)
    tok, model = load_local_encoder(esm_dir, device)
    out: dict[str, np.ndarray] = {}
    items = list(seqs_unique.items())
    with torch.no_grad():
        for i, (key, seq) in enumerate(items):
            batch = tok(seq, return_tensors="pt", truncation=True, max_length=PROT_MAX + 2)
            batch = {k: v.to(device) for k, v in batch.items()}
            h = model(**batch).last_hidden_state[0]
            m = batch["attention_mask"][0].bool()
            if int(m.sum()) >= 3:
                vec = h[1:-1][m[1:-1]].cpu().float().numpy()
            else:
                vec = h[m].cpu().float().numpy()
            out[key] = vec.astype(np.float32)
            if (i + 1) % 25 == 0 or i + 1 == len(items):
                print(f"  ESM residues {i+1}/{len(items)}", flush=True)
    np.savez_compressed(cache, **out)
    print("wrote", cache, flush=True)
    return out


def pad_tokens(seq_list: list[np.ndarray] | list[torch.Tensor], max_len: int) -> tuple[torch.Tensor, torch.Tensor]:
    tensors = [t if isinstance(t, torch.Tensor) else torch.tensor(t) for t in seq_list]
    d = tensors[0].shape[-1]
    x = torch.zeros(len(tensors), max_len, d)
    m = torch.zeros(len(tensors), max_len)
    for i, t in enumerate(tensors):
        n = min(t.shape[0], max_len)
        x[i, :n] = t[:n]
        m[i, :n] = 1.0
    return x, m


class BilinearBAN(nn.Module):
    """DrugBAN-style bilinear interaction on local tokens (encoders frozen)."""

    def __init__(self, mol_dim: int, prot_dim: int, hidden: int = 128, dropout: float = 0.2):
        super().__init__()
        self.mol_proj = nn.Linear(mol_dim, hidden)
        self.prot_proj = nn.Linear(prot_dim, hidden)
        self.W = nn.Parameter(torch.randn(hidden, hidden) * 0.02)
        self.cls = nn.Sequential(
            nn.Linear(hidden * 3, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )

    def forward(self, mol: torch.Tensor, mol_m: torch.Tensor, prot: torch.Tensor, prot_m: torch.Tensor) -> torch.Tensor:
        m = torch.relu(self.mol_proj(mol))
        p = torch.relu(self.prot_proj(prot))
        scores = torch.einsum("bld,de,bfe->blf", m, self.W, p)
        scores = scores.masked_fill(mol_m.unsqueeze(-1) == 0, -1e4)
        scores = scores.masked_fill(prot_m.unsqueeze(1) == 0, -1e4)
        att_p = torch.softmax(scores, dim=-1)
        att_m = torch.softmax(scores, dim=-2)
        m_ctx = torch.einsum("blf,bfe->ble", att_p, p)
        p_ctx = torch.einsum("blf,bld->bfd", att_m, m)
        m_pool = (m_ctx * mol_m.unsqueeze(-1)).sum(1) / mol_m.sum(1, keepdim=True).clamp_min(1.0)
        p_pool = (p_ctx * prot_m.unsqueeze(-1)).sum(1) / prot_m.sum(1, keepdim=True).clamp_min(1.0)
        inter = m_pool * p_pool
        z = torch.cat([m_pool, p_pool, inter], dim=-1)
        return self.cls(z).squeeze(-1)


class CrossAttnFusion(nn.Module):
    def __init__(self, mol_dim: int, prot_dim: int, hidden: int = 128, heads: int = 4, dropout: float = 0.2):
        super().__init__()
        self.mol_proj = nn.Linear(mol_dim, hidden)
        self.prot_proj = nn.Linear(prot_dim, hidden)
        self.attn = nn.MultiheadAttention(hidden, heads, dropout=dropout, batch_first=True)
        self.cls = nn.Sequential(
            nn.Linear(hidden * 2, hidden),
            nn.ReLU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, 1),
        )

    def forward(self, mol: torch.Tensor, mol_m: torch.Tensor, prot: torch.Tensor, prot_m: torch.Tensor) -> torch.Tensor:
        m = torch.relu(self.mol_proj(mol))
        p = torch.relu(self.prot_proj(prot))
        key_pad = prot_m == 0
        ctx, _ = self.attn(m, p, p, key_padding_mask=key_pad)
        m_pool = (ctx * mol_m.unsqueeze(-1)).sum(1) / mol_m.sum(1, keepdim=True).clamp_min(1.0)
        p_pool = (p * prot_m.unsqueeze(-1)).sum(1) / prot_m.sum(1, keepdim=True).clamp_min(1.0)
        return self.cls(torch.cat([m_pool, p_pool], dim=-1)).squeeze(-1)


def train_seq_model(
    model: nn.Module,
    mol: torch.Tensor,
    mol_m: torch.Tensor,
    prot: torch.Tensor,
    prot_m: torch.Tensor,
    y: np.ndarray,
    w: np.ndarray,
    train_idx: list[int],
    device: torch.device,
    seed: int,
    epochs: int,
) -> nn.Module:
    torch.manual_seed(seed)
    random.seed(seed)
    model = model.to(device)
    opt = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-4)
    loss_fn = nn.BCEWithLogitsLoss(reduction="none")
    n = len(train_idx)
    model.train()
    for _ in range(epochs):
        order = train_idx[:]
        random.shuffle(order)
        for start in range(0, n, 16):
            batch = order[start : start + 16]
            opt.zero_grad()
            logit = model(
                mol[batch].to(device),
                mol_m[batch].to(device),
                prot[batch].to(device),
                prot_m[batch].to(device),
            )
            yt = torch.tensor(y[batch], dtype=torch.float32, device=device)
            wt = torch.tensor(w[batch], dtype=torch.float32, device=device)
            (loss_fn(logit, yt) * wt).mean().backward()
            opt.step()
    model.eval()
    return model


@torch.no_grad()
def pred_seq_prob(model, mol, mol_m, prot, prot_m, idx, device) -> np.ndarray:
    out = []
    for start in range(0, len(idx), 16):
        batch = idx[start : start + 16]
        logit = model(
            mol[batch].to(device),
            mol_m[batch].to(device),
            prot[batch].to(device),
            prot_m[batch].to(device),
        )
        out.append(logit.sigmoid().cpu().numpy().astype(np.float64))
    return np.concatenate(out)


def record(name, split, y_te, pred, n_train) -> dict:
    m = metrics(y_te, pred)
    lo, mean, hi = bootstrap_mcc(y_te, pred)
    rec = {
        "model": name,
        "split": split,
        "evidence_scheme": "W1",
        "n_train": n_train,
        "n_test_gold": len(y_te),
        **m,
        "mcc_boot_mean": mean,
        "mcc_boot_ci95_lo": lo,
        "mcc_boot_ci95_hi": hi,
    }
    print(
        f"{name} {split} MCC={m['mcc']:.3f} [{lo:.3f},{hi:.3f}] "
        f"BAcc={m['balanced_accuracy']:.3f} minF1={m['minority_f1']:.3f}",
        flush=True,
    )
    return rec


def pred_rows(name: str, split: str, rows: list[dict], te: list[int], y_te: np.ndarray, prob: np.ndarray) -> list[dict]:
    pred = (prob >= DECISION_THRESHOLD).astype(np.int64)
    out = []
    for j, i in enumerate(te):
        out.append(
            {
                "model": name,
                "split": split,
                "evidence_scheme": "W1",
                "event_id": rows[i]["event_id"],
                "y_true": int(y_te[j]),
                "y_pred": int(pred[j]),
                "y_prob": float(prob[j]),
            }
        )
    return out


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("wrote", path, flush=True)


def load_metrics_tsv(path: Path) -> list[dict]:
    return list(csv.DictReader(path.open(encoding="utf-8")))


def run_b1(rows: list[dict], y: np.ndarray, smiles: list[str], seed: int, outdir: Path) -> tuple[list[dict], list[dict]]:
    from xgboost import XGBClassifier

    print("== B1 Morgan + XGBoost", flush=True)
    X_morgan = morgan_matrix(smiles)
    out_rows: list[dict] = []
    preds: list[dict] = []
    for split in SPLITS:
        tr, te = gold_split(rows, split)
        y_tr, y_te = y[tr], y[te]
        cw = class_weights(y_tr, np.ones(len(y_tr)))
        n_pos = max(int((y_tr == 1).sum()), 1)
        n_neg = max(int((y_tr == 0).sum()), 1)
        clf = XGBClassifier(
            n_estimators=400,
            max_depth=6,
            learning_rate=0.05,
            subsample=0.8,
            colsample_bytree=0.8,
            n_jobs=8,
            random_state=seed,
            tree_method="hist",
            scale_pos_weight=n_neg / n_pos,
        )
        clf.fit(X_morgan[tr], y_tr, sample_weight=cw)
        pred = clf.predict(X_morgan[te]).astype(np.int64)
        if hasattr(clf, "predict_proba"):
            prob = clf.predict_proba(X_morgan[te])[:, 1].astype(np.float64)
        else:
            prob = pred.astype(np.float64)
        out_rows.append(record("B1_morgan_xgboost", split, y_te, pred, len(tr)))
        preds.extend(pred_rows("B1_morgan_xgboost", split, rows, te, y_te, prob))
    write_tsv(outdir / "b1_morgan_xgboost_w1.tsv", FIELDS, out_rows)
    write_tsv(outdir / "b1_morgan_xgboost_w1_predictions.tsv", PRED_FIELDS, preds)
    return out_rows, preds


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", type=Path, required=True)
    ap.add_argument("--esm-mean", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--chemberta-dir", type=Path, default=None)
    ap.add_argument("--esm-dir", type=Path, default=None)
    ap.add_argument("--models", default="B3,B4,Proposed", help="comma list: B1,B3,B4,Proposed")
    ap.add_argument("--merge-b1", type=Path, default=None, help="existing B1 metrics TSV to include in next_stage_w1.tsv")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--mlp-epochs", type=int, default=40)
    ap.add_argument("--inter-epochs", type=int, default=40)
    args = ap.parse_args()
    wanted = [m.strip() for m in args.models.split(",") if m.strip()]
    need_cuda = any(m in wanted for m in ("B3", "B4", "Proposed"))
    if need_cuda and not torch.cuda.is_available():
        raise SystemExit("CUDA required on 192.168.18.156 for B3/B4/Proposed")
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    args.outdir.mkdir(parents=True, exist_ok=True)
    if need_cuda:
        force_offline()

    rows = list(csv.DictReader(args.bench.open(encoding="utf-8")))
    for r in rows:
        r["clean_seq"] = clean_protein_sequence(r["protein_sequence"])
        r["embed_key"] = hashlib.sha256(r["clean_seq"].encode()).hexdigest()[:16]
    y = labels(rows)
    smiles = [r["substrate_smiles"] for r in rows]
    print("n", len(rows), "models", wanted, "device", device, flush=True)

    out_rows: list[dict] = []
    all_preds: list[dict] = []

    if args.merge_b1 and args.merge_b1.is_file():
        merged = load_metrics_tsv(args.merge_b1)
        out_rows.extend(merged)
        print("merged B1 metrics from", args.merge_b1, "n", len(merged), flush=True)
        b1_pred = args.merge_b1.with_name("b1_morgan_xgboost_w1_predictions.tsv")
        if b1_pred.is_file():
            all_preds.extend(list(csv.DictReader(b1_pred.open(encoding="utf-8"))))

    if "B1" in wanted:
        b1_rows, b1_preds = run_b1(rows, y, smiles, args.seed, args.outdir)
        out_rows.extend(b1_rows)
        all_preds.extend(b1_preds)

    chemberta_dir = args.chemberta_dir
    esm_dir = args.esm_dir
    if any(m in wanted for m in ("B3", "B4", "Proposed")):
        if chemberta_dir is None:
            raise SystemExit("--chemberta-dir is required for B3/B4/Proposed")
        cache_root = args.outdir.parent / "cache"
        cache_root.mkdir(parents=True, exist_ok=True)
        token_cache = cache_root / "chemberta_shared_tokens.npz"
        print("== shared frozen ChemBERTa encode (B3/B4/Proposed)", chemberta_dir, flush=True)
        X_chem, mol_tokens, mol_mask = embed_chemberta(smiles, device, token_cache, chemberta_dir)
        mol_pad = torch.tensor(mol_tokens)
        mol_m = torch.tensor(mol_mask)

        if "B3" in wanted:
            print("== B3 ChemBERTa + MLP", flush=True)
            b3_rows: list[dict] = []
            b3_preds: list[dict] = []
            for split in SPLITS:
                tr, te = gold_split(rows, split)
                y_tr, y_te = y[tr], y[te]
                cw = class_weights(y_tr, np.ones(len(y_tr)))
                model = train_mlp(X_chem[tr], y_tr, cw, device, args.seed, args.mlp_epochs)
                prob = pred_mlp_prob(model, X_chem[te], device)
                pred = (prob >= DECISION_THRESHOLD).astype(np.int64)
                rec = record("B3_chemberta_mlp", split, y_te, pred, len(tr))
                b3_rows.append(rec)
                out_rows.append(rec)
                b3_preds.extend(pred_rows("B3_chemberta_mlp", split, rows, te, y_te, prob))
            write_tsv(args.outdir / "b3_chemberta_mlp_w1.tsv", FIELDS, b3_rows)
            write_tsv(args.outdir / "b3_chemberta_mlp_w1_predictions.tsv", PRED_FIELDS, b3_preds)
            all_preds.extend(b3_preds)

        if any(m in wanted for m in ("B4", "Proposed")):
            if esm_dir is None:
                raise SystemExit("--esm-dir is required for B4/Proposed residue features")
            print("== ESM residues for B4/Proposed", flush=True)
            uniq = {r["embed_key"]: r["clean_seq"] for r in rows}
            res_cache = cache_root / "esm2_t33_residues256.npz"
            res_map = embed_esm_residues(uniq, device, res_cache, esm_dir)
            prot_list = [res_map[r["embed_key"]] for r in rows]
            prot_pad, prot_m = pad_tokens(prot_list, PROT_MAX)
            mol_dim = mol_pad.shape[-1]
            prot_dim = prot_pad.shape[-1]

            if "B4" in wanted:
                print("== B4 DrugBAN-style bilinear (frozen encoders)", flush=True)
                b4_rows: list[dict] = []
                b4_preds: list[dict] = []
                for split in SPLITS:
                    tr, te = gold_split(rows, split)
                    y_tr, y_te = y[tr], y[te]
                    cw_vec = np.zeros(len(rows), dtype=np.float64)
                    cw = class_weights(y_tr, np.ones(len(y_tr)))
                    for k, i in enumerate(tr):
                        cw_vec[i] = cw[k]
                    model = BilinearBAN(mol_dim, prot_dim)
                    model = train_seq_model(
                        model, mol_pad, mol_m, prot_pad, prot_m, y, cw_vec, tr, device, args.seed, args.inter_epochs
                    )
                    prob = pred_seq_prob(model, mol_pad, mol_m, prot_pad, prot_m, te, device)
                    pred = (prob >= DECISION_THRESHOLD).astype(np.int64)
                    rec = record("B4_drugban_style", split, y_te, pred, len(tr))
                    b4_rows.append(rec)
                    out_rows.append(rec)
                    b4_preds.extend(pred_rows("B4_drugban_style", split, rows, te, y_te, prob))
                write_tsv(args.outdir / "b4_drugban_style_w1.tsv", FIELDS, b4_rows)
                write_tsv(args.outdir / "b4_drugban_style_w1_predictions.tsv", PRED_FIELDS, b4_preds)
                all_preds.extend(b4_preds)

            if "Proposed" in wanted:
                print("== Proposed cross-attention (frozen encoders)", flush=True)
                pr_rows: list[dict] = []
                pr_preds: list[dict] = []
                for split in SPLITS:
                    tr, te = gold_split(rows, split)
                    y_tr, y_te = y[tr], y[te]
                    cw_vec = np.zeros(len(rows), dtype=np.float64)
                    cw = class_weights(y_tr, np.ones(len(y_tr)))
                    for k, i in enumerate(tr):
                        cw_vec[i] = cw[k]
                    model = CrossAttnFusion(mol_dim, prot_dim)
                    model = train_seq_model(
                        model, mol_pad, mol_m, prot_pad, prot_m, y, cw_vec, tr, device, args.seed, args.inter_epochs
                    )
                    prob = pred_seq_prob(model, mol_pad, mol_m, prot_pad, prot_m, te, device)
                    pred = (prob >= DECISION_THRESHOLD).astype(np.int64)
                    rec = record("Proposed_crossattn", split, y_te, pred, len(tr))
                    pr_rows.append(rec)
                    out_rows.append(rec)
                    pr_preds.extend(pred_rows("Proposed_crossattn", split, rows, te, y_te, prob))
                write_tsv(args.outdir / "proposed_crossattn_w1.tsv", FIELDS, pr_rows)
                write_tsv(args.outdir / "proposed_crossattn_w1_predictions.tsv", PRED_FIELDS, pr_preds)
                all_preds.extend(pr_preds)

    if out_rows:
        write_tsv(args.outdir / "next_stage_w1.tsv", FIELDS, out_rows)
    if all_preds:
        write_tsv(args.outdir / "next_stage_w1_predictions.tsv", PRED_FIELDS, all_preds)

    chem_rev = None
    if chemberta_dir is not None:
        rev_file = chemberta_dir.parent / "ChemBERTa-zinc-base-v1.revision.json"
        if rev_file.is_file():
            chem_rev = json.loads(rev_file.read_text(encoding="utf-8"))
    (args.outdir / "next_stage_w1.meta.json").write_text(
        json.dumps(
            {
                "B2": "reuse M2_esm2_mlp W1, not retrained",
                "B3_encoder": CHEMBERTA_REPO,
                "chemberta_dir": str(chemberta_dir) if chemberta_dir else None,
                "chemberta_revision": chem_rev,
                "esm_encoder": ESM_REPO,
                "esm_dir": str(esm_dir) if esm_dir else None,
                "shared_frozen_chemberta": True,
                "B4": "DrugBAN-style bilinear attention, ChemBERTa tokens x ESM residues, frozen encoders",
                "Proposed": "cross-attention, same frozen token streams as B3/B4",
                "protocol": "W1 Gold-only; Gold test; three grouped splits; no published DTI scores",
                "decision_threshold": DECISION_THRESHOLD,
                "seed": args.seed,
                "models_run": wanted,
                "offline": True,
                "local_files_only": True,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print("done", flush=True)


if __name__ == "__main__":
    main()
