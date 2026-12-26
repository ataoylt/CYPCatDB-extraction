#!/usr/bin/env python3
"""M2: frozen ESM-2 embeddings + MLP (enzyme sequence only).

Also writes sequence-neighbour leakage for each split, then a M0/M1/M2 comparison table.
Does not train GNN.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from collections import defaultdict
from difflib import SequenceMatcher
from pathlib import Path

import numpy as np
import torch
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
    SILVER_WEIGHTS,
    SPLITS,
    class_weights,
    clean_protein_sequence,
    evidence_weights,
    labels,
)

ESM_NAME = "facebook/esm2_t33_650M_UR50D"
MAX_LEN = 1022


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


def embed_unique(seqs: dict[str, str], cache_path: Path, device: torch.device) -> dict[str, np.ndarray]:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    if cache_path.is_file():
        blob = np.load(cache_path, allow_pickle=True)
        cached = {k: blob[k] for k in blob.files}
        if set(seqs) <= set(cached):
            print("loaded ESM cache", cache_path, "n", len(cached), flush=True)
            return cached

    from transformers import AutoModel, AutoTokenizer

    print("loading", ESM_NAME, "on", device, flush=True)
    tok = AutoTokenizer.from_pretrained(ESM_NAME)
    model = AutoModel.from_pretrained(ESM_NAME)
    model.eval()
    model.to(device)
    out: dict[str, np.ndarray] = {}
    items = list(seqs.items())
    with torch.no_grad():
        for i, (key, seq) in enumerate(items):
            batch = tok(
                seq,
                return_tensors="pt",
                truncation=True,
                max_length=MAX_LEN + 2,
            )
            batch = {k: v.to(device) for k, v in batch.items()}
            hidden = model(**batch).last_hidden_state[0]
            mask = batch["attention_mask"][0].bool()
            # exclude BOS/EOS
            if mask.sum() >= 3:
                vec = hidden[1:-1][mask[1:-1]].mean(0)
            else:
                vec = hidden[mask].mean(0)
            out[key] = vec.detach().cpu().float().numpy()
            if (i + 1) % 25 == 0 or i + 1 == len(items):
                print(f"embedded {i+1}/{len(items)}", flush=True)
    np.savez_compressed(cache_path, **out)
    print("wrote", cache_path, flush=True)
    return out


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


def train_mlp(
    X: np.ndarray,
    y: np.ndarray,
    w: np.ndarray,
    seed: int,
    epochs: int,
    lr: float,
    device: torch.device,
) -> MLP:
    torch.manual_seed(seed)
    np.random.seed(seed)
    dim = X.shape[1]
    model = MLP(dim).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=lr, weight_decay=1e-4)
    xt = torch.tensor(X, dtype=torch.float32)
    yt = torch.tensor(y, dtype=torch.float32)
    wt = torch.tensor(w, dtype=torch.float32)
    ds = TensorDataset(xt, yt, wt)
    loader = DataLoader(ds, batch_size=min(64, len(ds)), shuffle=True)
    loss_fn = nn.BCEWithLogitsLoss(reduction="none")
    model.train()
    for _ in range(epochs):
        for xb, yb, wb in loader:
            xb, yb, wb = xb.to(device), yb.to(device), wb.to(device)
            opt.zero_grad()
            logit = model(xb)
            loss = (loss_fn(logit, yb) * wb).mean()
            loss.backward()
            opt.step()
    model.eval()
    return model


def predict(model: MLP, X: np.ndarray, device: torch.device) -> np.ndarray:
    with torch.no_grad():
        logit = model(torch.tensor(X, dtype=torch.float32, device=device))
        return (logit.sigmoid() >= 0.5).cpu().numpy().astype(np.int64)


def _jaccard(a: str, b: str, k: int = 3) -> float:
    if len(a) < k or len(b) < k:
        return 1.0 if a == b else 0.0
    sa = {a[i : i + k] for i in range(len(a) - k + 1)}
    sb = {b[i : i + k] for i in range(len(b) - k + 1)}
    inter = len(sa & sb)
    union = len(sa | sb)
    return inter / union if union else 0.0


def max_similarity(query: str, refs: list[str], top_k: int = 30) -> float:
    if not refs:
        return 0.0
    if query in set(refs):
        return 1.0
    ranked = sorted(refs, key=lambda ref: _jaccard(query, ref), reverse=True)[:top_k]
    best = 0.0
    for ref in ranked:
        r = SequenceMatcher(None, query, ref).ratio()
        if r > best:
            best = r
    return best


def leakage_table(rows: list[dict[str, str]], out_path: Path) -> None:
    fields = [
        "split",
        "n_test_events",
        "n_test_sequences",
        "n_train_sequences",
        "n_test_seq_also_in_train",
        "n_test_seq_not_in_train_sim90",
        "n_test_seq_maxsim_ge_90",
        "n_test_seq_maxsim_ge_70",
        "median_max_similarity",
        "n_test_events_family_seen_in_train",
        "n_test_events_family_unseen",
        "similarity_method",
    ]
    recs = []
    for split in SPLITS:
        train = [r for r in rows if r[split] == "train"]
        test = [r for r in rows if r[split] == "test"]
        train_seq = sorted({r["clean_seq"] for r in train})
        test_seq = sorted({r["clean_seq"] for r in test})
        train_set = set(train_seq)
        train_fam = {r["cyp_family"] for r in train}
        maxsim = [max_similarity(s, train_seq) for s in test_seq]
        also = sum(s in train_set for s in test_seq)
        recs.append(
            {
                "split": split,
                "n_test_events": len(test),
                "n_test_sequences": len(test_seq),
                "n_train_sequences": len(train_seq),
                "n_test_seq_also_in_train": also,
                "n_test_seq_not_in_train_sim90": sum(s not in train_set and v >= 0.9 for s, v in zip(test_seq, maxsim)),
                "n_test_seq_maxsim_ge_90": sum(v >= 0.9 for v in maxsim),
                "n_test_seq_maxsim_ge_70": sum(v >= 0.7 for v in maxsim),
                "median_max_similarity": f"{float(np.median(maxsim)):.4f}" if maxsim else "",
                "n_test_events_family_seen_in_train": sum(r["cyp_family"] in train_fam for r in test),
                "n_test_events_family_unseen": sum(r["cyp_family"] not in train_fam for r in test),
                "similarity_method": "exact_match; else top-30 3mer-Jaccard then difflib.SequenceMatcher.ratio (not MSA percent identity)",
            }
        )
        # per-test-sequence detail
    detail_path = out_path.with_name("sequence_identity_leakage_detail.tsv")
    with detail_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "split",
                "sequence_hash",
                "cyp_family",
                "n_test_events",
                "exact_in_train",
                "family_seen_in_train",
                "max_similarity_to_train",
            ],
            delimiter="\t",
        )
        w.writeheader()
        for split in SPLITS:
            train = [r for r in rows if r[split] == "train"]
            test = [r for r in rows if r[split] == "test"]
            train_seq = sorted({r["clean_seq"] for r in train})
            train_set = set(train_seq)
            train_fam = {r["cyp_family"] for r in train}
            by_seq: dict[str, list] = defaultdict(list)
            for r in test:
                by_seq[r["clean_seq"]].append(r)
            for seq, evs in by_seq.items():
                w.writerow(
                    {
                        "split": split,
                        "sequence_hash": hashlib.sha256(seq.encode()).hexdigest()[:12],
                        "cyp_family": evs[0]["cyp_family"],
                        "n_test_events": len(evs),
                        "exact_in_train": "Y" if seq in train_set else "N",
                        "family_seen_in_train": "Y" if evs[0]["cyp_family"] in train_fam else "N",
                        "max_similarity_to_train": f"{max_similarity(seq, train_seq):.4f}",
                    }
                )
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in recs:
            w.writerow(r)
    print("wrote", out_path)
    print("wrote", detail_path)
    for r in recs:
        print(
            f"{r['split']}: test_seq={r['n_test_sequences']} exact_in_train={r['n_test_seq_also_in_train']} "
            f">=90%={r['n_test_seq_maxsim_ge_90']} family_unseen_events={r['n_test_events_family_unseen']}"
        )


def write_compare(m1_path: Path, m2_rows: list[dict], out_path: Path) -> None:
    m1 = list(csv.DictReader(m1_path.open(encoding="utf-8"), delimiter="\t"))
    # keep M0 + M1 W1/W3 and M2 W1/W3 as headline; full M2 lives in m2 tsv
    keep = []
    for r in m1:
        if r["model"].startswith("M0") or r.get("evidence_scheme") in {"W1", "W3"}:
            keep.append(
                {
                    "model": r["model"],
                    "input": "none" if r["model"].startswith("M0") else "substrate_morgan",
                    "split": r["split"],
                    "evidence_scheme": r.get("evidence_scheme", ""),
                    "mcc": r["mcc"],
                    "balanced_accuracy": r["balanced_accuracy"],
                    "macro_f1": r["macro_f1"],
                    "minority_f1": r["minority_f1"],
                }
            )
    for r in m2_rows:
        if r["evidence_scheme"] in {"W1", "W3"}:
            keep.append(
                {
                    "model": r["model"],
                    "input": "cyp_sequence_esm2",
                    "split": r["split"],
                    "evidence_scheme": r["evidence_scheme"],
                    "mcc": f"{r['mcc']:.6f}",
                    "balanced_accuracy": f"{r['balanced_accuracy']:.6f}",
                    "macro_f1": f"{r['macro_f1']:.6f}",
                    "minority_f1": f"{r['minority_f1']:.6f}",
                }
            )
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["model", "input", "split", "evidence_scheme", "mcc", "balanced_accuracy", "macro_f1", "minority_f1"],
            delimiter="\t",
        )
        w.writeheader()
        for r in keep:
            w.writerow(r)
    print("wrote", out_path)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", type=Path, default=REPO / "output/pcypcat_bench_v1.0/PCYPCat-Bench_v1.0.csv")
    ap.add_argument("--outdir", type=Path, default=REPO / "output/pcypcat_bench_v1.0")
    ap.add_argument("--epochs", type=int, default=25)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--skip-embed", action="store_true")
    args = ap.parse_args()

    rows = list(csv.DictReader(args.bench.open(encoding="utf-8")))
    for r in rows:
        r["clean_seq"] = clean_protein_sequence(r["protein_sequence"])
        r["embed_key"] = hashlib.sha256(r["clean_seq"].encode()).hexdigest()[:16]
    n_empty = sum(len(r["clean_seq"]) < 50 for r in rows)
    print("rows", len(rows), "unique clean seq", len({r["clean_seq"] for r in rows}), "clean<50", n_empty, flush=True)

    device = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
    seqs = {r["embed_key"]: r["clean_seq"] for r in rows if len(r["clean_seq"]) >= 50}
    cache = args.outdir / "cache" / "esm2_t33_650M_mean.npz"
    emb = embed_unique(seqs, cache, device)
    dim = next(iter(emb.values())).shape[0]
    print("embedding dim", dim, flush=True)

    X_all = np.stack([emb[r["embed_key"]] for r in rows])
    idx = {r["event_id"]: i for i, r in enumerate(rows)}

    out_rows = []
    result_path = args.outdir / "results" / "m2_esm_mlp.tsv"
    result_path.parent.mkdir(parents=True, exist_ok=True)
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
        "esm_model",
        "embed_dim",
    ]
    for split in SPLITS:
        train = [r for r in rows if r[split] == "train"]
        test = [r for r in rows if r[split] == "test" and r["evidence_tier"] == "Gold"]
        y_test = labels(test)
        X_test = X_all[[idx[r["event_id"]] for r in test]]
        for scheme, silver_w in SILVER_WEIGHTS:
            use = [r for r in train if r["evidence_tier"] == "Gold"] if silver_w == 0.0 else train
            y_train = labels(use)
            X_train = X_all[[idx[r["event_id"]] for r in use]]
            sw = evidence_weights(use, silver_w)
            cw = class_weights(y_train, sw)
            model = train_mlp(X_train, y_train, sw * cw, args.seed, args.epochs, 1e-3, device)
            pred = predict(model, X_test, device)
            m = metrics(y_test, pred)
            rec = {
                "model": "M2_esm2_mlp",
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
                "esm_model": ESM_NAME,
                "embed_dim": dim,
            }
            out_rows.append(rec)
            print(
                f"M2 {split} {scheme} MCC={m['mcc']:.3f} BAcc={m['balanced_accuracy']:.3f} "
                f"macroF1={m['macro_f1']:.3f} minF1={m['minority_f1']:.3f}",
                flush=True,
            )

    with result_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)
    print("wrote", result_path)

    leak_path = args.outdir / "results" / "sequence_identity_leakage.tsv"
    leakage_table(rows, leak_path)
    write_compare(
        args.outdir / "results" / "m1_morgan_rf.tsv",
        out_rows,
        args.outdir / "results" / "m0_m1_m2_compare.tsv",
    )
    (args.outdir / "results" / "m2_meta.json").write_text(
        json.dumps(
            {
                "esm_model": ESM_NAME,
                "sequence_cleaning": "strip VALUE prefix and LENGTH/MOLWEIGHT spreadsheet tail",
                "task": "oxygenation_preference_recognition",
                "input": "CYP sequence only",
                "not_a_task": ["CYP family classification"],
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
