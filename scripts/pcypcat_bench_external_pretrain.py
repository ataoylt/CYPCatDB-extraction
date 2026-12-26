#!/usr/bin/env python3
"""External P450 reaction pretraining for B3 / B4 / Proposed only.

Protocol (per split, independent checkpoints):
  P450Rdb split-specific plant train
  → pretrain classification/interaction head (encoders frozen)
  → PCYPCat Gold train fine-tune (W1)
  → frozen Gold test

Does not train B1/M2/M3/M4. Does not rewrite next_stage_w1.tsv or Fig. 6.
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
from torch import nn
from torch.utils.data import DataLoader, TensorDataset

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pcypcat_bench_common import class_weights, clean_protein_sequence, labels  # noqa: E402
from pcypcat_bench_next_stage import (  # noqa: E402
    BilinearBAN,
    CrossAttnFusion,
    DECISION_THRESHOLD,
    FIELDS,
    MLP,
    PRED_FIELDS,
    SPLITS,
    bootstrap_mcc,
    embed_chemberta,
    embed_esm_residues,
    force_offline,
    gold_split,
    metrics,
    pad_tokens,
    pred_mlp_prob,
    pred_rows,
    pred_seq_prob,
    PROT_MAX,
    record,
    write_tsv,
)

SPLIT_TO_MANIFEST = {
    "split_paper": "paper",
    "split_scaffold": "scaffold",
    "split_enzyme_family": "family",
}


def load_tsv(path: Path) -> list[dict[str, str]]:
    return list(csv.DictReader(path.open(encoding="utf-8"), delimiter="\t"))


def ext_y(rows: list[dict[str, str]]) -> np.ndarray:
    return np.array([1 if r["external_oxygenation_label"] == "oxygenation" else 0 for r in rows], dtype=np.int64)


def continue_mlp(
    model: MLP,
    X: np.ndarray,
    y: np.ndarray,
    w: np.ndarray,
    device: torch.device,
    seed: int,
    epochs: int,
) -> MLP:
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = model.to(device)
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


def save_ckpt(path: Path, model: nn.Module, extra: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    torch.save({"state_dict": model.state_dict(), **extra}, path)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", type=Path, required=True)
    ap.add_argument("--ext-dir", type=Path, required=True, help="directory with p450rdb_plant_*_train.tsv")
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--chemberta-dir", type=Path, required=True)
    ap.add_argument("--esm-dir", type=Path, required=True)
    ap.add_argument("--models", default="B3,B4,Proposed")
    ap.add_argument(
        "--splits",
        default="split_scaffold,split_enzyme_family,split_paper",
        help="comma list of split_* columns to run",
    )
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--pretrain-epochs", type=int, default=40)
    ap.add_argument("--finetune-epochs", type=int, default=40)
    args = ap.parse_args()
    wanted = [m.strip() for m in args.models.split(",") if m.strip()]
    wanted_splits = [s.strip() for s in args.splits.split(",") if s.strip()]
    if not torch.cuda.is_available():
        raise SystemExit("CUDA required for B3/B4/Proposed external pretrain")
    force_offline()
    device = torch.device("cuda")
    args.outdir.mkdir(parents=True, exist_ok=True)
    ckpt_dir = args.outdir / "checkpoints"

    bench = list(csv.DictReader(args.bench.open(encoding="utf-8")))
    for r in bench:
        r["clean_seq"] = clean_protein_sequence(r["protein_sequence"])
        r["embed_key"] = hashlib.sha256(r["clean_seq"].encode()).hexdigest()[:16]
    y_bench = labels(bench)
    smiles_bench = [r["substrate_smiles"] for r in bench]

    ext_by_split: dict[str, list[dict[str, str]]] = {}
    for split, tag in SPLIT_TO_MANIFEST.items():
        path = args.ext_dir / f"p450rdb_plant_{tag}_train.tsv"
        rows = load_tsv(path)
        for r in rows:
            r["clean_seq"] = clean_protein_sequence(r["protein_sequence"])
            r["embed_key"] = hashlib.sha256(r["clean_seq"].encode()).hexdigest()[:16]
        ext_by_split[split] = rows
        print(f"loaded {path.name} n={len(rows)}", flush=True)

    cache_root = args.outdir / "cache"
    cache_root.mkdir(parents=True, exist_ok=True)

    ext_smiles_all = []
    seen_smi = set()
    for split in SPLITS:
        for r in ext_by_split[split]:
            smi = r["substrate_smiles"]
            if smi not in seen_smi:
                seen_smi.add(smi)
                ext_smiles_all.append(smi)
    smiles_union = smiles_bench + ext_smiles_all
    print("== frozen ChemBERTa encode union", len(smiles_bench), "bench +", len(ext_smiles_all), "ext unique", flush=True)
    X_all, tok_all, mask_all = embed_chemberta(
        smiles_union, device, cache_root / "chemberta_bench_plus_p450rdb.npz", args.chemberta_dir
    )
    torch.cuda.empty_cache()
    X_bench = X_all[: len(bench)]
    mol_bench = torch.tensor(tok_all[: len(bench)])
    mol_m_bench = torch.tensor(mask_all[: len(bench)])
    smi_to_idx = {s: i for i, s in enumerate(smiles_union)}

    need_esm = any(m in wanted for m in ("B4", "Proposed"))
    res_map: dict[str, np.ndarray] = {}
    if need_esm:
        uniq = {r["embed_key"]: r["clean_seq"] for r in bench}
        for split in SPLITS:
            for r in ext_by_split[split]:
                uniq[r["embed_key"]] = r["clean_seq"]
        print("== frozen ESM residues unique sequences", len(uniq), flush=True)
        res_map = embed_esm_residues(uniq, device, cache_root / "esm2_t33_residues256_bench_plus_p450rdb.npz", args.esm_dir)
        torch.cuda.empty_cache()
        prot_list = [res_map[r["embed_key"]] for r in bench]
        prot_bench, prot_m_bench = pad_tokens(prot_list, PROT_MAX)
        mol_dim = mol_bench.shape[-1]
        prot_dim = prot_bench.shape[-1]
    else:
        mol_dim = prot_dim = 0
        prot_bench = prot_m_bench = None

    extra_fields = FIELDS + ["n_external_pretrain", "n_gold_finetune", "phase"]
    out_rows: list[dict] = []
    all_preds: list[dict] = []

    def pack_rec(name: str, split: str, y_te: np.ndarray, pred: np.ndarray, n_ext: int, n_gold: int) -> dict:
        rec = record(name, split, y_te, pred, n_gold)
        rec["n_external_pretrain"] = n_ext
        rec["n_gold_finetune"] = n_gold
        rec["n_train"] = n_gold
        rec["phase"] = "p450rdb_pretrain_then_gold_finetune"
        rec["evidence_scheme"] = "W1_after_P450Rdb_v2"
        return rec

    for split in wanted_splits:
        ext_rows = ext_by_split[split]
        y_ext = ext_y(ext_rows)
        n_ext = len(ext_rows)
        tr, te = gold_split(bench, split)
        y_tr, y_te = y_bench[tr], y_bench[te]
        print(f"\n==== {split} external={n_ext} gold_train={len(tr)} gold_test={len(te)} ====", flush=True)

        if "B3" in wanted:
            name = "B3_chemberta_mlp_extpretrain"
            X_ext = np.stack([X_all[smi_to_idx[r["substrate_smiles"]]] for r in ext_rows])
            cw_ext = class_weights(y_ext, np.ones(len(y_ext)))
            model = MLP(X_bench.shape[1])
            print(f"B3 pretrain {split}", flush=True)
            model = continue_mlp(model, X_ext, y_ext, cw_ext, device, args.seed, args.pretrain_epochs)
            save_ckpt(ckpt_dir / f"{name}_{split}_pretrain.pt", model, {"split": split, "phase": "pretrain"})
            cw_gold = class_weights(y_tr, np.ones(len(y_tr)))
            print(f"B3 finetune {split}", flush=True)
            model = continue_mlp(model, X_bench[tr], y_tr, cw_gold, device, args.seed, args.finetune_epochs)
            save_ckpt(ckpt_dir / f"{name}_{split}_finetune.pt", model, {"split": split, "phase": "finetune"})
            prob = pred_mlp_prob(model, X_bench[te], device)
            pred = (prob >= DECISION_THRESHOLD).astype(np.int64)
            rec = pack_rec(name, split, y_te, pred, n_ext, len(tr))
            out_rows.append(rec)
            all_preds.extend(pred_rows(name, split, bench, te, y_te, prob))
            for p in all_preds[-len(te) :]:
                p["evidence_scheme"] = rec["evidence_scheme"]

        if need_esm and any(m in wanted for m in ("B4", "Proposed")):
            ext_mol = torch.stack([torch.tensor(tok_all[smi_to_idx[r["substrate_smiles"]]]) for r in ext_rows])
            ext_mm = torch.stack([torch.tensor(mask_all[smi_to_idx[r["substrate_smiles"]]]) for r in ext_rows])
            ext_prot, ext_pm = pad_tokens([res_map[r["embed_key"]] for r in ext_rows], PROT_MAX)
            ext_idx = list(range(n_ext))
            cw_ext_vec = class_weights(y_ext, np.ones(len(y_ext)))
            cw_gold_vec = np.zeros(len(bench), dtype=np.float64)
            cw_g = class_weights(y_tr, np.ones(len(y_tr)))
            for k, i in enumerate(tr):
                cw_gold_vec[i] = cw_g[k]

            if "B4" in wanted:
                name = "B4_drugban_style_extpretrain"
                model = BilinearBAN(mol_dim, prot_dim)
                print(f"B4 pretrain {split}", flush=True)
                model = train_seq_model(
                    model, ext_mol, ext_mm, ext_prot, ext_pm, y_ext, cw_ext_vec, ext_idx, device, args.seed, args.pretrain_epochs
                )
                save_ckpt(ckpt_dir / f"{name}_{split}_pretrain.pt", model, {"split": split, "phase": "pretrain"})
                print(f"B4 finetune {split}", flush=True)
                model = train_seq_model(
                    model, mol_bench, mol_m_bench, prot_bench, prot_m_bench, y_bench, cw_gold_vec, tr, device, args.seed, args.finetune_epochs
                )
                save_ckpt(ckpt_dir / f"{name}_{split}_finetune.pt", model, {"split": split, "phase": "finetune"})
                prob = pred_seq_prob(model, mol_bench, mol_m_bench, prot_bench, prot_m_bench, te, device)
                pred = (prob >= DECISION_THRESHOLD).astype(np.int64)
                rec = pack_rec(name, split, y_te, pred, n_ext, len(tr))
                out_rows.append(rec)
                all_preds.extend(pred_rows(name, split, bench, te, y_te, prob))
                for p in all_preds[-len(te) :]:
                    p["evidence_scheme"] = rec["evidence_scheme"]

            if "Proposed" in wanted:
                name = "Proposed_crossattn_extpretrain"
                model = CrossAttnFusion(mol_dim, prot_dim)
                print(f"Proposed pretrain {split}", flush=True)
                model = train_seq_model(
                    model, ext_mol, ext_mm, ext_prot, ext_pm, y_ext, cw_ext_vec, ext_idx, device, args.seed, args.pretrain_epochs
                )
                save_ckpt(ckpt_dir / f"{name}_{split}_pretrain.pt", model, {"split": split, "phase": "pretrain"})
                print(f"Proposed finetune {split}", flush=True)
                model = train_seq_model(
                    model, mol_bench, mol_m_bench, prot_bench, prot_m_bench, y_bench, cw_gold_vec, tr, device, args.seed, args.finetune_epochs
                )
                save_ckpt(ckpt_dir / f"{name}_{split}_finetune.pt", model, {"split": split, "phase": "finetune"})
                prob = pred_seq_prob(model, mol_bench, mol_m_bench, prot_bench, prot_m_bench, te, device)
                pred = (prob >= DECISION_THRESHOLD).astype(np.int64)
                rec = pack_rec(name, split, y_te, pred, n_ext, len(tr))
                out_rows.append(rec)
                all_preds.extend(pred_rows(name, split, bench, te, y_te, prob))
                for p in all_preds[-len(te) :]:
                    p["evidence_scheme"] = rec["evidence_scheme"]

    write_tsv(args.outdir / "external_pretrain_w1.tsv", extra_fields, out_rows)
    write_tsv(args.outdir / "external_pretrain_w1_predictions.tsv", PRED_FIELDS, all_preds)
    (args.outdir / "external_pretrain_w1.meta.json").write_text(
        json.dumps(
            {
                "experiment_layer": "External P450 reaction pretraining",
                "models": wanted,
                "protocol": "split-specific P450Rdb plant train → pretrain head → Gold W1 finetune → frozen Gold test",
                "label_source_external": "P450Rdb_v2",
                "does_not_modify": ["next_stage_w1.tsv", "Fig.6", "n=1183", "n_gold=689"],
                "not_run": ["B1", "M2", "M3", "M4"],
                "independent_checkpoints_per_split": True,
                "encoders_frozen": True,
                "decision_threshold": DECISION_THRESHOLD,
                "seed": args.seed,
                "pretrain_epochs": args.pretrain_epochs,
                "finetune_epochs": args.finetune_epochs,
                "chemberta_dir": str(args.chemberta_dir),
                "esm_dir": str(args.esm_dir),
                "ext_dir": str(args.ext_dir),
                "n_external": {s: len(ext_by_split[s]) for s in SPLITS},
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print("done", flush=True)


if __name__ == "__main__":
    main()
