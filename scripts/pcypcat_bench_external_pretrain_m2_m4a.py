#!/usr/bin/env python3
"""External P450 pretrain for M2/B2 and M4-A only, then stop.

M2 = frozen ESM-2 mean + MLP (sequence only; original W1 used 25 epochs).
M4-A = frozen Morgan ∥ ESM-2 mean + fusion MLP (original W1 used 40 epochs).

Per split, independent heads:
  P450Rdb plant train → pretrain MLP → Gold W1 fine-tune → frozen Gold test.

Does not run M3/M4-B/B1. Does not rewrite Fig. 6 or next_stage_w1.tsv.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import torch
from rdkit import Chem

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from pcypcat_bench_common import class_weights, clean_protein_sequence, labels  # noqa: E402
from pcypcat_bench_external_pretrain import (  # noqa: E402
    SPLIT_TO_MANIFEST,
    continue_mlp,
    ext_y,
    load_tsv,
    save_ckpt,
)
from pcypcat_bench_next_stage import (  # noqa: E402
    DECISION_THRESHOLD,
    FIELDS,
    MLP,
    PRED_FIELDS,
    SPLITS,
    force_offline,
    gold_split,
    load_local_encoder,
    pred_mlp_prob,
    pred_rows,
    record,
    write_tsv,
)

ESM_MEAN_MAX = 1022
EXTRA_FIELDS = FIELDS + ["n_external_pretrain", "n_gold_finetune", "phase"]


def morgan_matrix(smiles: list[str], n_bits: int = 2048, radius: int = 2) -> np.ndarray:
    from rdkit.Chem import AllChem

    X = np.zeros((len(smiles), n_bits), dtype=np.float32)
    for i, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        try:
            from rdkit.Chem import rdFingerprintGenerator

            fp = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=n_bits).GetFingerprint(mol)
            on = list(fp.GetOnBits())
        except Exception:
            bv = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
            on = list(bv.GetOnBits())
        X[i, on] = 1.0
    return X


def embed_esm_mean(
    seqs: dict[str, str],
    cache: Path,
    esm_dir: Path,
    device: torch.device,
) -> dict[str, np.ndarray]:
    cache.parent.mkdir(parents=True, exist_ok=True)
    cached: dict[str, np.ndarray] = {}
    if cache.is_file():
        blob = np.load(cache, allow_pickle=True)
        cached = {k: blob[k] for k in blob.files}
        if set(seqs) <= set(cached):
            print("loaded ESM mean cache", cache, "n", len(cached), flush=True)
            return cached
    missing = {k: v for k, v in seqs.items() if k not in cached}
    print("encoding ESM mean missing", len(missing), "from", esm_dir, flush=True)
    tok, model = load_local_encoder(esm_dir, device)
    items = list(missing.items())
    with torch.no_grad():
        for i, (key, seq) in enumerate(items):
            batch = tok(seq, return_tensors="pt", truncation=True, max_length=ESM_MEAN_MAX + 2)
            batch = {k: v.to(device) for k, v in batch.items()}
            h = model(**batch).last_hidden_state[0]
            m = batch["attention_mask"][0].bool()
            if int(m.sum()) >= 3:
                vec = h[1:-1][m[1:-1]].mean(0)
            else:
                vec = h[m].mean(0)
            cached[key] = vec.detach().cpu().float().numpy()
            if (i + 1) % 25 == 0 or i + 1 == len(items):
                print(f"  ESM mean {i+1}/{len(items)}", flush=True)
    del model, tok
    torch.cuda.empty_cache()
    np.savez_compressed(cache, **cached)
    print("wrote", cache, flush=True)
    return cached


def pack_rec(name: str, split: str, y_te: np.ndarray, pred: np.ndarray, n_ext: int, n_gold: int) -> dict:
    rec = record(name, split, y_te, pred, n_gold)
    rec["n_external_pretrain"] = n_ext
    rec["n_gold_finetune"] = n_gold
    rec["n_train"] = n_gold
    rec["phase"] = "p450rdb_pretrain_then_gold_finetune"
    rec["evidence_scheme"] = "W1_after_P450Rdb_v2"
    return rec


def run_mlp_transfer(
    name: str,
    X_ext: np.ndarray,
    y_ext: np.ndarray,
    X_gold_tr: np.ndarray,
    y_gold_tr: np.ndarray,
    X_te: np.ndarray,
    y_te: np.ndarray,
    split: str,
    n_ext: int,
    n_gold: int,
    epochs: int,
    device: torch.device,
    seed: int,
    ckpt_dir: Path,
    bench_rows: list[dict],
    te: list[int],
) -> tuple[dict, list[dict]]:
    cw_ext = class_weights(y_ext, np.ones(len(y_ext)))
    model = MLP(X_ext.shape[1])
    print(f"{name} pretrain {split} epochs={epochs}", flush=True)
    model = continue_mlp(model, X_ext, y_ext, cw_ext, device, seed, epochs)
    save_ckpt(ckpt_dir / f"{name}_{split}_pretrain.pt", model, {"split": split, "phase": "pretrain"})
    cw_gold = class_weights(y_gold_tr, np.ones(len(y_gold_tr)))
    print(f"{name} finetune {split} epochs={epochs}", flush=True)
    model = continue_mlp(model, X_gold_tr, y_gold_tr, cw_gold, device, seed, epochs)
    save_ckpt(ckpt_dir / f"{name}_{split}_finetune.pt", model, {"split": split, "phase": "finetune"})
    prob = pred_mlp_prob(model, X_te, device)
    pred = (prob >= DECISION_THRESHOLD).astype(np.int64)
    rec = pack_rec(name, split, y_te, pred, n_ext, n_gold)
    preds = pred_rows(name, split, bench_rows, te, y_te, prob)
    for p in preds:
        p["evidence_scheme"] = rec["evidence_scheme"]
    return rec, preds


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench", type=Path, required=True)
    ap.add_argument("--ext-dir", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--esm-dir", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--m2-epochs", type=int, default=25)
    ap.add_argument("--m4a-epochs", type=int, default=40)
    args = ap.parse_args()
    if not torch.cuda.is_available():
        raise SystemExit("CUDA required for M2/M4-A external pretrain")
    force_offline()
    device = torch.device("cuda")
    args.outdir.mkdir(parents=True, exist_ok=True)
    ckpt_dir = args.outdir / "checkpoints"

    bench = list(csv.DictReader(args.bench.open(encoding="utf-8")))
    for r in bench:
        r["clean_seq"] = clean_protein_sequence(r["protein_sequence"])
        r["embed_key"] = hashlib.sha256(r["clean_seq"].encode()).hexdigest()[:16]
    y_bench = labels(bench)

    ext_by_split: dict[str, list[dict[str, str]]] = {}
    for split, tag in SPLIT_TO_MANIFEST.items():
        rows = load_tsv(args.ext_dir / f"p450rdb_plant_{tag}_train.tsv")
        for r in rows:
            r["clean_seq"] = clean_protein_sequence(r["protein_sequence"])
            r["embed_key"] = hashlib.sha256(r["clean_seq"].encode()).hexdigest()[:16]
        ext_by_split[split] = rows
        print(f"loaded p450rdb_plant_{tag}_train.tsv n={len(rows)}", flush=True)

    uniq = {r["embed_key"]: r["clean_seq"] for r in bench}
    for split in SPLITS:
        for r in ext_by_split[split]:
            uniq[r["embed_key"]] = r["clean_seq"]
    cache_root = args.outdir / "cache"
    esm_map = embed_esm_mean(
        uniq, cache_root / "esm2_t33_650M_mean_bench_plus_p450rdb.npz", args.esm_dir, device
    )
    X_esm_bench = np.stack([esm_map[r["embed_key"]] for r in bench]).astype(np.float32)
    print("morgan bench+ext...", flush=True)
    X_morgan_bench = morgan_matrix([r["substrate_smiles"] for r in bench])

    out_rows: list[dict] = []
    all_preds: list[dict] = []
    for split in SPLITS:
        ext_rows = ext_by_split[split]
        y_ext = ext_y(ext_rows)
        n_ext = len(ext_rows)
        tr, te = gold_split(bench, split)
        y_tr, y_te = y_bench[tr], y_bench[te]
        print(f"\n==== {split} external={n_ext} gold_train={len(tr)} gold_test={len(te)} ====", flush=True)
        X_esm_ext = np.stack([esm_map[r["embed_key"]] for r in ext_rows]).astype(np.float32)
        rec, preds = run_mlp_transfer(
            "M2_esm2_mlp_extpretrain",
            X_esm_ext,
            y_ext,
            X_esm_bench[tr],
            y_tr,
            X_esm_bench[te],
            y_te,
            split,
            n_ext,
            len(tr),
            args.m2_epochs,
            device,
            args.seed,
            ckpt_dir,
            bench,
            te,
        )
        out_rows.append(rec)
        all_preds.extend(preds)

        X_m4_bench = np.concatenate([X_morgan_bench, X_esm_bench], axis=1)
        X_morgan_ext = morgan_matrix([r["substrate_smiles"] for r in ext_rows])
        X_m4_ext = np.concatenate([X_morgan_ext, X_esm_ext], axis=1)
        rec, preds = run_mlp_transfer(
            "M4A_morgan_esm_extpretrain",
            X_m4_ext,
            y_ext,
            X_m4_bench[tr],
            y_tr,
            X_m4_bench[te],
            y_te,
            split,
            n_ext,
            len(tr),
            args.m4a_epochs,
            device,
            args.seed,
            ckpt_dir,
            bench,
            te,
        )
        out_rows.append(rec)
        all_preds.extend(preds)

    write_tsv(args.outdir / "m2_m4a_extpretrain_w1.tsv", EXTRA_FIELDS, out_rows)
    write_tsv(args.outdir / "m2_m4a_extpretrain_w1_predictions.tsv", PRED_FIELDS, all_preds)
    (args.outdir / "m2_m4a_extpretrain_w1.meta.json").write_text(
        json.dumps(
            {
                "experiment_layer": "External P450 reaction pretraining",
                "models": ["M2_esm2_mlp_extpretrain", "M4A_morgan_esm_extpretrain"],
                "stop_after": True,
                "not_run": ["B1", "M3", "M4B"],
                "m2_epochs_pretrain_and_finetune": args.m2_epochs,
                "m4a_epochs_pretrain_and_finetune": args.m4a_epochs,
                "esm_mean_max_len": ESM_MEAN_MAX,
                "seed": args.seed,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print("done M2/M4-A; stopping", flush=True)


if __name__ == "__main__":
    main()
