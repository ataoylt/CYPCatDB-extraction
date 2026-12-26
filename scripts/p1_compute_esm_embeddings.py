#!/usr/bin/env python3
"""Compute ESM-2 embeddings for every sequence we hold.

Must run on the GPU host (192.168.18.156).  The 650M encoder is what
separates two members of the same CYP family, which is the question the
sequence-recovery task actually asks; the 35M encoder does not.

Writes
    work/esm_cache/esm2_t33_650M.npz   key = sha256 of the sequence
    work/esm_cache/esm2_t12_35M.npz    (same format, smaller encoder)
"""
from __future__ import annotations

import argparse
import hashlib
import os
import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = Path(os.environ.get("PCYP_DB",
                          ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"))
CACHE_DIR = Path(os.environ.get("PCYP_ESM_CACHE", ROOT / "work/esm_cache"))

MODELS = {
    "t12_35M": "facebook/esm2_t12_35M_UR50D",
    "t33_650M": "facebook/esm2_t33_650M_UR50D",
}


def load_sequences():
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    seqs = {}
    for r in conn.execute(
            "SELECT sequence_sha256, protein_sequence FROM formal_reference_sequence "
            "WHERE protein_sequence IS NOT NULL AND trim(protein_sequence)<>''"):
        seqs[r["sequence_sha256"]] = r["protein_sequence"].strip()
    for r in conn.execute(
            "SELECT protein_sequence_sha256, protein_sequence FROM pcyp_v4_phase2_sequence_candidate "
            "WHERE protein_sequence IS NOT NULL AND trim(protein_sequence)<>''"):
        seqs[r["protein_sequence_sha256"]] = r["protein_sequence"].strip()
    conn.close()
    return seqs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="t33_650M", choices=list(MODELS))
    ap.add_argument("--model-path", default="",
                    help="Local model directory. Use this on the GPU host, "
                         "which has no HuggingFace DNS access.")
    ap.add_argument("--batch-size", type=int, default=4)
    ap.add_argument("--max-length", type=int, default=1022)
    args = ap.parse_args()

    import numpy as np
    import torch
    from transformers import AutoTokenizer, AutoModel

    print(f"[torch] {torch.__version__} cuda={torch.cuda.is_available()}")
    if not torch.cuda.is_available():
        raise SystemExit("CUDA required. Run this on 192.168.18.156, not on the laptop.")

    device = "cuda"
    model_id = args.model_path or MODELS[args.model]
    print(f"[model] loading {model_id}")
    tokenizer = AutoTokenizer.from_pretrained(model_id, local_files_only=bool(args.model_path))
    model = AutoModel.from_pretrained(model_id, local_files_only=bool(args.model_path))
    model = model.to(device).eval()
    torch.cuda.empty_cache()

    seqs = load_sequences()
    print(f"[data] {len(seqs)} unique sequences")

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    out_path = CACHE_DIR / f"esm2_{args.model}.npz"
    if out_path.exists():
        print(f"[cache] {out_path} already exists; skipping")
        return

    store = {}
    items = list(seqs.items())
    with torch.no_grad():
        for start in range(0, len(items), args.batch_size):
            chunk = items[start:start + args.batch_size]
            # ESM works on raw sequences; use the mean-pooled last hidden state
            # over the real tokens.
            encoded = tokenizer([s for _, s in chunk], return_tensors="pt",
                                padding=True, truncation=True, max_length=args.max_length)
            encoded = {k: v.to(device) for k, v in encoded.items()}
            out = model(**encoded).last_hidden_state
            mask = encoded["attention_mask"].unsqueeze(-1).float()
            summed = (out * mask).sum(dim=1)
            counts = mask.sum(dim=1).clamp(min=1)
            pooled = summed / counts
            for (sha, _), vec in zip(chunk, pooled.cpu().numpy()):
                store[sha] = vec
            if start % (args.batch_size * 20) == 0:
                print(f"  {start}/{len(items)}")

    np.savez_compressed(out_path, **store)
    print(f"[done] wrote {out_path} with {len(store)} embeddings")


if __name__ == "__main__":
    main()
