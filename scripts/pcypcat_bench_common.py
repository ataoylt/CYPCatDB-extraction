"""Shared helpers for PCYPCat-Bench models."""

from __future__ import annotations

import re

import numpy as np

POS = "oxygenation"
SPLITS = ("split_scaffold", "split_enzyme_family", "split_paper")
SILVER_WEIGHTS = (("W1", 0.0), ("W2", 0.25), ("W3", 0.5), ("W4", 1.0))

_JUNK = re.compile(r"(?:SEQUENCE_)?LENGTHMOLWEIGHT|MOLWEIGHT")


def clean_protein_sequence(seq: str) -> str:
    """Strip spreadsheet artifacts (VALUE prefix, LENGTH/MOLWEIGHT composition tail)."""
    s = (seq or "").strip().upper()
    if s.startswith("VALUE"):
        s = s[5:]
    s = _JUNK.split(s, maxsplit=1)[0]
    s = re.sub(r"LENGTH$", "", s)
    return re.sub(r"[^ACDEFGHIKLMNPQRSTVWYX]", "", s)


def labels(rows: list[dict[str, str]]) -> np.ndarray:
    return np.array([1 if r["oxygenation_label"] == POS else 0 for r in rows], dtype=np.int64)


def evidence_weights(rows: list[dict[str, str]], silver_w: float) -> np.ndarray:
    w = np.ones(len(rows), dtype=np.float64)
    for i, r in enumerate(rows):
        if r["evidence_tier"] != "Gold":
            w[i] = silver_w
    return w


def class_weights(y: np.ndarray, sw: np.ndarray) -> np.ndarray:
    pos = float(sw[y == 1].sum()) if np.any(y == 1) else 0.0
    neg = float(sw[y == 0].sum()) if np.any(y == 0) else 0.0
    tot = pos + neg
    out = np.ones(len(y), dtype=np.float64)
    if pos <= 0 or neg <= 0 or tot <= 0:
        return out
    out[y == 1] = tot / (2.0 * pos)
    out[y == 0] = tot / (2.0 * neg)
    return out
