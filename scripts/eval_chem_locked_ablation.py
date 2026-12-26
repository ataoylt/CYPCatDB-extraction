#!/usr/bin/env python3
"""PMID-locked chem-validation challenge set + component ablation.

Frozen split: output/np_biosynth/chem_locked_split.json
Challenge rows: output/np_biosynth/chem_locked_challenge.csv
Metrics: output/np_biosynth/chem_locked_ablation_metrics.json|.md|.csv

Positives = gold one-step events with parseable dual SMILES (In vitro/In vivo).
Negatives = same-paper cross-step, product-SMILES scramble, cross-paper mix,
and hydrolysis/glycosylation rows (not a P450 one-step).

Accept = chem status PASS. REVIEW is held for curator rate, not auto-accept.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from chem_validation_router import ValidateMode, validate_reaction_pair  # noqa: E402

GOLD = REPO / "output" / "cyp_biosynthesis_reactions.csv"
OUT_DIR = REPO / "output" / "np_biosynth"
SPLIT = OUT_DIR / "chem_locked_split.json"
CHALLENGE = OUT_DIR / "chem_locked_challenge.csv"
METRICS_JSON = OUT_DIR / "chem_locked_ablation_metrics.json"
METRICS_MD = OUT_DIR / "chem_locked_ablation_metrics.md"
METRICS_CSV = OUT_DIR / "chem_locked_ablation_metrics.csv"
PRED_CSV = OUT_DIR / "chem_locked_ablation_predictions.csv"

SEED = 20260915
TEST_FRAC = 0.25
TIMEOUT = 2
MODES: tuple[ValidateMode, ...] = (
    "text_label",
    "global_mcs",
    "dispatcher_lite",
    "full",
    "no_dispatcher",
    "no_type_rules",
    "no_mass_triage",
    "no_normalize",
)


def _rdkit():
    from rdkit import Chem

    return Chem


def _parse_ok(smi: str) -> bool:
    Chem = _rdkit()
    mol = Chem.MolFromSmiles((smi or "").strip())
    return mol is not None


def _inchikey(smi: str) -> str:
    Chem = _rdkit()
    from rdkit.Chem import inchi

    mol = Chem.MolFromSmiles((smi or "").strip())
    if mol is None:
        return ""
    try:
        return inchi.MolToInchiKey(mol) or ""
    except Exception:
        return Chem.MolToSmiles(mol)


def _pmid(row: dict[str, str]) -> str:
    return (row.get("pmid") or "").strip()


def load_gold_pool() -> list[dict[str, str]]:
    with GOLD.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    pool = []
    for i, r in enumerate(rows):
        sub = (r.get("substrate_smiles") or "").strip()
        prod = (r.get("product_smiles") or "").strip()
        if not sub or not prod or not _parse_ok(sub) or not _parse_ok(prod):
            continue
        rec = dict(r)
        rec["_idx"] = str(i)
        rec["_sub"] = sub
        rec["_prod"] = prod
        rec["_ikey_s"] = _inchikey(sub)
        rec["_ikey_p"] = _inchikey(prod)
        pool.append(rec)
    return pool


def pmid_split(pool: list[dict[str, str]]) -> dict:
    pmids = sorted({_pmid(r) for r in pool if _pmid(r)})
    rng = random.Random(SEED)
    rng.shuffle(pmids)
    n_test = max(1, int(round(len(pmids) * TEST_FRAC)))
    test = set(pmids[:n_test])
    dev = set(pmids[n_test:])
    return {
        "seed": SEED,
        "test_frac": TEST_FRAC,
        "n_pmids": len(pmids),
        "n_test_pmids": len(test),
        "n_dev_pmids": len(dev),
        "test_pmids": sorted(test),
        "dev_pmids": sorted(dev),
        "note": (
            "Thresholds were already frozen in chem_validation_router.py before this split. "
            "Test PMIDs are not used to retune MCS/Δmass cutoffs."
        ),
    }


def build_challenge(pool: list[dict[str, str]], split: dict) -> list[dict[str, str]]:
    test_pmids = set(split["test_pmids"])
    pos_src = [
        r
        for r in pool
        if _pmid(r) in test_pmids
        and (r.get("evidence_type") or "") in {"In vitro", "In vivo"}
        and (r.get("reaction_type") or "").lower()
        not in {"hydrolysis", "glycosylation"}
    ]
    by_pmid: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in pos_src:
        by_pmid[_pmid(r)].append(r)

    rows: list[dict[str, str]] = []

    def add(r: dict[str, str], *, y: int, error: str, sub: str | None = None, prod: str | None = None, rtype: str | None = None) -> None:
        rows.append(
            {
                "challenge_id": "",
                "y_true": str(y),
                "error_class": error,
                "pmid": _pmid(r),
                "酶": r.get("酶") or "",
                "底物": r.get("底物") or "",
                "产物": r.get("产物") or "",
                "reaction_type": rtype if rtype is not None else (r.get("reaction_type") or ""),
                "substrate_smiles": sub if sub is not None else r["_sub"],
                "product_smiles": prod if prod is not None else r["_prod"],
                "gold_idx": r.get("_idx") or "",
            }
        )

    for r in pos_src:
        add(r, y=1, error="gold_onestep")

    # same-paper cross-step
    for pmid, grp in by_pmid.items():
        n_added = 0
        for i, a in enumerate(grp):
            if n_added >= 2:
                break
            for b in grp[i + 1 :]:
                if a["_ikey_p"] and a["_ikey_p"] == b["_ikey_p"]:
                    continue
                if a["_sub"] == b["_prod"]:
                    continue
                add(a, y=0, error="cross_step", prod=b["_prod"])
                n_added += 1
                break

    # SMILES scramble: keep names/type, replace product structure
    others = [r for r in pos_src]
    rng = random.Random(SEED + 1)
    for r in pos_src:
        cand = rng.choice(others)
        tries = 0
        while (cand["_ikey_p"] == r["_ikey_p"] or cand["_prod"] == r["_prod"]) and tries < 8:
            cand = rng.choice(others)
            tries += 1
        if cand["_prod"] == r["_prod"]:
            continue
        add(r, y=0, error="name_structure_mismatch", prod=cand["_prod"])

    # cross-paper mix
    pm_list = [p for p in by_pmid if len(by_pmid[p]) >= 1]
    n_mix = min(len(pos_src), max(20, len(pos_src) // 3))
    rng2 = random.Random(SEED + 2)
    for k in range(n_mix):
        p1, p2, p3 = rng2.sample(pm_list, 3) if len(pm_list) >= 3 else (pm_list[0], pm_list[-1], pm_list[0])
        a, b, c = rng2.choice(by_pmid[p1]), rng2.choice(by_pmid[p2]), rng2.choice(by_pmid[p3])
        add(a, y=0, error="cross_paper", sub=b["_sub"], prod=c["_prod"])

    # not-P450 one-step (hydrolysis/glycosylation) from test PMIDs if present; else inject synthetic
    not_p450 = [
        r
        for r in pool
        if _pmid(r) in test_pmids
        and any(x in (r.get("reaction_type") or "").lower() for x in ("hydrolysis", "glycosyl"))
    ]
    for r in not_p450:
        add(r, y=0, error="not_p450_step")
    if not not_p450:
        donor = pos_src[0]
        add(
            donor,
            y=0,
            error="not_p450_step",
            rtype="Glycosylation",
            sub="CCO",
            prod="CC(=O)OC1OC(CO)C(O)C(O)C1O",
        )

    for i, rec in enumerate(rows, start=1):
        rec["challenge_id"] = f"CHEMLOCK_{i:04d}"
    return rows


def _metrics(y: list[int], status: list[str]) -> dict:
    pred_pos = [s == "PASS" for s in status]
    review = [s in {"REVIEW", "RULE_PENDING"} for s in status]
    tp = sum(1 for yt, p in zip(y, pred_pos) if yt == 1 and p)
    fp = sum(1 for yt, p in zip(y, pred_pos) if yt == 0 and p)
    tn = sum(1 for yt, p in zip(y, pred_pos) if yt == 0 and not p)
    fn = sum(1 for yt, p in zip(y, pred_pos) if yt == 1 and not p)
    prec = tp / (tp + fp) if (tp + fp) else 0.0
    rec = tp / (tp + fn) if (tp + fn) else 0.0
    f1 = 2 * prec * rec / (prec + rec) if (prec + rec) else 0.0
    fpr = fp / (fp + tn) if (fp + tn) else 0.0
    n = len(y)
    n_pos = sum(y)
    n_neg = n - n_pos
    return {
        "n": n,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "tp": tp,
        "fp": fp,
        "tn": tn,
        "fn": fn,
        "precision": round(prec, 4),
        "recall": round(rec, 4),
        "f1": round(f1, 4),
        "fpr": round(fpr, 4),
        "review_rate": round(sum(review) / n, 4) if n else 0.0,
        "auto_accept_rate": round(sum(pred_pos) / n, 4) if n else 0.0,
        "status": dict(Counter(status)),
    }


def evaluate(challenge: list[dict[str, str]]) -> tuple[dict, list[dict[str, str]]]:
    preds: list[dict[str, str]] = []
    by_mode: dict[str, dict] = {}
    n = len(challenge)
    for mode in MODES:
        y: list[int] = []
        st: list[str] = []
        print(f"mode={mode} n={n}", flush=True)
        for i, rec in enumerate(challenge, start=1):
            if i == 1 or i % 50 == 0 or i == n:
                print(f"  [{mode} {i}/{n}]", flush=True)
            hit = validate_reaction_pair(
                rec["substrate_smiles"],
                rec["product_smiles"],
                rec["reaction_type"],
                timeout=TIMEOUT,
                mode=mode,
            )
            y.append(int(rec["y_true"]))
            st.append(hit.status)
            preds.append(
                {
                    "challenge_id": rec["challenge_id"],
                    "mode": mode,
                    "y_true": rec["y_true"],
                    "error_class": rec["error_class"],
                    "status": hit.status,
                    "subtype": hit.subtype,
                    "family": hit.validation_family,
                    "note": (hit.note or "")[:240],
                }
            )
        overall = _metrics(y, st)
        by_err = {}
        for err in sorted({r["error_class"] for r in challenge}):
            idx = [i for i, r in enumerate(challenge) if r["error_class"] == err]
            by_err[err] = _metrics([y[i] for i in idx], [st[i] for i in idx])
        by_mode[mode] = {"overall": overall, "by_error_class": by_err}
    return by_mode, preds


def write_md(by_mode: dict, split: dict) -> str:
    lines = [
        "# Locked chem-validation challenge and component ablation",
        "",
        f"- Seed `{split['seed']}`; test fraction {split['test_frac']}.",
        f"- Test PMIDs: **{split['n_test_pmids']}**; dev PMIDs: **{split['n_dev_pmids']}** (not used to retune).",
        "- Predicted positive = `PASS` (auto-accept). `REVIEW`/`RULE_PENDING` count toward review rate, not Precision.",
        "",
        "| System | Precision | Recall | F1 | FPR | Review rate | Auto-accept |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    order = list(MODES)
    labels = {
        "text_label": "Text-label baseline",
        "global_mcs": "Global MCS ≥ 0.75",
        "dispatcher_lite": "Dispatcher (MCS only)",
        "full": "Full framework",
        "no_dispatcher": "Ablate dispatcher",
        "no_type_rules": "Ablate type-specific rules",
        "no_mass_triage": "Ablate Δmass triage",
        "no_normalize": "Ablate chem normalization",
    }
    for m in order:
        o = by_mode[m]["overall"]
        lines.append(
            f"| {labels[m]} | {o['precision']:.3f} | {o['recall']:.3f} | {o['f1']:.3f} | "
            f"{o['fpr']:.3f} | {o['review_rate']:.3f} | {o['auto_accept_rate']:.3f} |"
        )
    lines += ["", "Full = structure dispatcher + family rules + hydroxylation Δmass triage + tautomer MCS retry."]
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rebuild-split", action="store_true")
    args = ap.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    pool = load_gold_pool()
    if args.rebuild_split or not SPLIT.is_file():
        split = pmid_split(pool)
        SPLIT.write_text(json.dumps(split, indent=2), encoding="utf-8")
        print("wrote", SPLIT)
    else:
        split = json.loads(SPLIT.read_text(encoding="utf-8"))
        print("reuse frozen split", SPLIT)

    challenge = build_challenge(pool, split)
    fields = list(challenge[0].keys())
    with CHALLENGE.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(challenge)
    print("challenge", len(challenge), Counter(r["y_true"] + ":" + r["error_class"] for r in challenge))

    by_mode, preds = evaluate(challenge)
    payload = {
        "split": str(SPLIT),
        "seed": SEED,
        "timeout_sec": TIMEOUT,
        "n_challenge": len(challenge),
        "label_counts": dict(Counter(r["error_class"] for r in challenge)),
        "modes": by_mode,
    }
    METRICS_JSON.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    print("checkpoint json", METRICS_JSON, flush=True)
    METRICS_MD.write_text(write_md(by_mode, split), encoding="utf-8")
    with METRICS_CSV.open("w", encoding="utf-8-sig", newline="") as f:
        fields = [
            "mode",
            "precision",
            "recall",
            "f1",
            "fpr",
            "review_rate",
            "auto_accept_rate",
            "tp",
            "fp",
            "tn",
            "fn",
        ]
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for m in MODES:
            o = dict(by_mode[m]["overall"])
            o["mode"] = m
            w.writerow(o)
    with PRED_CSV.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(preds[0].keys()), extrasaction="ignore")
        w.writeheader()
        w.writerows(preds)
    print(METRICS_MD.read_text(encoding="utf-8"))
    print("wrote", METRICS_JSON)


if __name__ == "__main__":
    main()
