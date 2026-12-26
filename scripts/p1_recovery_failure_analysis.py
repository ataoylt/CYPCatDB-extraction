#!/usr/bin/env python3
"""Model 4f — where exactly does the sequence recovery model fail?

The recovery benchmark reports 24.91% exact-sequence Top-1 with ESM-2 650M.
That number alone says nothing actionable.  This script breaks it down:

  * per-CYP-family: which families are solved, which are hopeless
  * error mode of each failure: right family but wrong member, wrong
    family entirely, or the target not in the pool at all
  * oracle ceilings: if the model ranked the CORRECT FAMILY first, how often
    would the right member be inside the top-k?  This separates "the model
    cannot find the family" from "the family was found but the member
    cannot be told apart"
  * a leakage audit: are the failures concentrated on targets whose
    non-self evidence is weak (few hits, low identity)?

The last point is the decision-relevant one.  If exact recovery fails
mainly when the non-self homology evidence is thin, then the fix is more
evidence (sub-family profiles, transcriptome anchoring), not a bigger
embedding.  If it fails even with strong evidence, the task is
intrinsically ambiguous and the ceiling is low.

Usage
-----
    python scripts/p1_recovery_failure_analysis.py --esm-cache work/esm_cache/esm2_t33_650M.npz
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sqlite3
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import xgboost as xgb

ROOT = Path(__file__).resolve().parents[1]
DB = Path(os.environ.get(
    "PCYP_DB",
    ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"))
HITS_DIR = Path(os.environ.get(
    "PCYP_NONSELF_HITS",
    ROOT / "outputs/model4_sequence_ranker_20261123_nonself"))
OUT = ROOT / "outputs/model4_sequence_ranker_20261123"

HEME_RE = re.compile(r"F..G.R.C.G")
EXXR_RE = re.compile(r"E..R")
PERF_RE = re.compile(r"PERF")
HYDROPHOBIC = set("AVLIMFWYC")

FEATURE_NAMES = [
    "pfam_has_hit", "pfam_score_scaled", "pfam_evalue_log",
    "motif_heme", "motif_exxr", "motif_perf", "motif_ihelix", "motif_coverage",
    "nonself_best_identity", "nonself_best_bitscore_scaled",
    "nonself_hit_count_scaled", "nonself_best_is_target_species",
    "esm_family_cosine", "esm_global_cosine", "length_sanity", "length_ratio",
]


def _norm(t) -> str:
    return " ".join(str(t or "").lower().split())


def family_of(name) -> str:
    s = _norm(name).replace(" ", "")
    if not s.startswith("cyp"):
        return ""
    tail = s[3:]
    digits = ""
    for ch in tail:
        if ch.isdigit():
            digits += ch
        else:
            break
    return ("CYP" + digits) if digits else ""


def motif_features(seq: str) -> dict:
    s = (seq or "").upper()
    if not s:
        return {"heme": 0.0, "exxr": 0.0, "perf": 0.0, "ihelix": 0.0, "coverage": 0.0}
    heme = HEME_RE.search(s)
    exxr = EXXR_RE.search(s)
    perf = PERF_RE.search(s)
    ihelix = 0.0
    if heme:
        upstream = s[max(0, heme.start() - 120):heme.start()]
        run = 0
        for ch in upstream:
            if ch in HYDROPHOBIC:
                run += 1
                ihelix = max(ihelix, run)
            else:
                run = 0
        ihelix = 1.0 if ihelix >= 18 else 0.0
    coverage = sum([bool(heme), bool(exxr), bool(perf)]) / 3.0
    return {"heme": 1.0 if heme else 0.0, "exxr": 1.0 if exxr else 0.0,
            "perf": 1.0 if perf else 0.0, "ihelix": ihelix, "coverage": coverage}


def load_esm_cached(cache: Path) -> dict:
    if not cache.exists():
        return {}
    data = np.load(cache, allow_pickle=True)
    return {k: data[k].tolist() for k in data.files}


def load_pfam(path: Path) -> dict:
    out = {}
    if not path.exists():
        return out
    with path.open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in handle:
            p = line.rstrip("\n").split("\t")
            if len(p) < len(header):
                continue
            tid = p[idx["target_id"]]
            score = float(p[idx["hmm_score"]]) or 0.0
            ev = float(p[idx["evalue"]]) or 1.0
            bs = float(p[idx["bitscore"]]) or 0.0
            prev = out.get(tid)
            if prev is None or score > prev[0]:
                out[tid] = (score, ev, bs)
    return out


def load_nonself(path: Path) -> dict:
    out = defaultdict(list)
    if not path.exists():
        return out
    with path.open() as handle:
        for line in handle:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            parts = p[0].split("|")
            if len(parts) < 3:
                continue
            out[(parts[1], parts[2])].append(
                (float(p[2]) if p[2] else 0.0, float(p[4]) if p[4] else 0.0, p[1]))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--esm-cache", default=str(ROOT / "work/esm_cache/esm2_t33_650M.npz"))
    ap.add_argument("--model", default=str(OUT / "ranker_model_recovery.json"))
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    refs = [dict(r) for r in conn.execute(
        "SELECT enzyme_id, frozen_cyp_name, organism, aa_length, sequence_sha256, "
        "protein_sequence FROM formal_reference_sequence WHERE protein_sequence IS NOT NULL "
        "AND trim(protein_sequence)<>''")]
    cands = [dict(r) for r in conn.execute(
        "SELECT candidate_sequence_id, enzyme_id, cyp_name, labeled_organism, "
        "protein_sequence, protein_sequence_sha256, sequence_cluster_sha1, sequence_length "
        "FROM pcyp_v4_phase2_sequence_candidate WHERE protein_sequence IS NOT NULL "
        "AND trim(protein_sequence)<>''")]
    conn.close()

    esm = load_esm_cached(Path(args.esm_cache))
    pfam_ref = load_pfam(HITS_DIR / "pfam_hits_references.tsv")
    pfam_cand = load_pfam(HITS_DIR / "pfam_hits_candidates.tsv")
    nonself_ref = load_nonself(HITS_DIR / "nonself_hits.tsv")
    nonself_cand = load_nonself(HITS_DIR / "nonself_hits_candidates.tsv")

    pool = []
    for r in refs:
        pool.append({
            "pool_id": f"REF::{r['enzyme_id']}::{(r['sequence_sha256'] or '')[:12]}",
            "enzyme_id": r["enzyme_id"], "name": r["frozen_cyp_name"],
            "query_name": r["frozen_cyp_name"],
            "organism": r["organism"], "length": r["aa_length"],
            "sha": r["sequence_sha256"], "seq": r["protein_sequence"],
            "cluster": f"REF::{(r['sequence_sha256'] or '')[:12]}",
            "source": "formal_reference", "pfam": pfam_ref,
            "nonself": nonself_ref, "species_independent": True,
        })
    for c in cands:
        pool.append({
            "pool_id": f"CAND::{c['candidate_sequence_id']}",
            "enzyme_id": c["enzyme_id"], "name": "",
            "query_name": c["cyp_name"] or "",
            "organism": "", "length": c["sequence_length"],
            "sha": c["protein_sequence_sha256"], "seq": c["protein_sequence"],
            "cluster": c["sequence_cluster_sha1"] or c["candidate_sequence_id"],
            "source": "V4_candidate", "pfam": pfam_cand,
            "nonself": nonself_cand, "species_independent": False,
        })
    motifs = {p["pool_id"]: motif_features(p["seq"]) for p in pool}

    family_key = {}
    for p in pool:
        family_key[p["pool_id"]] = (family_of(p["name"])
                                   or family_of(p.get("query_name", "")))
    fam_members = defaultdict(list)
    for p in pool:
        f = family_key[p["pool_id"]]
        if f:
            fam_members[f].append(p)
    fam_len = defaultdict(list)
    for f, members in fam_members.items():
        fam_len[f] = [int(m["length"]) for m in members if m["length"]]
    fam_median = {f: sorted(v)[len(v) // 2] for f, v in fam_len.items() if v}

    fam_sum = {}
    global_sum = None
    gcount = 0
    gdim = 0
    if esm:
        gdim = len(next(iter(esm.values())))
        global_sum = [0.0] * gdim
        for f, members in fam_members.items():
            total = [0.0] * gdim
            count = 0
            for m in members:
                v = esm.get(m["sha"] or "")
                if not v:
                    continue
                total = [total[i] + v[i] for i in range(gdim)]
                global_sum = [global_sum[i] + v[i] for i in range(gdim)]
                gcount += 1
                count += 1
            if count:
                fam_sum[f] = (total, count, gdim)

    def centroid(total, count, dim, exclude_sha=None):
        if exclude_sha:
            v = esm.get(exclude_sha or "")
            if v:
                total = [total[i] - v[i] for i in range(dim)]
                count -= 1
        if count <= 0:
            return None
        mean = [total[i] / count for i in range(dim)]
        norm = sum(x * x for x in mean) ** 0.5 or 1.0
        return [x / norm for x in mean]

    def cosine(a, b) -> float:
        if not a or not b:
            return 0.0
        n = min(len(a), len(b))
        return sum(a[i] * b[i] for i in range(n))

    global_centroid = centroid(global_sum, gcount, gdim) if esm and gcount else None
    nonself_by_target = defaultdict(list)
    for (tkey, qtype), hits in nonself_ref.items():
        nonself_by_target[tkey].extend(hits)

    def features(target, cand) -> list[float]:
        tfam = family_of(target["name"])
        torg = _norm(target["organism"])
        pf = cand["pfam"].get(cand["pool_id"])
        if pf:
            pfam_has, pfam_score, pfam_ev = 1.0, pf[0], pf[1]
        else:
            pfam_has, pfam_score, pfam_ev = 0.0, 0.0, 1.0
        m = motifs[cand["pool_id"]]
        hits = nonself_by_target.get(target["enzyme_id"], [])
        cand_hits = [h for h in hits if h[2] == cand["pool_id"]]
        best_ident = max((h[0] for h in cand_hits), default=0.0)
        best_bits = max((h[1] for h in cand_hits), default=0.0)
        in_species = 0.0
        if cand["species_independent"] and torg and _norm(cand["organism"]):
            in_species = 1.0 if torg == _norm(cand["organism"]) else 0.0
        fam_cos = glob_cos = 0.0
        if esm:
            cv = esm.get(cand["sha"] or "")
            if cv and tfam in fam_sum:
                total, count, dim = fam_sum[tfam]
                cent = centroid(total, count, dim, cand["sha"])
                if cent:
                    fam_cos = max(0.0, min(1.0, cosine(cent, cv)))
            if cv and global_centroid:
                glob_cos = max(0.0, min(1.0, cosine(global_centroid, cv)))
        expected = fam_median.get(tfam, 0.0)
        len_sanity = len_ratio = 0.0
        if expected and cand["length"]:
            ratio = float(cand["length"]) / expected
            len_ratio = min(ratio, 2.0) / 2.0
            len_sanity = max(0.0, 1.0 - abs(ratio - 1.0))
        return [
            pfam_has, min(pfam_score / 100.0, 1.0),
            max(0.0, min(1.0, (-np.log10(max(pfam_ev, 1e-300))) / 100.0)),
            m["heme"], m["exxr"], m["perf"], m["ihelix"], m["coverage"],
            best_ident, min(best_bits / 500.0, 1.0), min(len(cand_hits) / 20.0, 1.0),
            in_species, fam_cos, glob_cos, len_sanity, len_ratio,
        ]

    bst = xgb.Booster()
    bst.load_model(args.model)

    eval_targets = [p for p in pool if p["source"] == "formal_reference"]
    rows = []
    for t in eval_targets:
        fam = family_of(t["name"])
        if not fam:
            continue
        family_members = [p for p in pool if family_key[p["pool_id"]] == fam]
        family_ids = {m["pool_id"] for m in family_members}
        if len(family_ids) < 2:
            continue
        X = np.asarray([features(t, c) for c in pool], dtype="float32")
        scores = bst.predict(xgb.DMatrix(X))
        order = np.argsort(-scores)
        ranked = [pool[j]["pool_id"] for j in order]

        exact_rank = ranked.index(t["pool_id"]) + 1 if t["pool_id"] in ranked else -1
        fam_rank = next((i + 1 for i, r in enumerate(ranked) if r in family_ids), -1)

        hits = nonself_by_target.get(t["enzyme_id"], [])
        best_ident = max((h[0] for h in hits), default=0.0)
        n_hits = len(hits)

        # error mode
        if exact_rank == 1:
            mode = "EXACT_TOP1"
        elif fam_rank == 1:
            mode = "FAMILY_OK_WRONG_MEMBER"
        elif fam_rank > 0 and fam_rank <= 10:
            mode = "FAMILY_IN_TOP10"
        elif fam_rank > 0:
            mode = "FAMILY_FOUND_LOW"
        else:
            mode = "FAMILY_NOT_FOUND"

        rows.append({
            "target_id": t["pool_id"], "target_name": t["name"],
            "target_organism": t["organism"], "family": fam,
            "n_family_members": len(family_ids),
            "rank_exact": exact_rank, "rank_family": fam_rank,
            "error_mode": mode,
            "nonself_hits": n_hits, "nonself_best_identity": round(best_ident, 4),
            "family_top1_correct": int(fam_rank == 1),
            "exact_top1_correct": int(exact_rank == 1),
            # oracle: is the right member inside the family block?
            "exact_in_top5": int(0 < exact_rank <= 5),
            "exact_in_top10": int(0 < exact_rank <= 10),
        })

    n = len(rows)
    by_mode = Counter(r["error_mode"] for r in rows)
    by_family = defaultdict(lambda: {"n": 0, "exact": 0, "family": 0})
    for r in rows:
        d = by_family[r["family"]]
        d["n"] += 1
        d["exact"] += r["exact_top1_correct"]
        d["family"] += r["family_top1_correct"]

    # evidence strength vs success
    strong = [r for r in rows if r["nonself_best_identity"] >= 0.7]
    mid = [r for r in rows if 0.4 <= r["nonself_best_identity"] < 0.7]
    weak = [r for r in rows if r["nonself_best_identity"] < 0.4]

    def rate(subset, key):
        return round(sum(r[key] for r in subset) / len(subset), 4) if subset else None

    report = {
        "scope": "P1_MODEL4F_RECOVERY_FAILURE_ANALYSIS",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "esm_model": Path(args.esm_cache).stem,
        "n_eval_targets": n,
        "headline": {
            "exact_sequence_top1": rate(rows, "exact_top1_correct"),
            "exact_in_top5": rate(rows, "exact_in_top5"),
            "exact_in_top10": rate(rows, "exact_in_top10"),
            "family_top1": rate(rows, "family_top1_correct"),
        },
        "error_mode_distribution": dict(by_mode),
        "error_mode_definition": {
            "EXACT_TOP1": "the target's own sequence is ranked first",
            "FAMILY_OK_WRONG_MEMBER": "the first hit is in the right family but is not the target",
            "FAMILY_IN_TOP10": "the right family appears within the top 10 but not first",
            "FAMILY_FOUND_LOW": "the right family appears, but below rank 10",
            "FAMILY_NOT_FOUND": "no member of the right family appears at all",
        },
        "oracle_ceiling": {
            "comment": ("If the model had already isolated the correct family, how "
                        "often would the right member be recoverable from the "
                        "remaining candidates? This bounds what better evidence, "
                        "rather than better ranking, can buy."),
            "exact_top1": rate(rows, "exact_top1_correct"),
            "exact_in_top5": rate(rows, "exact_in_top5"),
            "exact_in_top10": rate(rows, "exact_in_top10"),
        },
        "evidence_strength_stratification": {
            "comment": ("If recovery fails mainly where the non-self homology "
                        "evidence is thin, the fix is more evidence, not a bigger "
                        "embedding."),
            "strong_identity_ge_0.7": {
                "n": len(strong), "exact_top1": rate(strong, "exact_top1_correct"),
                "family_top1": rate(strong, "family_top1_correct")},
            "medium_identity_0.4_0.7": {
                "n": len(mid), "exact_top1": rate(mid, "exact_top1_correct"),
                "family_top1": rate(mid, "family_top1_correct")},
            "weak_identity_lt_0.4": {
                "n": len(weak), "exact_top1": rate(weak, "exact_top1_correct"),
                "family_top1": rate(weak, "family_top1_correct")},
        },
        "per_family": {
            fam: {"n": d["n"],
                 "exact_top1": round(d["exact"] / d["n"], 4),
                 "family_top1": round(d["family"] / d["n"], 4)}
            for fam, d in sorted(by_family.items(),
                                 key=lambda kv: (-kv[1]["n"], kv[0]))
        },
    }
    (out / "recovery_failure_analysis.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (out / "recovery_failure_per_target.csv").open("w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
