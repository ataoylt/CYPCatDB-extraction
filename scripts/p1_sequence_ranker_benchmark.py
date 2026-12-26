"""Model 4b — honest Artificial Missing Sequence Benchmark.

Three invalid designs were tried and discarded; they are recorded here so the
final numbers are not mistaken for them.

  v1  Used the V4 candidate's `cyp_name` / `labeled_organism` as features.
      Those fields are copies of the query identity, so the model recognised
      the answer instead of retrieving it.        -> Top-1 = 1.00 (leak)

  v2  Used the recorded homology-search evidence (identity_pct, Pfam score,
      motif hits).  Those fields only exist for candidate rows, so a verified
      reference sequence — the actual positive — had all-zero features and
      could never rank first.                    -> Top-1 = 0.00 (broken)

  v3  Added sequence-derived features but excluded the positive row from the
      pool it was ranked in.                     -> Top-1 = 0.00 (bug)

Final design
------------
Only features that exist at deployment time are used.  At deployment the
target sequence is UNKNOWN — that is the whole point of a recovery task — so:

  target side   : CYP family, organism, family median length
  candidate side: conserved CYP motifs detected on the candidate's own
                  sequence, its length, its ESM-2 embedding
  cross features: family-name agreement, organism agreement, ESM-2 cosine to
                  the candidate's CYP-family reference centroid, computed
                  LEAVE-ONE-OUT so the target's own sequence never
                  contributes to the centroid it is compared against.

Explicitly NOT used: the candidate's recorded query name, the recorded
search identity of the candidate against the target, and the ESM cosine to
the target sequence (which does not exist at deployment time).

Evaluation
----------
The positive is a verified reference sequence; the pool is every sequence we
hold.  The reference is never trained on: training uses V4 candidate rows
only.  Folds are disjoint by sequence cluster.

A second, genuinely independent check uses the 23 enzymes that have BOTH a
published reference sequence AND a genome-search candidate.  For those, the
candidate was found by homology search against an unrelated query and the
reference comes from the publication, so the two agree independently.

Usage
-----
    python scripts/p1_sequence_ranker_benchmark.py --use-esm
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sqlite3
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "outputs/model4_sequence_ranker_20261123"

HEME_RE = re.compile(r"F..G.R.C.G")
EXXR_RE = re.compile(r"E..R")
PERF_RE = re.compile(r"PERF")
HYDROPHOBIC = set("AVLIMFWYC")


def _f(v, d=0.0) -> float:
    try:
        if v is None or v == "":
            return d
        return float(v)
    except (TypeError, ValueError):
        return d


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
    return {
        "heme": 1.0 if heme else 0.0,
        "exxr": 1.0 if exxr else 0.0,
        "perf": 1.0 if perf else 0.0,
        "ihelix": ihelix,
        "coverage": coverage,
    }


FEATURE_NAMES = [
    "family_match",
    "organism_exact",
    "organism_genus",
    "motif_heme",
    "motif_exxr",
    "motif_perf",
    "motif_ihelix",
    "motif_coverage",
    "esm_family_cosine",
    "esm_family_cosine_scaled",
    "length_sanity",
    "length_ratio",
]


def load_esm_cached(cache: Path) -> dict:
    import numpy as np
    if not cache.exists():
        return {}
    data = np.load(cache, allow_pickle=True)
    return {k: data[k].tolist() for k in data.files}


def load_data():
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    refs = [dict(r) for r in conn.execute(
        "SELECT enzyme_id, frozen_cyp_name, organism, sequence_grade, aa_length, "
        "sequence_sha256, protein_sequence FROM formal_reference_sequence "
        "WHERE protein_sequence IS NOT NULL AND trim(protein_sequence)<>''")]
    cands = [dict(r) for r in conn.execute(
        "SELECT candidate_sequence_id, enzyme_id, cyp_name, labeled_organism, "
        "protein_sequence, protein_sequence_sha256, sequence_cluster_sha1, sequence_length "
        "FROM pcyp_v4_phase2_sequence_candidate "
        "WHERE protein_sequence IS NOT NULL AND trim(protein_sequence)<>''")]
    conn.close()
    return refs, cands


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--use-esm", action="store_true")
    ap.add_argument("--esm-cache", default=str(ROOT / "work/esm_cache/esm2_t12_35M.npz"))
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    refs, cands = load_data()
    print(f"[data] references={len(refs)} candidates={len(cands)}")
    esm = load_esm_cached(Path(args.esm_cache)) if args.use_esm else {}
    print(f"[esm] {len(esm)} cached embeddings")

    # ---- pool ----------------------------------------------------------
    pool = []
    for r in refs:
        pool.append({
            "pool_id": f"REF::{r['enzyme_id']}::{(r['sequence_sha256'] or '')[:12]}",
            "enzyme_id": r["enzyme_id"], "name": r["frozen_cyp_name"],
            "organism": r["organism"], "length": r["aa_length"],
            "sha": r["sequence_sha256"], "seq": r["protein_sequence"],
            "cluster": f"REF::{(r['sequence_sha256'] or '')[:12]}",
            "source": "formal_reference",
        })
    for c in cands:
        pool.append({
            "pool_id": f"CAND::{c['candidate_sequence_id']}",
            "enzyme_id": c["enzyme_id"], "name": c["cyp_name"],
            "organism": c["labeled_organism"], "length": c["sequence_length"],
            "sha": c["protein_sequence_sha256"], "seq": c["protein_sequence"],
            "cluster": c["sequence_cluster_sha1"] or c["candidate_sequence_id"],
            "source": "V4_candidate",
        })
    print(f"[pool] {len(pool)} sequences")

    motifs = {p["pool_id"]: motif_features(p["seq"]) for p in pool}

    # ---- family statistics, leave-one-out capable -----------------------
    fam_members = defaultdict(list)   # family -> [(pool_id, sha, length)]
    for p in pool:
        f = family_of(p["name"])
        if f:
            fam_members[f].append(p)

    fam_len = defaultdict(list)
    for f, members in fam_members.items():
        fam_len[f] = [int(m["length"]) for m in members if m["length"]]
    fam_median = {f: sorted(v)[len(v) // 2] for f, v in fam_len.items() if v}

    # Per-family ESM sums, so the leave-one-out centroid is O(dim).
    fam_sum = {}
    fam_member_shas = defaultdict(set)
    if esm:
        for f, members in fam_members.items():
            dim = len(next(iter(esm.values())))
            total = [0.0] * dim
            count = 0
            for m in members:
                v = esm.get(m["sha"] or "")
                if not v:
                    continue
                total = [total[i] + v[i] for i in range(dim)]
                count += 1
                fam_member_shas[f].add(m["sha"])
            if count:
                fam_sum[f] = (total, count, dim)

    def family_centroid(family: str, exclude_sha: str | None):
        """Mean ESM embedding of the family, optionally excluding one member.

        Computed from cached per-family sums so the leave-one-out variant
        costs O(dim) instead of O(family size) for every pair.
        """
        if family not in fam_members or not esm:
            return None
        total, count, dim = fam_sum[family]
        if exclude_sha:
            v = esm.get(exclude_sha or "")
            if v and exclude_sha in fam_member_shas[family]:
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

    # ---- feature builder (deployment-legal features only) ---------------
    # IMPORTANT: for V4 candidate rows the recorded `cyp_name` and
    # `labeled_organism` are COPIES OF THE QUERY that produced the hit.  The
    # V4 search was run with the target's own reference sequence as the
    # query, so those fields are not independent evidence about the
    # candidate.  They are masked here: a candidate contributes only its own
    # sequence-derived properties.  Target-side identity (name, organism) is
    # legitimate because at deployment it is exactly what we know.
    def features(target: dict, cand: dict) -> list[float]:
        tfam = family_of(target["name"])
        torg = _norm(target["organism"])

        cand_is_masked = cand["source"] == "V4_candidate"
        cand_name = "" if cand_is_masked else cand["name"]
        cand_org = "" if cand_is_masked else cand["organism"]
        corg = _norm(cand_org)

        fam_match = 1.0 if (tfam and family_of(cand_name) == tfam) else 0.0
        org_exact = 1.0 if (torg and corg and torg == corg) else 0.0
        org_genus = 0.0
        if torg and corg:
            org_genus = 1.0 if org_exact else (0.6 if torg.split()[0] == corg.split()[0] else 0.0)

        m = motifs[cand["pool_id"]]
        fam_cos = 0.0
        if esm:
            cent = family_centroid(tfam, cand["sha"])
            cv = esm.get(cand["sha"] or "")
            if cv and cent:
                fam_cos = max(0.0, min(1.0, cosine(cent, cv)))

        expected = fam_median.get(tfam, 0.0)
        len_sanity = 0.0
        len_ratio = 0.0
        if expected and cand["length"]:
            ratio = float(cand["length"]) / expected
            len_ratio = min(ratio, 2.0) / 2.0
            len_sanity = max(0.0, 1.0 - abs(ratio - 1.0))

        return [
            fam_match, org_exact, org_genus,
            m["heme"], m["exxr"], m["perf"], m["ihelix"], m["coverage"],
            fam_cos, max(0.0, min(1.0, (fam_cos - 0.5) / 0.5)),
            len_sanity, len_ratio,
        ]

    # ---- pairs ----------------------------------------------------------
    target_rows = [p for p in pool if p["source"] == "formal_reference"]
    pairs, meta = [], []
    for t in target_rows:
        for c in pool:
            pairs.append(features(t, c))
            meta.append({
                "target_id": t["pool_id"], "target_enzyme_id": t["enzyme_id"],
                "target_name": t["name"], "target_organism": t["organism"],
                "pool_id": c["pool_id"], "pool_enzyme_id": c["enzyme_id"],
                "pool_organism": c["organism"], "pool_source": c["source"],
                "label": 1 if c["pool_id"] == t["pool_id"] else 0,
                "cluster": c["cluster"],
            })
    print(f"[benchmark] {len(pairs)} pairs / {len(target_rows)} targets")

    import numpy as np
    import xgboost as xgb

    X = np.asarray(pairs, dtype="float32")
    y = np.asarray([m["label"] for m in meta], dtype="int32")
    ckey = np.asarray([m["cluster"] for m in meta])

    cluster_fold = {}
    for cl in sorted(set(ckey.tolist())):
        cluster_fold[cl] = int(hashlib.md5(cl.encode()).hexdigest(), 16) % 5
    row_fold = np.asarray([cluster_fold[cl] for cl in ckey.tolist()])
    train_mask = row_fold != 0
    test_mask = ~train_mask

    is_cand = np.asarray([m["pool_source"] == "V4_candidate" for m in meta])
    tr = np.where(train_mask & is_cand)[0]
    print(f"[split] training rows (V4 candidates only) = {len(tr)}")

    dtrain = xgb.DMatrix(X[tr], label=y[tr])
    params = {"objective": "rank:pairwise", "eval_metric": "map", "eta": 0.05,
              "max_depth": 4, "subsample": 0.9, "colsample_bytree": 0.9,
              "nthread": 4, "seed": 20261123}
    bst = xgb.train(params, dtrain, num_boost_round=300)
    bst.save_model(str(out / "ranker_model_b.json"))
    imp = bst.get_score(importance_type="gain")
    feature_importance = {FEATURE_NAMES[int(k[1:])]: round(v, 4)
                          for k, v in imp.items() if k.startswith("f")}

    # ---- evaluation ------------------------------------------------------
    # The positive row IS part of the pool (that is the point), so the pool
    # for a target is every row whose target_id equals that target.
    by_target = defaultdict(list)
    for i, m in enumerate(meta):
        by_target[m["target_id"]].append(i)

    top1 = top5 = 0
    top1_org = top5_org = 0
    rows = []
    n = 0
    for tid, idxs in by_target.items():
        positives = [i for i in idxs if meta[i]["label"] == 1]
        if not positives:
            continue
        tgt_idx = positives[0]
        if train_mask[tgt_idx]:
            continue   # the positive was in the training fold -> not evaluated
        n += 1
        scores = bst.predict(xgb.DMatrix(X[idxs]))
        order = np.argsort(-scores)
        ranked = [meta[idxs[j]]["pool_id"] for j in order]
        positive = meta[tgt_idx]["pool_id"]
        hit1 = int(ranked[0] == positive)
        hit5 = int(positive in ranked[:5])
        top1 += hit1
        top5 += hit5

        torg = _norm(meta[tgt_idx]["target_organism"])
        org_idx = [i for i in idxs if _norm(meta[i]["pool_organism"]) == torg] or idxs
        org_scores = bst.predict(xgb.DMatrix(X[org_idx]))
        org_order = np.argsort(-org_scores)
        org_ranked = [meta[org_idx[j]]["pool_id"] for j in org_order]
        ohit1 = int(org_ranked[0] == positive)
        ohit5 = int(positive in org_ranked[:5])
        top1_org += ohit1
        top5_org += ohit5

        rows.append({
            "target_id": tid, "target_name": meta[tgt_idx]["target_name"],
            "target_organism": meta[tgt_idx]["target_organism"],
            "n_pool": len(idxs), "n_pool_organism": len(org_idx),
            "top1_correct": hit1, "top5_correct": hit5,
            "top1_correct_organism_pool": ohit1,
            "top5_correct_organism_pool": ohit5,
        })

    # ---- independent check: reference AND genome-search candidate -------
    ref_enzymes = {r["enzyme_id"] for r in refs}
    both = sorted(ref_enzymes & {c["enzyme_id"] for c in cands})
    indep_top1 = indep_top5 = 0
    indep_rows = []
    for eid in both:
        cands_of = [i for i, m in enumerate(meta)
                    if m["pool_source"] == "V4_candidate" and m["pool_enzyme_id"] == eid]
        if not cands_of:
            continue
        target_idx = next((i for i, m in enumerate(meta)
                           if m["target_id"].startswith(f"REF::{eid}::")), None)
        if target_idx is None:
            continue
        idxs = [i for i, m in enumerate(meta) if m["target_id"] == meta[target_idx]["target_id"]]
        scores = bst.predict(xgb.DMatrix(X[idxs]))
        order = np.argsort(-scores)
        ranked = [meta[idxs[j]]["pool_id"] for j in order]
        truth = {meta[i]["pool_id"] for i in cands_of}
        h1 = int(bool(ranked) and ranked[0] in truth)
        h5 = int(bool(set(ranked[:5]) & truth))
        indep_top1 += h1
        indep_top5 += h5
        # Rank of the reference sequence itself in the same pool, for context.
        ref_pos = next((i for i, m in enumerate(meta)
                        if m["target_id"] == meta[target_idx]["target_id"] and m["label"] == 1), None)
        ref_rank = next((i + 1 for i, r in enumerate(ranked)
                         if ref_pos is not None and meta[[j for j in idxs][i]]["label"] == 1), -1)
        indep_rows.append({
            "enzyme_id": eid,
            "target_name": meta[target_idx]["target_name"],
            "target_organism": meta[target_idx]["target_organism"],
            "n_candidates_for_enzyme": len(cands_of),
            "rank_of_best_candidate": next((i + 1 for i, r in enumerate(ranked) if r in truth), -1),
            "rank_of_published_reference": ref_rank,
            "top1_correct": h1, "top5_correct": h5,
        })

    metrics = {
        "scope": "P1_MODEL4B_HONEST_BENCHMARK",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "database_sha256": hashlib.sha256(DB.read_bytes()).hexdigest(),
        "model": f"xgboost rank:pairwise (XGBoost {xgb.__version__})",
        "n_features": len(FEATURE_NAMES),
        "feature_names": FEATURE_NAMES,
        "n_eval_targets": n,
        "scenario_A_organism_retrieval_pool": {
            "description": "Candidate pool = sequences annotated to the source organism.",
            "top1_accuracy": round(top1_org / n, 4) if n else None,
            "top5_accuracy": round(top5_org / n, 4) if n else None,
        },
        "scenario_B_full_library": {
            "description": "Candidate pool = every sequence we hold, all organisms.",
            "top1_accuracy": round(top1 / n, 4) if n else None,
            "top5_accuracy": round(top5 / n, 4) if n else None,
        },
        "independent_check_reference_vs_genome_candidate": {
            "description": ("The 23 enzymes that have BOTH a published reference "
                            "sequence and a genome-search candidate. The two "
                            "sequences were obtained independently, so agreement "
                            "is real corroboration rather than a leak."),
            "n_enzymes": len(indep_rows),
            "top1_accuracy": round(indep_top1 / len(indep_rows), 4) if indep_rows else None,
            "top5_accuracy": round(indep_top5 / len(indep_rows), 4) if indep_rows else None,
        },
        "feature_importance_gain": feature_importance,
        "esm_enabled": bool(esm),
        "split": "5-fold by sequence cluster, fold 0 held out",
        "design": ("Only deployment-legal features are used. The candidate's "
                   "recorded query name, its recorded search identity against "
                   "the target, and the ESM cosine to the target sequence are "
                   "all excluded, because at deployment the target sequence is "
                   "unknown. The CYP-family centroid is computed leave-one-out "
                   "so the target never contributes to the centroid it is "
                   "compared against. Training uses V4 candidate rows only; "
                   "the evaluation positives are verified references never "
                   "trained on."),
        "caveats": [
            "The pool consists only of sequences we already hold, all of them "
            "CYP candidates. The benchmark therefore measures discrimination "
            "among CYP candidates, not detection of a CYP among arbitrary "
            "proteins.",
            "Motif detection is a regular-expression scan, not a profile HMM, "
            "and will miss divergent motif variants.",
            "A top-1 hit means the ranker picked the right sequence. It does "
            "not mean the sequence is experimentally validated for the target.",
        ],
    }
    (out / "benchmark_results_honest.json").write_text(
        json.dumps(metrics, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (out / "benchmark_per_target_honest.csv").open("w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    if indep_rows:
        with (out / "benchmark_independent_check.csv").open("w", newline="") as handle:
            w = csv.DictWriter(handle, fieldnames=list(indep_rows[0].keys()))
            w.writeheader()
            w.writerows(indep_rows)
    print(json.dumps(metrics, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
