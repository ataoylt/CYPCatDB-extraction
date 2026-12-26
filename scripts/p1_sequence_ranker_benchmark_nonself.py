"""Model 4d — honest Artificial Missing Sequence Benchmark with non-self evidence.

This is the corrected version of the Model 4b benchmark.  The V4 candidate
table could not be used because its recorded `identity_pct` was measured
with the target's OWN published sequence as the query, which is exactly the
information a real recovery run does not have.

The evidence used here was produced on 192.168.18.156 by
`scripts/p1_run_nonself_homology.py`:

  * MMseqs2 searches with 816 queries that are NOT the target:
      ORTHOLOG_PROXY       a same-family reference from a different genus
      FAMILY_CONSENSUS_LOO the family consensus, leave-one-out
  * hmmsearch of the Pfam CYP clan profile PF00067, which is built from a
    generic CYP alignment and never touches the target.

Features (all available at deployment time)
--------------------------------------------
  target side : CYP family, organism, family median length
  candidate   : Pfam PF00067 domain score / E-value, conserved CYP motifs
                detected on its own sequence, its length, its ESM-2 embedding
  cross       : best non-self identity for this target (from the MMseqs2
                run above), ESM-2 cosine to the target's CYP-family
                reference centroid (leave-one-out)

Explicitly NOT used: the candidate's recorded query name, its recorded search
identity against the target (the leaky field), and the ESM cosine to the
target sequence (unknown at deployment).

Evaluation
----------
The positive is a verified reference sequence.  The pool is every sequence we
hold.  Training uses V4 candidate rows only; reference sequences are the
evaluation positives and are never trained on.  Folds are cluster-disjoint.

Usage
-----
    python scripts/p1_sequence_ranker_benchmark_nonself.py --use-esm
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import sqlite3
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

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
    "family_match",
    "organism_exact",
    "organism_genus",
    "pfam_has_hit",
    "pfam_score_scaled",
    "pfam_evalue_log",
    "motif_heme",
    "motif_exxr",
    "motif_perf",
    "motif_ihelix",
    "motif_coverage",
    "nonself_best_identity",
    "nonself_best_bitscore_scaled",
    "nonself_hit_count_scaled",
    "esm_family_cosine",
    "length_sanity",
    "length_ratio",
    "target_organism_in_candidate",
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
    import numpy as np
    if not cache.exists():
        return {}
    data = np.load(cache, allow_pickle=True)
    return {k: data[k].tolist() for k in data.files}


def load_pfam(path: Path) -> dict:
    """target_id -> (score, evalue, bitscore)."""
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
            score = float(p[idx["hmm_score"]]) if p[idx["hmm_score"]] else 0.0
            ev = float(p[idx["evalue"]]) if p[idx["evalue"]] else 1.0
            bs = float(p[idx["bitscore"]]) if p[idx["bitscore"]] else 0.0
            prev = out.get(tid)
            if prev is None or score > prev[0]:
                out[tid] = (score, ev, bs)
    return out


def load_nonself(path: Path) -> dict:
    """(target_enzyme_id, query_type) -> list of (identity, bitscore, hit_id)."""
    out = defaultdict(list)
    if not path.exists():
        return out
    with path.open() as handle:
        for line in handle:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            qid = p[0]
            hit = p[1]
            ident = float(p[2]) if p[2] else 0.0
            bits = float(p[4]) if p[4] else 0.0
            # query id format: Q00000|ENZ_0032|ORTHOLOG_PROXY
            parts = qid.split("|")
            if len(parts) < 3:
                continue
            target_eid = parts[1]
            qtype = parts[2]
            out[(target_eid, qtype)].append((ident, bits, hit))
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--use-esm", action="store_true")
    ap.add_argument("--esm-cache", default=str(ROOT / "work/esm_cache/esm2_t12_35M.npz"))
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
    print(f"[data] references={len(refs)} candidates={len(cands)}")

    esm = load_esm_cached(Path(args.esm_cache)) if args.use_esm else {}
    pfam_ref = load_pfam(HITS_DIR / "pfam_hits_references.tsv")
    pfam_cand = load_pfam(HITS_DIR / "pfam_hits_candidates.tsv")
    nonself_ref = load_nonself(HITS_DIR / "nonself_hits.tsv")
    nonself_cand = load_nonself(HITS_DIR / "nonself_hits_candidates.tsv")
    print(f"[evidence] pfam ref={len(pfam_ref)} cand={len(pfam_cand)}; "
          f"nonself ref-groups={len(nonself_ref)} cand-groups={len(nonself_cand)}")

    # ---- pool ------------------------------------------------------------
    pool = []
    for r in refs:
        pool.append({
            "pool_id": f"REF::{r['enzyme_id']}::{(r['sequence_sha256'] or '')[:12]}",
            "enzyme_id": r["enzyme_id"], "name": r["frozen_cyp_name"],
            "organism": r["organism"], "length": r["aa_length"],
            "sha": r["sequence_sha256"], "seq": r["protein_sequence"],
            "cluster": f"REF::{(r['sequence_sha256'] or '')[:12]}",
            "source": "formal_reference", "pfam": pfam_ref,
            "nonself": nonself_ref,
        })
    for c in cands:
        pool.append({
            "pool_id": f"CAND::{c['candidate_sequence_id']}",
            "enzyme_id": c["enzyme_id"], "name": "",
            "organism": "",                       # masked: copies the query
            "length": c["sequence_length"],
            "sha": c["protein_sequence_sha256"], "seq": c["protein_sequence"],
            "cluster": c["sequence_cluster_sha1"] or c["candidate_sequence_id"],
            "source": "V4_candidate", "pfam": pfam_cand,
            "nonself": nonself_cand,
        })
    print(f"[pool] {len(pool)} sequences")

    motifs = {p["pool_id"]: motif_features(p["seq"]) for p in pool}

    fam_members = defaultdict(list)
    for p in pool:
        f = family_of(p["name"])
        if f:
            fam_members[f].append(p)

    fam_len = defaultdict(list)
    for f, members in fam_members.items():
        fam_len[f] = [int(m["length"]) for m in members if m["length"]]
    fam_median = {f: sorted(v)[len(v) // 2] for f, v in fam_len.items() if v}

    fam_sum, fam_shas = {}, defaultdict(set)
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
                fam_shas[f].add(m["sha"])
            if count:
                fam_sum[f] = (total, count, dim)

    def family_centroid(family: str, exclude_sha: str):
        if family not in fam_sum:
            return None
        total, count, dim = fam_sum[family]
        v = esm.get(exclude_sha or "")
        if v and exclude_sha in fam_shas[family]:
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

    # ---- features ---------------------------------------------------------
    def features(target: dict, cand: dict) -> list[float]:
        tfam = family_of(target["name"])
        torg = _norm(target["organism"])

        # CRITICAL: the candidate's recorded name/organism are copies of the
        # query that produced the row, so they are masked.  The reference
        # rows are masked in exactly the same way.
        #
        # Masking only the candidates creates a train/serve asymmetry: every
        # training row (a V4 candidate) would carry family_match = 0 and
        # organism_exact = 0, while the evaluation positive (a reference)
        # carries family_match = 1.  The model then learns "identity match
        # predicts a NEGATIVE" and the positive can never rank first, which
        # is why the full-library scenario scored exactly 0.
        #
        # Masking BOTH sides removes the asymmetry: identity agreement is
        # then simply unavailable at deployment time, which is the truth.
        cand_name = ""
        cand_org = ""
        corg = _norm(cand_org)

        fam_match = 0.0
        org_exact = 0.0
        org_genus = 0.0

        m = motifs[cand["pool_id"]]
        pf = cand["pfam"].get(cand["pool_id"])
        if pf:
            pfam_has, pfam_score, pfam_ev, pfam_bits = 1.0, pf[0], pf[1], pf[2]
        else:
            pfam_has, pfam_score, pfam_ev, pfam_bits = 0.0, 0.0, 1.0, 0.0
        pfam_score_scaled = min(pfam_score / 100.0, 1.0)
        pfam_ev_log = max(0.0, min(1.0, (-__import__("math").log10(max(pfam_ev, 1e-300))) / 100.0))

        # Best non-self homology for this target against this candidate.
        tkey = target["enzyme_id"]
        hits = cand["nonself"].get((tkey, "ORTHOLOG_PROXY"), []) + \
            cand["nonself"].get((tkey, "FAMILY_CONSENSUS_LOO"), [])
        if hits:
            best_ident = max(h[0] for h in hits)
            best_bits = max(h[1] for h in hits)
            n_hits = len(hits)
        else:
            best_ident = best_bits = 0.0
            n_hits = 0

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

        # The target's own identity IS known at deployment time, so it is
        # legitimate to compare the candidate's species against it.
        # The candidate's species label is the problem: in the V4 table it is
        # a copy of the query.  For reference rows it is the publication's
        # own statement and is independent, so it is used there; for V4
        # candidate rows it is masked.  To keep train and serve symmetric the
        # species signal is instead carried by the non-self homology hits,
        # which are computed on both sides identically.
        target_organism_in_candidate = 0.0
        if torg and cand["source"] == "formal_reference" and corg:
            target_organism_in_candidate = 1.0 if torg == corg else (
                0.6 if torg.split()[0] == corg.split()[0] else 0.0)

        return [
            fam_match, org_exact, org_genus,
            pfam_has, pfam_score_scaled, pfam_ev_log,
            m["heme"], m["exxr"], m["perf"], m["ihelix"], m["coverage"],
            best_ident, min(best_bits / 500.0, 1.0), min(n_hits / 20.0, 1.0),
            fam_cos, len_sanity, len_ratio,
            target_organism_in_candidate,
        ]

    # ---- pairs -------------------------------------------------------------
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

    is_cand = np.asarray([m["pool_source"] == "V4_candidate" for m in meta])
    tr = np.where(train_mask & is_cand)[0]
    print(f"[split] training rows (V4 candidates only) = {len(tr)}")

    dtrain = xgb.DMatrix(X[tr], label=y[tr])
    params = {"objective": "rank:pairwise", "eval_metric": "map", "eta": 0.05,
              "max_depth": 4, "subsample": 0.9, "colsample_bytree": 0.9,
              "nthread": 8, "seed": 20261123}
    bst = xgb.train(params, dtrain, num_boost_round=300)
    bst.save_model(str(out / "ranker_model_nonself.json"))
    imp = bst.get_score(importance_type="gain")
    feature_importance = {FEATURE_NAMES[int(k[1:])]: round(v, 4)
                          for k, v in imp.items() if k.startswith("f")}

    # ---- evaluation ---------------------------------------------------------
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
            continue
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

    metrics = {
        "scope": "P1_MODEL4D_NONSELF_HONEST_BENCHMARK",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "database_sha256": hashlib.sha256(DB.read_bytes()).hexdigest(),
        "model": f"xgboost rank:pairwise (XGBoost {xgb.__version__})",
        "evidence_source": "192.168.18.156 (MMseqs2 + hmmsearch PF00067)",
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
        "feature_importance_gain": feature_importance,
        "esm_enabled": bool(esm),
        "split": "5-fold by sequence cluster, fold 0 held out",
        "design": ("Every feature is computable at deployment time. The homology "
                   "features come from searches run with queries that are NOT "
                   "the target: a same-family ortholog proxy from a different "
                   "genus, a leave-one-out family consensus, and the Pfam CYP "
                   "clan profile PF00067. The candidate's recorded query name "
                   "and its recorded search identity against the target are "
                   "excluded, as is the ESM cosine to the target sequence. "
                   "Training uses V4 candidate rows only; the evaluation "
                   "positives are verified references never trained on."),
        "caveats": [
            "The pool consists only of sequences we already hold, all CYP "
            "candidates. The benchmark measures discrimination among CYP "
            "candidates, not detection of a CYP among arbitrary proteins.",
            "Motif detection is a regular-expression scan, not a profile HMM.",
            "A top-1 hit means the ranker picked the right sequence. It does "
            "not mean the sequence is experimentally validated for the target.",
        ],
    }
    (out / "benchmark_results_nonself.json").write_text(
        json.dumps(metrics, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (out / "benchmark_per_target_nonself.csv").open("w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(metrics, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
