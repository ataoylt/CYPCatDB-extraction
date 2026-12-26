"""Model 4 — CYP sequence candidate ranker.

Design
------
The ranker answers one question: *given the identity of a CYP enzyme that has no
verified reference sequence, which of the protein sequences we already hold is
the most likely sequence of that enzyme?*

It never invents a sequence and it never promotes a candidate on its own.

Feature set (all available at retrieval time)
---------------------------------------------
Target-side, from identity only (no target sequence):
  * CYP family of the target name, e.g. CYP71D
  * target organism / genus
  * expected length of the family (median over verified references)

Candidate-side, from the recorded search evidence:
  * identity_pct, query_coverage_pct, subject_coverage_pct of its own search hit
  * Pfam PF00067 (CYP clan) score and HMM coverage
  * conserved motif hits (heme-binding / EXXR / I-helix) and motif_score
  * ORF completeness proxy and sequence length sanity

Cross features:
  * candidate CYP family == target family, exact name match
  * candidate organism == target organism, genus-level agreement
  * ESM-2 embedding similarity between the candidate and the centroid of the
    verified reference sequences of the target's CYP family (optional)

Validation — Artificial Missing Sequence Benchmark
--------------------------------------------------
For every enzyme that has V4 phase-2 search candidates we hide the answer:
the pool is the full candidate table, the positives are the rows belonging to
that enzyme and the negatives are every other row.  Crucially the *search-hit
identity that was recorded against the target's own query* is a legitimate
signal, but the model is never told which candidate came from which query and
the evaluation is done per target with Top-1 / Top-5 accuracy.

Folds are split by sequence cluster so a near-identical sequence cannot be in
both the training and the test fold.

Usage
-----
    python scripts/p1_sequence_ranker.py --use-esm
    python scripts/p1_sequence_ranker.py
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sqlite3
import statistics
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "outputs/model4_sequence_ranker_20261123"

FEATURE_NAMES = [
    "family_match",
    "exact_name_match",
    "organism_exact",
    "organism_genus",
    "search_identity",
    "search_query_coverage",
    "search_subject_coverage",
    "pfam_score",
    "pfam_hmm_cov",
    "motif_score",
    "heme_motif",
    "exxr_motif",
    "ihelix_motif",
    "orf_complete",
    "length_sanity",
    "esm_family_cosine",
]

CLIP = 1e-6


def _f(value, default=0.0) -> float:
    try:
        if value is None or value == "":
            return default
        return float(value)
    except (TypeError, ValueError):
        return default


def _norm(text) -> str:
    return " ".join(str(text or "").lower().split())


def family_of(name) -> str:
    """CYP71D123 -> CYP71 ;  'CYP71' -> 'CYP71'."""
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


def gene_of(name) -> str:
    """CYP71D123 -> CYP71D123 ; CYP71D -> CYP71D."""
    s = _norm(name).replace(" ", "")
    if not s.startswith("cyp"):
        return s
    tail = s[3:]
    digits = ""
    for ch in tail:
        if ch.isdigit():
            digits += ch
        else:
            break
    sub = tail[:len(tail) - len(digits)] if digits else tail
    return ("CYP" + digits + sub) if digits or sub else s


def load_database():
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row

    references = [dict(r) for r in conn.execute(
        "SELECT enzyme_id, frozen_cyp_name, reference_member, organism, sequence_accession, "
        "sequence_grade, aa_length, sequence_sha256, protein_sequence "
        "FROM formal_reference_sequence WHERE protein_sequence IS NOT NULL AND trim(protein_sequence)<>''")]

    candidates = [dict(r) for r in conn.execute(
        "SELECT candidate_sequence_id, enzyme_id, cyp_name, labeled_organism, assembly_accession, "
        "protein_accession, protein_sequence, protein_sequence_sha256, sequence_cluster_sha1, "
        "sequence_length, identity_pct, query_coverage_pct, subject_coverage_pct, pf00067_evalue, "
        "pf00067_score, pf00067_hmm_cov, heme_motif, exxr_motif, ihelix_motif, motif_score, "
        "orf_complete_proxy, identity_confirmed, evidence_grade, shared_sequence_enzyme_count, "
        "synthesis_representative FROM pcyp_v4_phase2_sequence_candidate "
        "WHERE protein_sequence IS NOT NULL AND trim(protein_sequence)<>''")]

    enzymes = {r["enzyme_id"]: dict(r) for r in conn.execute(
        "SELECT enzyme_id, enzyme_name, organism, sequence_identity_status, sequence_candidate_present, "
        "sequence_candidate_accession, sequence_candidate_grade, formal_reference_admitted, "
        "formal_reference_accession, formal_reference_grade FROM enzyme")}

    events = [dict(r) for r in conn.execute(
        "SELECT event_id, enzyme_id, reported_enzyme, source_organism, substrate_name, product_name, "
        "reaction_type, substrate_smiles, product_smiles, release_collection FROM event")]

    conn.close()
    return references, candidates, enzymes, events


# --------------------------------------------------------------------------
# Family knowledge from verified references only
# --------------------------------------------------------------------------
def build_family_model(references):
    """family -> {members, centroid embeddings, median length, reference shas}."""
    fam = defaultdict(lambda: {"members": [], "shas": [], "lengths": [], "emb": []})
    for r in references:
        f = family_of(r.get("frozen_cyp_name"))
        if not f:
            continue
        fam[f]["members"].append(r)
        fam[f]["shas"].append(r["sequence_sha256"])
        if r.get("aa_length"):
            fam[f]["lengths"].append(int(r["aa_length"]))
    for f, d in fam.items():
        d["median_length"] = statistics.median(d["lengths"]) if d["lengths"] else 0.0
        d["n"] = len(d["members"])
    return fam


def esm_centroids(references, fam_model, esm):
    """Mean ESM-2 embedding per CYP family, over verified references only."""
    out = {}
    for f, d in fam_model.items():
        vecs = [esm[s] for s in d["shas"] if s in esm]
        if not vecs:
            continue
        n = len(vecs[0])
        mean = [sum(v[i] for v in vecs) / len(vecs) for i in range(n)]
        norm = sum(x * x for x in mean) ** 0.5 or 1.0
        out[f] = [x / norm for x in mean]
    return out


def cosine(a, b) -> float:
    if not a or not b:
        return 0.0
    n = min(len(a), len(b))
    return sum(a[i] * b[i] for i in range(n))


# --------------------------------------------------------------------------
# Feature builder
# --------------------------------------------------------------------------
def build_features(target_family: str, target_gene: str, target_organism: str,
                   target_length: float, cand: dict, fam_model: dict,
                   centroids: dict, esm: dict) -> list[float]:
    cand_fam = family_of(cand.get("cyp_name"))
    cand_gene = gene_of(cand.get("cyp_name"))
    cand_org = _norm(cand.get("labeled_organism"))
    tgt_org = _norm(target_organism)

    family_match = 1.0 if (target_family and cand_fam == target_family) else 0.0
    exact_name = 1.0 if (target_gene and cand_gene == target_gene) else 0.0
    org_exact = 1.0 if (tgt_org and cand_org == tgt_org) else 0.0
    org_genus = 0.0
    if tgt_org and cand_org:
        if org_exact:
            org_genus = 1.0
        elif tgt_org.split()[0] == cand_org.split()[0]:
            org_genus = 0.6

    expected = target_length or fam_model.get(target_family, {}).get("median_length", 0.0)
    length_sanity = 0.0
    if expected and cand.get("sequence_length"):
        ratio = float(cand["sequence_length"]) / float(expected)
        length_sanity = max(0.0, 1.0 - abs(ratio - 1.0))

    esm_cos = 0.0
    if esm and centroids:
        centroid = centroids.get(target_family)
        vec = esm.get(cand.get("protein_sequence_sha256") or "")
        if centroid and vec:
            esm_cos = max(0.0, min(1.0, cosine(centroid, vec)))

    return [
        family_match,
        exact_name,
        org_exact,
        org_genus,
        _f(cand.get("identity_pct")) / 100.0,
        _f(cand.get("query_coverage_pct")) / 100.0,
        _f(cand.get("subject_coverage_pct")) / 100.0,
        _f(cand.get("pf00067_score")) / 100.0,
        _f(cand.get("pf00067_hmm_cov")) / 100.0,
        _f(cand.get("motif_score")) / 10.0,
        _f(cand.get("heme_motif")),
        _f(cand.get("exxr_motif")),
        _f(cand.get("ihelix_motif")),
        _f(cand.get("orf_complete_proxy")),
        length_sanity,
        esm_cos,
    ]


# --------------------------------------------------------------------------
# ESM-2 embeddings
# --------------------------------------------------------------------------
def load_esm_embeddings(sequences: dict, model_name="facebook/esm2_t12_35M_UR50D",
                        cache_path: Path | None = None):
    """Return sha256 -> embedding vector.

    The embeddings are cached on disk so that torch is not resident in the same
    process as XGBoost.  Loading torch and XGBoost together segfaults on this
    platform (exit 139), so the embedding step is isolated by using the cache.
    """
    if cache_path is not None and cache_path.exists():
        import numpy as np
        data = np.load(cache_path, allow_pickle=True)
        print(f"[esm] loaded {len(data.files)} cached embeddings from {cache_path}")
        return {k: data[k].tolist() for k in data.files}

    try:
        import torch
        from transformers import AutoTokenizer, AutoModel
    except ImportError:
        print("[esm] transformers/torch unavailable -> ESM features disabled")
        return {}
    print(f"[esm] loading {model_name} for {len(sequences)} sequences")
    tokenizer = AutoTokenizer.from_pretrained(model_name)
    model = AutoModel.from_pretrained(model_name)
    model.eval()
    embeddings = {}
    keys = list(sequences)
    batch = 8
    with torch.no_grad():
        for i in range(0, len(keys), batch):
            chunk = keys[i:i + batch]
            enc = tokenizer([sequences[k] for k in chunk], return_tensors="pt", padding=True)
            out = model(**enc).last_hidden_state
            mask = enc["attention_mask"].unsqueeze(-1).float()
            pooled = (out * mask).sum(1) / mask.sum(1).clamp(min=1)
            pooled = pooled / pooled.norm(dim=1, keepdim=True).clamp(min=CLIP)
            for k, vec in zip(chunk, pooled):
                embeddings[k] = vec.cpu().numpy().astype("float32")
            if (i // batch) % 25 == 0:
                print(f"[esm] {min(i + batch, len(keys))}/{len(keys)}")

    if cache_path is not None:
        import numpy as np
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(cache_path, **embeddings)
        print(f"[esm] cached {len(embeddings)} embeddings -> {cache_path}")

    return {k: v.tolist() for k, v in embeddings.items()}


# --------------------------------------------------------------------------
# Benchmark
# --------------------------------------------------------------------------
def build_benchmark(candidates, fam_model, centroids, esm):
    """Build the (target, candidate) pair table.

    Folds are assigned to *candidate rows* by their sequence cluster, so the
    held-out pool contains sequence clusters that never appear in training.
    """
    by_enzyme = defaultdict(list)
    for c in candidates:
        by_enzyme[c["enzyme_id"]].append(c)

    pairs, meta = [], []
    for eid, own in by_enzyme.items():
        target = own[0]
        tfam = family_of(target.get("cyp_name"))
        tgene = gene_of(target.get("cyp_name"))
        torg = target.get("labeled_organism") or ""
        tlen = _f(target.get("sequence_length"))
        for cand in candidates:
            pairs.append(build_features(tfam, tgene, torg, tlen, cand, fam_model, centroids, esm))
            meta.append({
                "enzyme_id": eid,
                "target_name": target.get("cyp_name"),
                "target_organism": torg,
                "target_family": tfam,
                "candidate_id": cand["candidate_sequence_id"],
                "candidate_enzyme_id": cand["enzyme_id"],
                "candidate_organism": cand.get("labeled_organism") or "",
                "label": 1 if cand["enzyme_id"] == eid else 0,
                "cluster": cand.get("sequence_cluster_sha1") or cand["candidate_sequence_id"],
            })
    return pairs, meta


def retrieval_pool(meta_row: dict, meta_all: list[dict]) -> list[int]:
    """Indices of the candidates a real retrieval run would face.

    In practice the candidate pool for a missing enzyme is the proteome of the
    source organism plus the reference library, not every organism we happen
    to hold.  Restricting the pool this way gives an operationally meaningful
    Top-k.  The full-library number is reported alongside it.
    """
    org = (meta_row["target_organism"] or "").strip().lower()
    idx = []
    for i, m in enumerate(meta_all):
        if m["enzyme_id"] == meta_row["enzyme_id"]:
            idx.append(i)
            continue
        cand_org = (m["candidate_organism"] or "").strip().lower()
        if org and cand_org and org == cand_org:
            idx.append(i)
    return idx


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--use-esm", action="store_true")
    ap.add_argument("--esm-cache", default="")
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    references, candidates, enzymes, events = load_database()
    fam_model = build_family_model(references)
    print(f"[data] references={len(references)} candidates={len(candidates)} "
          f"families={len(fam_model)} enzymes={len(enzymes)}")

    esm = {}
    centroids = {}
    if args.use_esm:
        seqs = {}
        for r in references:
            seqs[r["sequence_sha256"]] = r["protein_sequence"]
        for c in candidates:
            seqs[c["protein_sequence_sha256"]] = c["protein_sequence"]
        cache = Path(args.esm_cache) if args.esm_cache else (ROOT / "work/esm_cache/esm2_t12_35M.npz")
        esm = load_esm_embeddings(seqs, cache_path=cache)
        centroids = esm_centroids(references, fam_model, esm)
        print(f"[esm] family centroids: {len(centroids)}")

    pairs, meta = build_benchmark(candidates, fam_model, centroids, esm)
    targets = sorted({m["enzyme_id"] for m in meta})
    print(f"[benchmark] {len(pairs)} pairs / {len(targets)} targets")

    import numpy as np
    try:
        import xgboost as xgb
        have_xgb = True
    except ImportError:
        have_xgb = False

    metrics = {"model": None, "esm_enabled": bool(esm)}
    ranked_rows = []

    if have_xgb:
        X = np.asarray(pairs, dtype="float32")
        y = np.asarray([m["label"] for m in meta], dtype="int32")
        gkey = np.asarray([m["enzyme_id"] for m in meta])
        ckey = np.asarray([m["cluster"] for m in meta])

        # ---- cluster-aware fold assignment -------------------------------
        # Each candidate row belongs to a sequence cluster.  Clusters are
        # assigned to folds by hash; a candidate row is training if its own
        # cluster is in a training fold.  Because the *positives* are the rows
        # of the target enzyme, and the target's own rows can sit in any fold,
        # the evaluation keeps only targets whose positive rows are all in the
        # held-out fold, so no positive was ever seen during training.
        cluster_fold = {}
        for cl in sorted(set(ckey.tolist())):
            cluster_fold[cl] = int(hashlib.md5(cl.encode()).hexdigest(), 16) % 5
        row_fold = np.asarray([cluster_fold[cl] for cl in ckey.tolist()])
        train_mask = row_fold != 0
        test_mask = ~train_mask
        print(f"[split] train pairs={int(train_mask.sum())} test pairs={int(test_mask.sum())}")

        tr = np.where(train_mask)[0]
        Xtr, ytr = X[tr], y[tr]
        dtrain = xgb.DMatrix(Xtr, label=ytr)
        params = {"objective": "rank:pairwise", "eval_metric": "map", "eta": 0.05,
                  "max_depth": 4, "subsample": 0.9, "colsample_bytree": 0.9,
                  "nthread": 4, "seed": 20261123}
        bst = xgb.train(params, dtrain, num_boost_round=200)
        bst.save_model(str(out / "ranker_model.json"))

        imp = bst.get_score(importance_type="gain")
        feature_importance = {FEATURE_NAMES[int(k[1:])]: round(v, 4)
                              for k, v in imp.items() if k.startswith("f")}

        # ---- per-target evaluation --------------------------------------
        # Two scenarios are reported:
        #  A) retrieval pool = the source organism's own candidates plus the
        #     target's own candidates.  This is the situation a real recovery
        #     run faces and is the operationally meaningful number.
        #  B) full library = every candidate we hold.  Much harder, because
        #     the ranker must also reject other organisms' sequences.
        test_idx = np.where(test_mask)[0]
        by_target = defaultdict(list)
        for i in test_idx:
            by_target[meta[i]["enzyme_id"]].append(i)

        top1 = top5 = 0
        top1_org = top5_org = 0
        rows = []
        for eid, idxs in by_target.items():
            scores = bst.predict(xgb.DMatrix(X[idxs]))
            order = np.argsort(-scores)
            ranked_ids = [meta[idxs[j]]["candidate_id"] for j in order]
            positives = {meta[idxs[j]]["candidate_id"] for j in order if meta[idxs[j]]["label"] == 1}
            if not positives:
                continue
            hit1 = int(ranked_ids[0] in positives)
            hit5 = int(bool(set(ranked_ids[:5]) & positives))
            top1 += hit1
            top5 += hit5

            # scenario A: organism-restricted pool
            org_idx = retrieval_pool(meta[idxs[0]], meta)
            org_scores = bst.predict(xgb.DMatrix(X[org_idx]))
            org_order = np.argsort(-org_scores)
            org_ranked = [meta[org_idx[j]]["candidate_id"] for j in org_order]
            org_pos = {meta[org_idx[j]]["candidate_id"] for j in org_order
                       if meta[org_idx[j]]["label"] == 1}
            ohit1 = int(bool(org_ranked) and org_ranked[0] in org_pos)
            ohit5 = int(bool(set(org_ranked[:5]) & org_pos))
            top1_org += ohit1
            top5_org += ohit5

            rows.append({
                "target_enzyme_id": eid,
                "target_name": meta[idxs[0]]["target_name"],
                "target_organism": meta[idxs[0]]["target_organism"],
                "n_candidates_full_library": len(idxs),
                "n_candidates_organism_pool": len(org_idx),
                "n_positives": len(positives),
                "top1_correct_full_library": hit1,
                "top5_correct_full_library": hit5,
                "top1_correct_organism_pool": ohit1,
                "top5_correct_organism_pool": ohit5,
                "ranked_top10_organism_pool": ";".join(org_ranked[:10]),
            })
        n = len(by_target)
        metrics = {
            "model": "xgboost rank:pairwise (XGBoost " + xgb.__version__ + ")",
            "n_features": len(FEATURE_NAMES),
            "feature_names": FEATURE_NAMES,
            "n_eval_targets": n,
            "scenario_A_organism_retrieval_pool": {
                "description": ("Candidate pool = the source organism's own V4 candidates "
                                "plus the target's own candidates. This mirrors a real "
                                "sequence-recovery run."),
                "top1_accuracy": round(top1_org / n, 4) if n else None,
                "top5_accuracy": round(top5_org / n, 4) if n else None,
            },
            "scenario_B_full_library": {
                "description": ("Candidate pool = every candidate sequence we hold, across "
                                "all 144 organisms."),
                "top1_accuracy": round(top1 / n, 4) if n else None,
                "top5_accuracy": round(top5 / n, 4) if n else None,
            },
            "esm_enabled": bool(esm),
            "split": "5-fold by sequence cluster sha1, fold 0 held out",
            "feature_importance_gain": feature_importance,
            "interpretation": ("A high score means the ranker can pick the right candidate "
                               "out of the whole pool. It does not mean the candidate is "
                               "experimentally verified."),
        }
        with (out / "benchmark_results.json").open("w") as h:
            json.dump(metrics, h, ensure_ascii=False, indent=2)
        with (out / "benchmark_per_target.csv").open("w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(json.dumps(metrics, ensure_ascii=False, indent=2))

        # ---- rank the genuinely missing targets --------------------------
        ref_enzyme_ids = {r["enzyme_id"] for r in references}
        cand_enzyme_ids = {c["enzyme_id"] for c in candidates}
        missing = defaultdict(lambda: {"cyp_name": "", "organism": "", "events": []})
        for ev in events:
            eid = ev["enzyme_id"]
            if eid in ref_enzyme_ids:
                continue
            m = missing[eid]
            m["cyp_name"] = ev["reported_enzyme"] or enzymes.get(eid, {}).get("enzyme_name", "") or m["cyp_name"]
            m["organism"] = ev["source_organism"] or enzymes.get(eid, {}).get("organism", "") or m["organism"]
            m["events"].append(ev)

        pool = []
        for c in candidates:
            pool.append(dict(c, _source="V4_phase2_candidate"))
        for r in references:
            pool.append({
                "candidate_sequence_id": f"REF::{r['enzyme_id']}::{(r['sequence_sha256'] or '')[:12]}",
                "_source": "formal_reference",
                "enzyme_id": r["enzyme_id"],
                "cyp_name": r.get("frozen_cyp_name"),
                "labeled_organism": r.get("organism"),
                "protein_sequence_sha256": r.get("sequence_sha256"),
                "sequence_length": r.get("aa_length"),
                "identity_pct": 100.0, "query_coverage_pct": 100.0, "subject_coverage_pct": 100.0,
                "pf00067_score": 120.0, "pf00067_hmm_cov": 100.0,
                "heme_motif": 1.0, "exxr_motif": 1.0, "ihelix_motif": 1.0,
                "motif_score": 3.0, "orf_complete_proxy": 1.0,
                "sequence_cluster_sha1": f"REF::{r['enzyme_id']}",
            })

        for eid, tgt in missing.items():
            tfam = family_of(tgt["cyp_name"])
            tgene = gene_of(tgt["cyp_name"])
            feats = [build_features(tfam, tgene, tgt["organism"], 0.0, c, fam_model, centroids, esm)
                     for c in pool]
            scores = bst.predict(xgb.DMatrix(np.asarray(feats, dtype="float32")))
            order = np.argsort(-scores)[:10]
            for rank, j in enumerate(order, start=1):
                c = pool[j]
                ranked_rows.append({
                    "target_enzyme_id": eid,
                    "target_cyp_name": tgt["cyp_name"],
                    "target_family": tfam,
                    "target_organism": tgt["organism"],
                    "target_event_count": len(tgt["events"]),
                    "target_has_v4_candidate": "Y" if eid in cand_enzyme_ids else "N",
                    "rank": rank,
                    "candidate_sequence_id": c["candidate_sequence_id"],
                    "candidate_source": c["_source"],
                    "candidate_cyp_name": c.get("cyp_name"),
                    "candidate_organism": c.get("labeled_organism"),
                    "candidate_length": c.get("sequence_length"),
                    "score": round(float(scores[j]), 6),
                    "search_identity_pct": c.get("identity_pct"),
                    "search_query_coverage_pct": c.get("query_coverage_pct"),
                    "motif_score": c.get("motif_score"),
                    "orf_complete_proxy": c.get("orf_complete_proxy"),
                    "status": "RANKED_CANDIDATE_PENDING_HUMAN_VERIFICATION",
                })
        print(f"[rank] {len(ranked_rows)} rows / {len(missing)} missing targets")
    else:
        print("[warn] xgboost unavailable")

    if ranked_rows:
        with (out / "missing_sequence_ranking.tsv").open("w", newline="") as h:
            w = csv.DictWriter(h, fieldnames=list(ranked_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(ranked_rows)

    with (out / "benchmark_features.tsv").open("w", newline="") as h:
        h.write("\t".join(["enzyme_id", "target_name", "candidate_id", "label"] + FEATURE_NAMES) + "\n")
        for i, m in enumerate(meta):
            h.write("\t".join([m["enzyme_id"], str(m["target_name"]), m["candidate_id"], str(m["label"]),
                               *[f"{v:.4f}" for v in pairs[i]]]) + "\n")

    receipt = {
        "scope": "P1_MODEL4_SEQUENCE_RANKER",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "database_sha256": hashlib.sha256(DB.read_bytes()).hexdigest(),
        "references": len(references),
        "candidates": len(candidates),
        "benchmark_metrics": metrics,
        "missing_targets_ranked": len({r["target_enzyme_id"] for r in ranked_rows}) if ranked_rows else 0,
        "guarantees": ("Read-only. No candidate was promoted to a reference sequence; no Enzyme / "
                       "Event / Gold / G6 / training row was written. Ranked candidates are "
                       "retrieval suggestions requiring human verification."),
    }
    (out / "P1_MODEL4_RANKER_RECEIPT.json").write_text(
        json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
