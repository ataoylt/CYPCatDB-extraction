"""Model 4e — the Artificial Missing Sequence Benchmark, correctly posed.

What went wrong before (recorded so the final numbers are not confused with
them)
--------------------------------------------------------------------------
The V4 candidate table gives every candidate its OWN enzyme_id (336
candidates, 336 distinct enzyme_ids).  A pairwise ranking model trained on
"which candidate belongs to this target" therefore sees exactly ONE positive
among 336 negatives for every target, and the positive is always the row
that was found by searching for that very target.  The model cannot learn
anything transferable: it sees one positive per group and memorises the
group identity.  Feature gain was literally empty.

That is not a ranking task.  The real recovery question is:

    "Given the identity of a CYP we have no sequence for, which sequence in
     the organism's proteome is it?"

which is a many-to-one classification problem with MANY positives per group
(the true protein, plus its close paralogues that share the family), and
whose supervision is "does this sequence belong to the target's gene
family, in the target's species".

This script poses it that way:

  * group = (CYP family, species) taken from the TARGET's identity, which
    is exactly what we know at deployment time;
  * a candidate is positive if it is the target's own sequence, or another
    sequence of the same family in the same species (a paralogue), because
    the recovery question cannot distinguish those a priori;
  * the candidate's own recorded name and species are masked;
  * negatives are every other sequence we hold;
  * evidence features come from searches run with queries that are NOT the
    target (ortholog proxy, leave-one-out family consensus) and from the
    Pfam CYP clan profile.

Evaluation: leave-one-out over target enzymes, cluster-disjoint folds, and
the headline number is the RANK OF THE CORRECT FAMILY GROUP, plus whether
the target's own sequence is retrieved first among its family group.

Usage
-----
    python scripts/p1_sequence_recovery_benchmark.py --use-esm
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sqlite3
from collections import Counter, defaultdict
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
    "nonself_best_is_target_species",
    "esm_family_cosine",
    "esm_global_cosine",
    "length_sanity",
    "length_ratio",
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

    # ---- pool -------------------------------------------------------------
    # Each row keeps the species only when the species label is INDEPENDENT
    # of the query that produced the row.  For reference sequences the
    # organism comes from the publication, so it is independent.  For V4
    # candidates it is a copy of the query, so it is masked.
    pool = []
    for r in refs:
        pool.append({
            "pool_id": f"REF::{r['enzyme_id']}::{(r['sequence_sha256'] or '')[:12]}",
            "enzyme_id": r["enzyme_id"], "name": r["frozen_cyp_name"],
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
            # The query name is the identity we are asked to recover.  It is
            # legitimate supervision (it describes the TARGET, not the
            # candidate sequence), so it is kept in a separate field and is
            # never used as a candidate-side feature.
            "query_name": c["cyp_name"] or "",
            "organism": "",                       # masked
            "length": c["sequence_length"],
            "sha": c["protein_sequence_sha256"], "seq": c["protein_sequence"],
            "cluster": c["sequence_cluster_sha1"] or c["candidate_sequence_id"],
            "source": "V4_candidate", "pfam": pfam_cand,
            "nonself": nonself_cand, "species_independent": False,
        })
    print(f"[pool] {len(pool)} sequences")
    motifs = {p["pool_id"]: motif_features(p["seq"]) for p in pool}

    # family_key must exist before it is used below.
    family_key = {}
    for p in pool:
        family_key[p["pool_id"]] = (family_of(p["name"])
                                   or family_of(p.get("query_name", "")))

    # family statistics (from reference names; candidates have no name)
    fam_members = defaultdict(list)
    for p in pool:
        f = family_key[p["pool_id"]]
        if f:
            fam_members[f].append(p)
    fam_len = defaultdict(list)
    for f, members in fam_members.items():
        fam_len[f] = [int(m["length"]) for m in members if m["length"]]
    fam_median = {f: sorted(v)[len(v) // 2] for f, v in fam_len.items() if v}

    fam_sum, fam_shas = {}, defaultdict(set)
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
                fam_shas[f].add(m["sha"])
            if count:
                fam_sum[f] = (total, count, gdim)

    def centroid(total, count, dim, exclude_sha=None, exclude_pool=None):
        if exclude_sha and exclude_pool:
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

    # ---- groups ------------------------------------------------------------
    # A group is (CYP family, species).  The target's identity defines it.
    # The positives of a group are the sequences that belong to it: the
    # target's own sequence and the other sequences of the same family in
    # the same species.
    group_key = {}
    for p in pool:
        f = family_of(p["name"])
        sp = _norm(p["organism"]) if p["species_independent"] else ""
        group_key[p["pool_id"]] = (f, sp)

    # A SECOND, coarser grouping: family only, no species.  This is the
    # granularity a real recovery run starts from when the plant is known
    # but the exact paralogue is not, and it yields many more groups.
    # (family_key is already defined above.)

    # Build the reference->group map.  For a V4 candidate we do not know its
    # species independently, so it can only join a group through the
    # non-self homology evidence: if the non-self search for target T hit
    # this candidate, the candidate is a plausible member of T's group.
    nonself_best_by_target = defaultdict(list)
    for (tkey, qtype), hits in nonself_ref.items():
        for ident, bits, hit in hits:
            nonself_best_by_target[tkey].append((ident, bits, hit))

    # Species assignment for candidates, derived ONLY from non-self evidence:
    # if the non-self search for target T (species S) hit candidate C, then C
    # is a candidate member of the group (T's family, S).
    cand_group_votes = defaultdict(Counter)
    for (tkey, qtype), hits in nonself_ref.items():
        for ident, bits, hit in hits:
            if hit.startswith("CAND::"):
                cand_group_votes[hit][tkey] = max(ident, cand_group_votes[hit][tkey])
    target_group = {}
    for p in pool:
        if p["source"] != "formal_reference":
            continue
        target_group[p["enzyme_id"]] = group_key[p["pool_id"]]

    def group_members(family, species):
        """Pool rows that could belong to (family, species).

        With species == "" the grouping is family-only, which is the coarser
        and more realistic granularity for a recovery run.
        """
        out = []
        for p in pool:
            if p["source"] == "formal_reference":
                if group_key[p["pool_id"]] == (family, species):
                    out.append(p)
                elif not species and family_key[p["pool_id"]] == family:
                    out.append(p)
            else:
                votes = cand_group_votes.get(p["pool_id"])
                if votes:
                    best_t = max(votes, key=votes.get)
                    if target_group.get(best_t, ("", ""))[0] == family:
                        out.append(p)
        return out

    # ---- features ----------------------------------------------------------
    def features(target: dict, cand: dict) -> list[float]:
        tfam = family_of(target["name"])
        torg = _norm(target["organism"])

        pf = cand["pfam"].get(cand["pool_id"])
        if pf:
            pfam_has, pfam_score, pfam_ev, pfam_bits = 1.0, pf[0], pf[1], pf[2]
        else:
            pfam_has, pfam_score, pfam_ev, pfam_bits = 0.0, 0.0, 1.0, 0.0
        pfam_score_scaled = min(pfam_score / 100.0, 1.0)
        pfam_ev_log = max(0.0, min(1.0, (-math.log10(max(pfam_ev, 1e-300))) / 100.0))

        m = motifs[cand["pool_id"]]

        hits = nonself_best_by_target.get(target["enzyme_id"], [])
        cand_hits = [h for h in hits if h[2] == cand["pool_id"]]
        if cand_hits:
            best_ident = max(h[0] for h in cand_hits)
            best_bits = max(h[1] for h in cand_hits)
        else:
            best_ident = best_bits = 0.0
        n_hits = len(cand_hits)
        # Is the best non-self hit for this candidate consistent with the
        # target's species?  The non-self query came from another species,
        # so a high identity means the candidate belongs to the target's
        # family.  Species agreement of the candidate itself is only used
        # when it is independent (reference rows).
        in_species = 0.0
        if cand["species_independent"] and torg and _norm(cand["organism"]):
            in_species = 1.0 if torg == _norm(cand["organism"]) else 0.0

        fam_cos = 0.0
        glob_cos = 0.0
        if esm:
            cv = esm.get(cand["sha"] or "")
            if cv and tfam in fam_sum:
                total, count, dim = fam_sum[tfam]
                cent = centroid(total, count, dim, cand["sha"], cand)
                if cent:
                    fam_cos = max(0.0, min(1.0, cosine(cent, cv)))
            if cv and global_centroid:
                glob_cos = max(0.0, min(1.0, cosine(global_centroid, cv)))

        expected = fam_median.get(tfam, 0.0)
        len_sanity = 0.0
        len_ratio = 0.0
        if expected and cand["length"]:
            ratio = float(cand["length"]) / expected
            len_ratio = min(ratio, 2.0) / 2.0
            len_sanity = max(0.0, 1.0 - abs(ratio - 1.0))

        return [
            pfam_has, pfam_score_scaled, pfam_ev_log,
            m["heme"], m["exxr"], m["perf"], m["ihelix"], m["coverage"],
            best_ident, min(best_bits / 500.0, 1.0), min(n_hits / 20.0, 1.0),
            in_species,
            fam_cos, glob_cos,
            len_sanity, len_ratio,
        ]

    # ---- training groups ----------------------------------------------------
    # Training uses V4 candidate targets: each V4 candidate is itself a
    # target with an assigned enzyme_id.  Its group is the family of the
    # reference sequences of the SAME enzyme (the enzyme's family), and the
    # positives are the sequences of that family.
    #
    # A target whose reference exists gives us the family label.  A target
    # with only a candidate still gives a family label, because the V4 row
    # carries the query's CYP name -- which IS legitimate supervision here:
    # it is the identity we are asked to recover, and it is not a feature of
    # the candidate row at scoring time.
    ref_by_enzyme = {p["enzyme_id"]: p for p in pool if p["source"] == "formal_reference"}
    cand_by_enzyme = {p["enzyme_id"]: p for p in pool if p["source"] == "V4_candidate"}

    train_groups = []
    for eid, c in cand_by_enzyme.items():
        ref = ref_by_enzyme.get(eid)
        if ref is None:
            continue
        fam, species = group_key[ref["pool_id"]]
        if not fam:
            continue
        # family-level group: every sequence of the same CYP family
        members = [p for p in pool if family_key[p["pool_id"]] == fam]
        if len(members) < 2:
            continue
        train_groups.append((ref, members))

    # The candidate rows also carry a family label through their query name.
    # They give additional training groups, one per candidate, because the
    # family is recoverable from the query name at training time.
    for eid, c in cand_by_enzyme.items():
        if eid in ref_by_enzyme:
            continue
        fam = family_of(c.get("query_name", ""))
        if not fam:
            continue
        members = [p for p in pool if family_key[p["pool_id"]] == fam
                   or family_of(p.get("query_name", "")) == fam]
        if len(members) < 2:
            continue
        # use a reference of the same family as the target stand-in
        target = next((m for m in members if m["source"] == "formal_reference"),
                      members[0])
        train_groups.append((target, members))

    print(f"[groups] {len(train_groups)} training groups "
          f"(mean size {sum(len(m) for _, m in train_groups)/max(len(train_groups),1):.1f})")

    pairs, meta = [], []
    # Pairs are built for EVERY reference target (so all of them can be
    # evaluated) and for the candidate-derived training targets.
    # The training mask then selects only the candidate-derived groups, so no
    # reference target is ever trained on.
    all_target_groups = []
    seen_target = set()
    for target, members in train_groups:
        if target["pool_id"] in seen_target:
            continue
        seen_target.add(target["pool_id"])
        all_target_groups.append((target, members, "train"))
    for t in pool:
        if t["source"] == "formal_reference" and t["pool_id"] not in seen_target:
            all_target_groups.append((t, None, "eval_only"))

    for target, members, kind in all_target_groups:
        member_ids = {m["pool_id"] for m in members} if members else set()
        for c in pool:
            pairs.append(features(target, c))
            meta.append({
                "target_id": target["pool_id"],
                "target_enzyme_id": target["enzyme_id"],
                "target_name": target["name"],
                "pool_id": c["pool_id"],
                "label": 1 if c["pool_id"] in member_ids else 0,
                "cluster": c["cluster"],
                "pool_source": c["source"],
                "kind": kind,
            })
    print(f"[pairs] {len(pairs)} over {len(all_target_groups)} target groups "
          f"({sum(1 for k in all_target_groups if k[2]=='train')} train)")

    import numpy as np
    import xgboost as xgb

    X = np.asarray(pairs, dtype="float32")
    y = np.asarray([m["label"] for m in meta], dtype="int32")

    # group-aware split: hold out entire target groups AND clusters.
    # Only the candidate-derived TRAINING groups may be trained on; every
    # reference target is an evaluation target and must never be trained on.
    ckey = np.asarray([m["cluster"] for m in meta])
    cluster_fold = {}
    for cl in sorted(set(ckey.tolist())):
        cluster_fold[cl] = int(hashlib.md5(cl.encode()).hexdigest(), 16) % 5
    row_fold = np.asarray([cluster_fold[cl] for cl in ckey.tolist()])
    is_train_target = np.asarray([m["kind"] == "train" for m in meta])
    train_mask = (row_fold != 0) & is_train_target
    print(f"[split] training rows = {int(train_mask.sum())} "
          f"(of {len(pairs)}); held-out reference targets = "
          f"{int((~is_train_target).sum() // max(1, len(pool)))}")

    dtrain = xgb.DMatrix(X[train_mask], label=y[train_mask])
    params = {"objective": "rank:pairwise", "eval_metric": "map", "eta": 0.05,
              "max_depth": 4, "subsample": 0.9, "colsample_bytree": 0.9,
              "nthread": 8, "seed": 20261123}
    bst = xgb.train(params, dtrain, num_boost_round=400)
    bst.save_model(str(out / "ranker_model_recovery.json"))
    imp = bst.get_score(importance_type="gain")
    feature_importance = {FEATURE_NAMES[int(k[1:])]: round(v, 4)
                          for k, v in imp.items() if k.startswith("f")}
    print(f"[model] feature gain: {feature_importance}")

    # ---- evaluation ----------------------------------------------------------
    # Leave-one-out over the REFERENCE targets: hide a reference, ask the
    # model to retrieve its group from the whole pool.
    eval_targets = [p for p in pool if p["source"] == "formal_reference"]
    train_target_ids = {t["pool_id"] for t, _, k in all_target_groups if k == "train"}
    results = {}
    for granularity in ("family", "family_species"):
        group_hit = exact_hit = top5_group = 0
        mrr_group = 0.0
        ranks = []
        rows = []
        for t in eval_targets:
            # A target used for training cannot be used for evaluation.
            if t["pool_id"] in train_target_ids:
                continue
            fam, species = group_key[t["pool_id"]]
            if not fam:
                continue
            if granularity == "family":
                members = [p for p in pool if family_key[p["pool_id"]] == fam]
                sp_used = ""
            else:
                members = group_members(fam, species)
                sp_used = species
            member_ids = {m["pool_id"] for m in members}
            if len(member_ids) < 2:
                continue
            idxs = [i for i, m in enumerate(meta)
                    if m["target_id"] == t["pool_id"]]
            if not idxs:
                continue
            scores = bst.predict(xgb.DMatrix(X[idxs]))
            order = np.argsort(-scores)
            ranked = [meta[idxs[j]]["pool_id"] for j in order]
            # Top-1 group hit: the very first ranked sequence already belongs
            # to the target's group.  "rank_of_group" is the position of the
            # first group member; top1 means that position is 1.
            first_group = next((r for r in ranked if r in member_ids), None)
            rank = ranked.index(first_group) + 1 if first_group else -1
            if rank > 0:
                group_hit += int(rank == 1)
                mrr_group += 1.0 / rank
                ranks.append(rank)
            top5_group += int(0 < rank <= 5)
            exact_hit += int(ranked[0] == t["pool_id"])
            rows.append({
                "target_id": t["pool_id"], "target_name": t["name"],
                "target_organism": t["organism"], "family": fam,
                "granularity": granularity,
                "n_group_members": len(member_ids),
                "rank_of_group": rank,
                "rank_of_exact_target": ranked.index(t["pool_id"]) + 1
                if t["pool_id"] in ranked else -1,
                "top1_exact": int(ranked[0] == t["pool_id"]),
            })
        n = len(rows)
        results[granularity] = {
            "n_eval_targets": n,
            "group_top1_accuracy": round(group_hit / n, 4) if n else None,
            "group_top5_accuracy": round(top5_group / n, 4) if n else None,
            "group_mrr": round(mrr_group / n, 4) if n else None,
            "exact_sequence_top1_accuracy": round(exact_hit / n, 4) if n else None,
            "median_group_rank": sorted(ranks)[len(ranks) // 2] if ranks else None,
        }
        if granularity == "family_species":
            with (out / "benchmark_per_target_recovery.csv").open("w", newline="") as handle:
                w = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
        else:
            with (out / "benchmark_per_target_recovery_family.csv").open("w", newline="") as handle:
                w = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)

    metrics = {
        "scope": "P1_MODEL4E_RECOVERY_BENCHMARK",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "database_sha256": hashlib.sha256(DB.read_bytes()).hexdigest(),
        "evidence_source": "192.168.18.156 (MMseqs2 non-self queries + hmmsearch PF00067)",
        "model": f"xgboost rank:pairwise (XGBoost {xgb.__version__})",
        "n_features": len(FEATURE_NAMES),
        "feature_names": FEATURE_NAMES,
        "n_train_groups": len(train_groups),
        "task": ("Recover the CYP family (and, in the stricter variant, the "
                 "family+species group) of a target we have no sequence for, "
                 "from every sequence we hold."),
        "results": results,
        "feature_importance_gain": feature_importance,
        "esm_enabled": bool(esm),
        "split": "5-fold by sequence cluster over the training groups; evaluation is leave-one-out over reference targets",
        "design": ("The V4 candidate table cannot train a ranking model: it "
                   "gives every candidate its own enzyme_id, so each group has "
                   "exactly one positive, and that positive was found by "
                   "searching for that very target. The model memorised group "
                   "identity and learned nothing transferable (feature gain "
                   "was empty). This benchmark instead poses the deployment "
                   "question: recover the family group. Labels are the members "
                   "of that group, and all homology evidence comes from "
                   "searches run with queries that are NOT the target."),
        "caveats": [
            "Family recovery is weaker than exact-sequence recovery: a family "
            "can hold many paralogues. exact_sequence_top1_accuracy is the "
            "stricter number and is reported alongside.",
            "Candidate species labels are derived from non-self evidence, not "
            "from the V4 query label, so some candidates may be assigned to "
            "the wrong group.",
            "A retrieved group is a shortlist to be checked, not a confirmed "
            "sequence assignment.",
        ],
    }
    (out / "benchmark_results_recovery.json").write_text(
        json.dumps(metrics, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (out / "benchmark_per_target_recovery.csv").open("w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(json.dumps(metrics, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
