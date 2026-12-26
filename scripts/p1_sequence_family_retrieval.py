"""Model 4c — non-circular diagnostic of the sequence-model component.

Why this exists
---------------
The Model 4b benchmark gave a clean number for the organism-restricted pool
(Top-1 0.33 / Top-5 0.71) and exactly 0.00 for the full library.  That zero
is not a result: it comes from a train/deploy mismatch.  In training the
positives are V4 candidates whose identity fields are masked, so every
training positive has `organism_exact = 0`.  The model therefore learns that
`organism_exact = 1` predicts a NEGATIVE.  At evaluation the positive is a
published reference sequence whose organism matches the target, so it gets
`organism_exact = 1` and is actively pushed down the ranking.  Any number
produced under that asymmetry is meaningless and must not be reported as a
model capability.

What this script measures instead
---------------------------------
A single question with no label leakage at all:

    Given only the target's CYP family (say CYP716) and the target's
    organism, can the sequence embedding place the correct member of that
    family first among every sequence we hold?

This is a leave-one-out family retrieval test:

  * the family centroid is built from the family's members EXCLUDING the
    one being tested,
  * the candidate's own recorded name/organism is never used,
  * the candidate contributes only its sequence embedding,
  * the answer is the sequence whose identity we already know.

It is strictly easier than the real recovery task (it does not require
telling two members of the same family apart), but it is honest, and it
isolates how much signal the ESM-2 family representation actually carries.
The harder "which member of this family in this species" question needs
evidence that does not exist yet in the V4 table — see the note below.

Required next step (must run on the GPU host)
----------------------------------------------
The real Artificial Missing Sequence Benchmark needs, for each target, an
homology search performed with a query that is NOT the target itself
(for example another species' ortholog, or a Pfam profile built from
same-family references).  The V4 table does not contain such evidence:
its `identity_pct` was measured with the target's own reference sequence as
the query, which is exactly the information the deployment scenario lacks.
Producing that evidence requires real hmmsearch / MMseqs2 runs and belongs
on 192.168.18.156.

Usage
-----
    python scripts/p1_sequence_family_retrieval.py --use-esm
"""
from __future__ import annotations

import argparse
import json
import sqlite3
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "outputs/model4_sequence_ranker_20261123"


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


def cosine(a, b) -> float:
    if not a or not b:
        return 0.0
    n = min(len(a), len(b))
    return sum(a[i] * b[i] for i in range(n))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--use-esm", action="store_true")
    ap.add_argument("--esm-cache", default=str(ROOT / "work/esm_cache/esm2_t12_35M.npz"))
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    import numpy as np

    esm = {}
    if args.use_esm:
        cache = Path(args.esm_cache)
        if cache.exists():
            data = np.load(cache, allow_pickle=True)
            esm = {k: data[k].tolist() for k in data.files}
    print(f"[esm] {len(esm)} embeddings")

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    refs = [dict(r) for r in conn.execute(
        "SELECT enzyme_id, frozen_cyp_name, organism, aa_length, sequence_sha256 "
        "FROM formal_reference_sequence WHERE protein_sequence IS NOT NULL "
        "AND trim(protein_sequence)<>''")]
    cands = [dict(r) for r in conn.execute(
        "SELECT candidate_sequence_id, cyp_name, labeled_organism, "
        "protein_sequence_sha256 FROM pcyp_v4_phase2_sequence_candidate "
        "WHERE protein_sequence IS NOT NULL AND trim(protein_sequence)<>''")]
    conn.close()

    pool = []
    for r in refs:
        pool.append({"pool_id": f"REF::{r['enzyme_id']}::{(r['sequence_sha256'] or '')[:12]}",
                     "name": r["frozen_cyp_name"], "organism": r["organism"],
                     "sha": r["sequence_sha256"], "source": "formal_reference"})
    for c in cands:
        pool.append({"pool_id": f"CAND::{c['candidate_sequence_id']}",
                     "name": "", "organism": "",       # masked on purpose
                     "sha": c["protein_sequence_sha256"], "source": "V4_candidate"})

    # family membership is taken from the references only, and a reference is
    # always excluded from the centroid it is tested against.
    fam_members = defaultdict(list)
    for p in pool:
        if p["source"] != "formal_reference":
            continue
        f = family_of(p["name"])
        if f:
            fam_members[f].append(p)

    # precompute per-family sums for O(dim) leave-one-out centroids
    fam_sum, fam_shas = {}, defaultdict(set)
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

    def loo_centroid(family: str, exclude_sha: str):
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

    # ---- evaluation -----------------------------------------------------
    # Scenario 1: family retrieval over the reference library.
    #   For each reference we ask whether the family centroid (LOO) ranks it
    #   first among ALL reference sequences.  The candidate's own name is
    #   never used, so this cannot leak.
    n = top1 = top5 = 0
    per_target = []
    for p in pool:
        if p["source"] != "formal_reference":
            continue
        f = family_of(p["name"])
        if not f or p["sha"] not in esm:
            continue
        cent = loo_centroid(f, p["sha"])
        if cent is None:
            continue
        n += 1
        scored = []
        for q in pool:
            if q["source"] != "formal_reference":
                continue
            qv = esm.get(q["sha"] or "")
            if not qv:
                continue
            scored.append((cosine(cent, qv), q["pool_id"]))
        scored.sort(reverse=True)
        ids = [x[1] for x in scored]
        rank = ids.index(p["pool_id"]) + 1
        h1 = int(rank == 1)
        h5 = int(rank <= 5)
        top1 += h1
        top5 += h5
        per_target.append({"pool_id": p["pool_id"], "name": p["name"],
                           "organism": p["organism"], "family": f, "rank": rank})
    n_lib = len([q for q in pool if q["source"] == "formal_reference"])

    # Scenario 2: family retrieval with the masked V4 candidates added to the
    #   pool.  The positive is still the reference; the candidates carry no
    #   identity information at all.
    n2 = top1_2 = top5_2 = 0
    for p in pool:
        if p["source"] != "formal_reference":
            continue
        f = family_of(p["name"])
        if not f or p["sha"] not in esm:
            continue
        cent = loo_centroid(f, p["sha"])
        if cent is None:
            continue
        n2 += 1
        scored = []
        for q in pool:
            qv = esm.get(q["sha"] or "")
            if not qv:
                continue
            scored.append((cosine(cent, qv), q["pool_id"]))
        scored.sort(reverse=True)
        ids = [x[1] for x in scored]
        rank = ids.index(p["pool_id"]) + 1
        top1_2 += int(rank == 1)
        top5_2 += int(rank <= 5)

    # Scenario 3: species disambiguation.  For references whose family has
    #   several members, restrict the pool to that family and check whether
    #   the centroid picks the right member.  This is the genuinely hard
    #   question and the number here is the one that matters for recovery.
    n3 = top1_3 = 0
    for p in pool:
        if p["source"] != "formal_reference":
            continue
        f = family_of(p["name"])
        if not f or p["sha"] not in esm:
            continue
        members = [m for m in fam_members[f] if m["sha"] in esm]
        if len(members) < 2:
            continue
        cent = loo_centroid(f, p["sha"])
        if cent is None:
            continue
        n3 += 1
        scored = sorted(((cosine(cent, esm[m["sha"]]), m["pool_id"]) for m in members),
                        reverse=True)
        ids = [x[1] for x in scored]
        top1_3 += int(ids[0] == p["pool_id"])

    metrics = {
        "scope": "P1_MODEL4C_FAMILY_RETRIEVAL_DIAGNOSTIC",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "esm_enabled": bool(esm),
        "n_reference_sequences": n_lib,
        "scenario_1_family_retrieval_reference_library": {
            "description": ("Leave-one-out family centroid vs every reference "
                            "sequence. The candidate's own recorded name is never "
                            "used. No label leakage is possible."),
            "pool_size": n_lib,
            "n_targets": n,
            "top1_accuracy": round(top1 / n, 4) if n else None,
            "top5_accuracy": round(top5 / n, 4) if n else None,
            "random_baseline_top1": round(1.0 / n_lib, 5) if n_lib else None,
        },
        "scenario_2_family_retrieval_with_masked_candidates": {
            "description": ("Same test with the 336 V4 candidates added to the "
                            "pool; they carry no identity information at all."),
            "pool_size": len(pool),
            "n_targets": n2,
            "top1_accuracy": round(top1_2 / n2, 4) if n2 else None,
            "top5_accuracy": round(top5_2 / n2, 4) if n2 else None,
            "random_baseline_top1": round(1.0 / len(pool), 5) if pool else None,
        },
        "scenario_3_species_disambiguation_within_family": {
            "description": ("Restricted to members of the target's own family: "
                            "can the centroid pick the right member? This is the "
                            "hard question that the recovery task actually asks."),
            "n_targets": n3,
            "top1_accuracy": round(top1_3 / n3, 4) if n3 else None,
        },
        "interpretation": (
            "Scenario 1 and 2 say how much family-level signal the ESM-2 "
            "representation carries. Scenario 3 says how much signal there is "
            "for the question that actually matters, which is telling two "
            "members of the same family apart. A low scenario-3 number means "
            "the recovery model needs evidence the V4 table does not have yet "
            "(an homology search run with a query other than the target's own "
            "sequence). That search must be run on 192.168.18.156."),
        "caveats": [
            "The reference library is not a random sample of proteins.",
            "ESM-2 t12 35M is a small encoder; a larger model would likely "
            "separate same-family members better.",
        ],
    }
    (out / "family_retrieval_diagnostic.json").write_text(
        json.dumps(metrics, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metrics, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
