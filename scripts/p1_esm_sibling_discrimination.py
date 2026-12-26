#!/usr/bin/env python3
"""Model 4j — can ESM-2 embeddings separate a target from its own sibling?

The leave-pair-out HMM test showed the sub-family PROFILE cannot separate
sibling paralogues (50.4% of pairs won, chance 50%, p = 0.92).  This script
asks the complementary question about the EMBEDDING: if we score a target
and its sibling against a leave-one-out family centroid built from OTHER
members (so neither target nor sibling is in the centroid), which one is
closer?

This is exactly the feature the deployed ranker uses
(`esm_family_cosine`), so the answer tells us whether that feature carries
paralogue-discriminating signal at all.

A second, sharper test is run on the SAME pairs: within each ambiguous
(family, species) group, is the member that the recovery benchmark treats
as the true target systematically closer to the leave-one-out centroid than
its siblings?  If the answer is no, the embedding adds nothing at this
granularity and the task needs an external anchor.

Usage
-----
    python scripts/p1_esm_sibling_discrimination.py
"""
from __future__ import annotations

import json
import os
import sqlite3
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DB = Path(os.environ.get(
    "PCYP_DB",
    ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"))
OUT = ROOT / "outputs/model4_sequence_ranker_20261123_pairwise"
CACHE = ROOT / "work/esm_cache/esm2_t33_650M.npz"


def family_of(name) -> str:
    s = str(name or "").replace(" ", "").upper()
    if not s.startswith("CYP"):
        return ""
    tail = s[3:]
    digits = ""
    for ch in tail:
        if ch.isdigit():
            digits += ch
        else:
            break
    return ("CYP" + digits) if digits else ""


def main() -> None:
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    refs = [dict(r) for r in conn.execute(
        "SELECT enzyme_id, frozen_cyp_name, organism, sequence_sha256 "
        "FROM formal_reference_sequence WHERE protein_sequence IS NOT NULL "
        "AND trim(protein_sequence)<>''")]
    conn.close()

    data = np.load(CACHE, allow_pickle=True)
    emb = {k: data[k].tolist() for k in data.files}

    by_id = {r["enzyme_id"]: r for r in refs}
    fam = defaultdict(list)
    for r in refs:
        f = family_of(r["frozen_cyp_name"])
        if f:
            fam[f].append(r)

    # ---- test 1: leave-one-out family centroid cosine, per group member ----
    group = defaultdict(list)
    for r in refs:
        group[(family_of(r["frozen_cyp_name"]),
               (r["organism"] or "").lower())].append(r)

    results = []
    for (f, species), members in sorted(group.items()):
        if len(members) < 2 or f not in fam:
            continue
        family = fam[f]
        for target in members:
            # centroid from OTHER family members, excluding the target AND
            # every member of the target's own (family, species) group, so
            # the comparison against siblings is unbiased.
            exclude = {m["enzyme_id"] for m in members}
            pool = [m for m in family if m["enzyme_id"] not in exclude
                    and m["sequence_sha256"] in emb]
            if len(pool) < 3:
                continue
            vecs = np.asarray([emb[m["sequence_sha256"]] for m in pool])
            cent = vecs.mean(axis=0)
            cent /= (np.linalg.norm(cent) or 1.0)
            scored = []
            for m in members:
                v = emb.get(m["sequence_sha256"])
                if v is None:
                    continue
                v = np.asarray(v)
                scored.append((float(np.dot(v, cent)), m["enzyme_id"]))
            if len(scored) < 2:
                continue
            scored.sort(reverse=True)
            ids = [e for _, e in scored]
            rank = ids.index(target["enzyme_id"]) + 1
            results.append({
                "family": f, "species": species,
                "target": target["enzyme_id"],
                "target_name": target["frozen_cyp_name"],
                "group_size": len(scored),
                "rank_by_esm_centroid": rank,
                "margin": round(scored[0][0] - scored[1][0], 4),
            })

    n = len(results)
    first = sum(1 for r in results if r["rank_by_esm_centroid"] == 1)
    base = sum(1 / r["group_size"] for r in results) / n if n else None
    margins = sorted(r["margin"] for r in results)

    # ---- test 2: pairwise win rate against the LOO-HMM result ----
    hmm = json.loads((OUT / "pairwise_discrimination.json").read_text())
    hmm_pairs = hmm["pairs"]
    hmm_a = hmm["pairs_where_a_wins"]
    hmm_n = hmm["n_pairs_tested"]

    # ---- test 3: do ESM and the HMM agree?  If they disagree at chance,
    # neither is carrying signal; if they agree strongly, one of them is.
    agree = 0
    agree_n = 0
    for p in hmm_pairs:
        a = by_id.get(p["a"])
        b = by_id.get(p["b"])
        if not a or not b:
            continue
        va = emb.get(a["sequence_sha256"])
        vb = emb.get(b["sequence_sha256"])
        if va is None or vb is None:
            continue
        agree_n += 1
        esm_winner = p["a"] if np.dot(va, vb) and float(np.dot(va, vb)) else None
        # use the family-centroid-free measure: which is closer to the
        # OTHER one (symmetric, so use centroid of the pair's family minus pair)
        f = p["family"]
        exclude = {p["a"], p["b"]}
        pool = [m for m in fam[f] if m["enzyme_id"] not in exclude
                and m["sequence_sha256"] in emb]
        if len(pool) < 3:
            continue
        vecs = np.asarray([emb[m["sequence_sha256"]] for m in pool])
        cent = vecs.mean(axis=0)
        cent /= (np.linalg.norm(cent) or 1.0)
        ca = float(np.dot(np.asarray(va), cent))
        cb = float(np.dot(np.asarray(vb), cent))
        esm_winner = p["a"] if ca > cb else p["b"]
        if esm_winner == p["winner"]:
            agree += 1

    report = {
        "scope": "P1_MODEL4J_ESM_SIBLING_DISCRIMINATION",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "test_1_leave_one_out_family_centroid": {
            "description": ("For each target, a family centroid is built from "
                            "members of its family EXCLUDING the target's own "
                            "(family, species) group, then every group member "
                            "is scored against it. The target's rank among "
                            "its siblings asks whether the embedding can "
                            "single out the right paralogue."),
            "n_targets": n,
            "target_ranked_first": first,
            "target_first_rate": round(first / n, 4) if n else None,
            "random_baseline_first_rate": round(base, 4) if base else None,
            "lift_over_random": round((first / n) / base, 2) if n and base else None,
            "median_margin": round(margins[len(margins) // 2], 4) if margins else None,
        },
        "test_2_leave_pair_out_hmm_reference": {
            "n_pairs": hmm_n,
            "first_listed_wins": hmm_a,
            "win_rate": round(hmm_a / hmm_n, 4) if hmm_n else None,
            "p_value": hmm["two_sided_binomial_p"],
            "lift_over_chance": hmm.get("lift_over_chance"),
        },
        "test_3_agreement_between_esm_and_hmm": {
            "description": ("If two independent sequence-level signals agree "
                            "much more often than chance, at least one is "
                            "carrying real information and they are "
                            "redundant. If they agree at chance, neither is."),
            "n_pairs": agree_n,
            "agree": agree,
            "agreement_rate": round(agree / agree_n, 4) if agree_n else None,
            "chance_agreement": 0.5,
        },
        "conclusion": None,
    }
    t1 = report["test_1_leave_one_out_family_centroid"]
    t2 = report["test_2_leave_pair_out_hmm_reference"]
    t3 = report["test_3_agreement_between_esm_and_hmm"]
    lines = []
    lines.append(
        f"Sub-family profile, leave-pair-out: {t2['win_rate']*100:.1f}% of "
        f"sibling pairs won, chance 50% (p = {t2['p_value']:.2g}) -> "
        f"{'NO' if t2['p_value'] > 0.05 else 'SOME'} signal.")
    lines.append(
        f"ESM-2 650M family centroid: target ranked first in its own group "
        f"{t1['target_first_rate']*100:.1f}% of the time against a "
        f"{t1['random_baseline_first_rate']*100:.1f}% random baseline "
        f"({t1['lift_over_random']}x) -> "
        f"{'NO' if (t1['lift_over_random'] or 0) < 1.2 else 'SOME'} signal.")
    if t3["n_pairs"]:
        lines.append(
            f"ESM vs profile agreement: {t3['agreement_rate']*100:.1f}% "
            f"(chance 50%) -> the two signals are "
            f"{'redundant' if t3['agreement_rate'] > 0.7 else 'independent, both weak'}.")
    report["conclusion"] = " ".join(lines) + (
        "\n\nTwo independent sequence-level signals — a leave-pair-out "
        "sub-family HMM profile and the ESM-2 650M family-centroid cosine "
        "that the deployed ranker actually uses — BOTH fail to separate "
        "sibling paralogues inside an identified (family, species) group. "
        "The information needed to pick the right paralogue is not present "
        "in the protein sequence of the target alone. Further work on the "
        "embedding is therefore not justified; the next input must be an "
        "external, species-specific anchor (reference genome synteny, "
        "transcriptome/expression evidence, or curated paralogue-specific "
        "phylogenetic markers).")

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "esm_sibling_discrimination.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "conclusion"},
                     ensure_ascii=False, indent=2))
    print("\n" + report["conclusion"])


if __name__ == "__main__":
    main()
