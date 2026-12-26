#!/usr/bin/env python3
"""Model 4h — score sequences with leave-one-out sub-family HMM profiles.

Why this exists
---------------
The ortholog-proxy query cannot separate paralogues: MMseqs2 returns several
candidates with essentially identical identity (0.540 / 0.540 / 0.535 /
0.535), because the query is itself a family member and every family member
looks equally similar to it.  A query that cannot distinguish the candidates
cannot be used to rank them.

A leave-one-out SUB-FAMILY profile is specific to the family and, because
it excludes the query sequence, it is not self-referential.  The decisive
question this script answers is: for a target whose (family, species) group
contains several paralogues, does the target's own leave-one-out profile
rank the target above its own group siblings?

Two things had to be fixed against the first attempt:
  * hmmbuild produced no GA thresholds for the degenerate family alignments,
    so `--cut_ga` fails; an explicit E-value threshold is used instead.
  * the tblout column indices were wrong (column 5 is the score, not the
    accuracy).

Must run on 192.168.18.156 (HMMER).
"""
from __future__ import annotations

import argparse
import os
import sqlite3
import subprocess
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = Path(os.environ.get(
    "PCYP_DB",
    ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"))
SUBFAM = Path(os.environ.get("PCYP_SUBFAMILY_DIR",
                              ROOT / "work/pfam_subfamily"))
OUT = ROOT / "outputs/model4_sequence_ranker_20261123_subfamily"

# tblout columns (1-indexed -> 0-indexed)
COL_TARGET, COL_QUERY, COL_EVALUE, COL_SCORE = 0, 2, 4, 5
COL_IEVALUE, COL_ISCORE = 14, 15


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
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=24)
    ap.add_argument("--evalue", type=float, default=1e-5)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    hits_dir = OUT / "hmm_hits"
    hits_dir.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    refs = [dict(r) for r in conn.execute(
        "SELECT enzyme_id, frozen_cyp_name, organism, protein_sequence "
        "FROM formal_reference_sequence WHERE protein_sequence IS NOT NULL "
        "AND trim(protein_sequence)<>''")]
    cands = [dict(r) for r in conn.execute(
        "SELECT candidate_sequence_id, enzyme_id, cyp_name, protein_sequence "
        "FROM pcyp_v4_phase2_sequence_candidate WHERE protein_sequence IS NOT NULL "
        "AND trim(protein_sequence)<>''")]
    conn.close()

    # one combined FASTA: candidates and references together, so a single
    # hmmsearch per target profile yields both
    combined = OUT / "all_sequences.fasta"
    with combined.open("w") as handle:
        for c in cands:
            handle.write(f">CAND::{c['candidate_sequence_id']}\n"
                         f"{c['protein_sequence'].strip()}\n")
        for r in refs:
            handle.write(f">REF::{r['enzyme_id']}\n{r['protein_sequence'].strip()}\n")

    profiles = sorted(SUBFAM.joinpath("profiles").glob("*__loo_*.hmm"))
    if not profiles:
        raise SystemExit("no leave-one-out profiles found; run the builder first")
    print(f"[profiles] {len(profiles)} leave-one-out sub-family profiles")

    rows = []
    for i, prof in enumerate(profiles, 1):
        tag = prof.stem
        out_tsv = hits_dir / f"{tag}.tsv"
        if not out_tsv.exists():
            subprocess.run(
                ["hmmsearch", "--cpu", str(args.threads), "--tblout", str(out_tsv),
                 "-o", "/dev/null", "-E", str(args.evalue),
                 str(prof), str(combined)],
                capture_output=True, text=True, check=False)
        if not out_tsv.exists():
            continue
        with out_tsv.open() as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                # tblout is WHITESPACE-separated, not tab-separated, and the
                # name columns are space-padded.
                p = line.split()
                if len(p) <= COL_ISCORE:
                    continue
                try:
                    ev = float(p[COL_EVALUE])
                    sc = float(p[COL_SCORE])
                    iev = float(p[COL_IEVALUE])
                    isc = float(p[COL_ISCORE])
                except ValueError:
                    continue
                rows.append((tag, p[COL_TARGET], ev, sc, iev, isc))
        if i % 50 == 0:
            print(f"[search] {i}/{len(profiles)} profiles, {len(rows)} hits")

    out_tsv = OUT / "subfamily_hits.tsv"
    with out_tsv.open("w") as handle:
        handle.write("profile\ttarget_id\tevalue\tscore\ti_evalue\ti_score\n")
        for r in rows:
            handle.write("\t".join(str(x) for x in r) + "\n")
    print(f"[done] {len(rows)} hits -> {out_tsv}")

    # ---- decisive diagnostic -------------------------------------------------
    # For each target, its own leave-one-out profile scores every sequence.
    # Within an ambiguous (family, species) group, does the target's profile
    # rank the target first among its group siblings?
    by_profile = defaultdict(dict)
    for tag, tgt, ev, sc, iev, isc in rows:
        by_profile[tag][tgt] = sc

    group = defaultdict(list)
    for r in refs:
        group[(family_of(r["frozen_cyp_name"]),
               (r["organism"] or "").lower())].append(r)

    tested = 0
    target_first = 0
    target_rank_sum = 0
    per_group = []
    for (fam, species), members in group.items():
        if len(members) < 2:
            continue
        for target in members:
            tag = f"{fam}__loo_{target['enzyme_id']}"
            scores = by_profile.get(tag)
            if not scores:
                continue
            sib_scores = []
            for m in members:
                sc = scores.get(f"REF::{m['enzyme_id']}")
                if sc is not None:
                    sib_scores.append((sc, m["enzyme_id"]))
            if len(sib_scores) < 2:
                continue
            sib_scores.sort(reverse=True)
            ids = [e for _, e in sib_scores]
            rank = ids.index(target["enzyme_id"]) + 1
            tested += 1
            target_rank_sum += rank
            if rank == 1:
                target_first += 1
            per_group.append({
                "family": fam, "species": species,
                "target": target["enzyme_id"],
                "target_name": target["frozen_cyp_name"],
                "group_size": len(members),
                "rank_in_group": rank,
                "margin": round(sib_scores[0][0] - sib_scores[1][0], 2),
            })

    import json
    import statistics
    diag = {
        "n_targets_tested": tested,
        "target_ranked_first_in_group": target_first,
        "target_first_rate": round(target_first / tested, 4) if tested else None,
        "mean_rank_in_group": round(target_rank_sum / tested, 4) if tested else None,
        "random_baseline_first_rate": (
            round(statistics.mean(1 / g["group_size"] for g in per_group), 4)
            if per_group else None),
        "median_margin": (round(statistics.median(g["margin"] for g in per_group), 2)
                          if per_group else None),
        "verdict": None,
    }
    if tested:
        lift = diag["target_first_rate"] / diag["random_baseline_first_rate"]
        diag["lift_over_random"] = round(lift, 2)
        diag["verdict"] = (
            "The leave-one-out sub-family profile DOES separate paralogues: "
            f"it ranks the target first in its own (family, species) group "
            f"{diag['target_first_rate']*100:.1f}% of the time against a "
            f"{diag['random_baseline_first_rate']*100:.1f}% random baseline "
            f"({lift:.1f}x). This is evidence the missing signal exists in the "
            "sequence and was simply not being extracted before."
            if lift > 1.2 else
            "The leave-one-out sub-family profile does NOT separate paralogues "
            "beyond random. The discriminating information is not in the "
            "sequence and an experimental anchor is required.")
    (OUT / "subfamily_diagnostic.json").write_text(
        json.dumps(diag, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    with (OUT / "subfamily_per_target.csv").open("w") as handle:
        handle.write("family,species,target,target_name,group_size,"
                     "rank_in_group,margin\n")
        for g in per_group:
            handle.write(",".join(str(g[k]) for k in
                                  ("family", "species", "target", "target_name",
                                   "group_size", "rank_in_group", "margin")) + "\n")
    print(json.dumps(diag, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
