#!/usr/bin/env python3
"""Model 4i — leave-PAIR-out sub-family profiles: the correct non-self test.

The failure analysis located the exact reason the sequence-level
disambiguation was not working.

    A leave-one-out family profile excludes only the TARGET sequence.
    Its group siblings are still inside the profile, so each sibling is
    literally part of the model that scores it and receives a near-perfect
    score.  54 of 289 targets were ranked first, and they were ranked first
    mostly because they were in the model.

The fix is a leave-PAIR-out profile: for a comparison between target T and
sibling S, build the family profile from the family MINUS {T, S}, then score
both T and S against it.  Neither sequence is in the model that judges it,
so the comparison is unbiased and symmetric.

For every unordered pair inside an ambiguous (family, species) group this
yields a clean win / loss for the sequence signal alone.  If the signal
cannot separate the pair, no amount of embedding capacity will, and the task
needs an external anchor.

Must run on 192.168.18.156 (HMMER).
"""
from __future__ import annotations

import argparse
import json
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
OUT = ROOT / "outputs/model4_sequence_ranker_20261123_pairwise"
PFAM_CLAN = Path(os.environ.get(
    "PCYP_PFAM_CLAN", "/home/dldx/pcyp_genome_pf00067_v1/PF00067.hmm"))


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


def align_to_clan(fasta_in: Path, sto_out: Path) -> bool:
    if not PFAM_CLAN.exists():
        return False
    res = subprocess.run(
        ["hmmalign", "--amino", "--outformat", "Stockholm",
         str(PFAM_CLAN), str(fasta_in)],
        capture_output=True, text=True)
    if res.returncode != 0:
        return False
    seqs: dict[str, list[str]] = {}
    order: list[str] = []
    for line in res.stdout.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        name, seq = parts[0], parts[1]
        if name not in seqs:
            seqs[name] = []
            order.append(name)
        seqs[name].append(seq)
    if len(order) < 2:
        return False
    if len({sum(len(c) for c in seqs[n]) for n in order}) != 1:
        return False
    with sto_out.open("w") as handle:
        for name in order:
            handle.write(f">{name}\n{''.join(seqs[name])}\n")
    return True


def hmm_score(profile: Path, seqs: dict[str, str]) -> dict[str, float]:
    """Score each sequence against a profile; return sequence -> bit score."""
    tmp_fa = profile.with_suffix(".seq.fa")
    with tmp_fa.open("w") as handle:
        for name, seq in seqs.items():
            handle.write(f">{name}\n{seq.strip()}\n")
    out_tsv = profile.with_suffix(".scored.tsv")
    subprocess.run(
        ["hmmsearch", "--cpu", "8", "--tblout", str(out_tsv), "-o", "/dev/null",
         "-E", "1e-5", str(profile), str(tmp_fa)],
        capture_output=True, text=True, check=False)
    scores: dict[str, float] = {}
    if out_tsv.exists():
        for line in out_tsv.read_text().splitlines():
            if line.startswith("#"):
                continue
            p = line.split()
            if len(p) <= 5:
                continue
            try:
                scores[p[0]] = float(p[5])
            except ValueError:
                continue
    tmp_fa.unlink(missing_ok=True)
    return scores


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-pairs", type=int, default=0,
                    help="0 = all pairs")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    work = OUT / "work"
    work.mkdir(exist_ok=True)

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    refs = [dict(r) for r in conn.execute(
        "SELECT enzyme_id, frozen_cyp_name, organism, protein_sequence "
        "FROM formal_reference_sequence WHERE protein_sequence IS NOT NULL "
        "AND trim(protein_sequence)<>''")]
    conn.close()

    fam = defaultdict(list)
    for r in refs:
        f = family_of(r["frozen_cyp_name"])
        if f:
            fam[f].append(r)

    group = defaultdict(list)
    for r in refs:
        group[(family_of(r["frozen_cyp_name"]),
               (r["organism"] or "").lower())].append(r)

    pairs = []
    for (f, species), members in sorted(group.items()):
        if len(members) < 2 or f not in fam:
            continue
        members = sorted(members, key=lambda r: r["enzyme_id"])
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                pairs.append((f, species, members[i], members[j]))
    if args.max_pairs:
        pairs = pairs[:args.max_pairs]
    print(f"[pairs] {len(pairs)} sibling pairs to test")

    results = []
    for idx, (f, species, a, b) in enumerate(pairs, 1):
        # profile = family minus {a, b}
        keep = [m for m in fam[f] if m["enzyme_id"] not in (a["enzyme_id"], b["enzyme_id"])]
        if len(keep) < 3:
            continue
        raw = work / f"raw_{a['enzyme_id']}_{b['enzyme_id']}.fasta"
        with raw.open("w") as handle:
            for m in keep:
                handle.write(f">{m['enzyme_id']}\n{m['protein_sequence'].strip()}\n")
        sto = work / f"aln_{a['enzyme_id']}_{b['enzyme_id']}.sto"
        if not align_to_clan(raw, sto):
            raw.unlink(missing_ok=True)
            sto.unlink(missing_ok=True)
            continue
        raw.unlink(missing_ok=True)
        prof = work / f"P_{a['enzyme_id']}_{b['enzyme_id']}.hmm"
        build = subprocess.run(
            ["hmmbuild", "--amino", "-n", f"pair_{a['enzyme_id']}_{b['enzyme_id']}",
             str(prof), str(sto)], capture_output=True, text=True)
        sto.unlink(missing_ok=True)
        if build.returncode != 0:
            prof.unlink(missing_ok=True)
            continue
        scores = hmm_score(prof, {a["enzyme_id"]: a["protein_sequence"],
                                  b["enzyme_id"]: b["protein_sequence"]})
        prof.unlink(missing_ok=True)
        sa = scores.get(a["enzyme_id"])
        sb = scores.get(b["enzyme_id"])
        if sa is None or sb is None:
            continue
        results.append({
            "family": f, "species": species,
            "a": a["enzyme_id"], "a_name": a["frozen_cyp_name"], "a_score": sa,
            "b": b["enzyme_id"], "b_name": b["frozen_cyp_name"], "b_score": sb,
            "winner": a["enzyme_id"] if sa > sb else b["enzyme_id"],
            "margin": round(abs(sa - sb), 3),
        })
        if idx % 25 == 0:
            print(f"[pairs] {idx}/{len(pairs)} tested, {len(results)} scored")

    wins_a = sum(1 for r in results if r["winner"] == r["a"])
    # Under the null (no signal) each pair is a coin flip.  A symmetric
    # unbiased test has expected wins_a = n/2.
    n = len(results)
    # binomial two-sided p-value approximation
    from math import comb
    k = min(wins_a, n - wins_a)
    p = 2 * sum(comb(n, i) for i in range(k + 1)) / (2 ** n) if n else 1.0
    margins = sorted(r["margin"] for r in results)
    report = {
        "scope": "P1_MODEL4I_LEAVE_PAIR_OUT_DISCRIMINATION",
        "n_pairs_tested": n,
        "pairs_where_a_wins": wins_a,
        "pairs_where_b_wins": n - wins_a,
        "win_rate_for_first_listed": round(wins_a / n, 4) if n else None,
        "null_expectation": 0.5,
        "two_sided_binomial_p": p,
        "median_score_margin": round(margins[len(margins) // 2], 3) if margins else None,
        "pairs_with_margin_gt_10": sum(1 for m in margins if m > 10),
        "interpretation": None,
        "pairs": results,
    }
    if n:
        lift = (wins_a / n) / 0.5
        report["lift_over_chance"] = round(lift, 2)
        if p < 0.05 and lift > 1.1:
            report["interpretation"] = (
                f"The leave-PAIR-out sub-family profile separates sibling "
                f"paralogues better than chance: {wins_a}/{n} "
                f"({wins_a/n*100:.1f}%) of pairs are won by one sequence "
                f"over its own sibling (chance = 50%, p = {p:.2g}). "
                "The sequence DOES carry the discriminating signal, but the "
                "previous leave-one-out design hid it by leaving the "
                "sibling inside the model.")
        else:
            report["interpretation"] = (
                f"Even with the sibling fully excluded from the model, the "
                f"sub-family profile does not separate the pair better than "
                f"chance ({wins_a}/{n} = {wins_a/n*100:.1f}%, chance 50%, "
                f"p = {p:.2g}). Within an identified (family, species) group "
                "the sequence carries no usable paralogue-discriminating "
                "signal, and the task requires an external, species-specific "
                "experimental anchor.")
    (OUT / "pairwise_discrimination.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    summary = {k: v for k, v in report.items() if k != "pairs"}
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
