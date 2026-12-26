#!/usr/bin/env python3
"""Build non-self homology queries for the Artificial Missing Sequence Benchmark.

Why this is needed
------------------
The V4 candidate table was produced by searching each target's genome with
the target's OWN published reference sequence as the query.  The resulting
`identity_pct` therefore measures "does the candidate match the target" —
which is exactly the information the deployment scenario does not have.  No
model can be trained or evaluated on that feature without leaking the answer.

A real recovery task starts from the identity alone:

    "CYP716A83 of Centella asiatica"  ->  which protein is it?

The legitimate way to attack that is to search with a query that is NOT the
target, e.g.

    * the ortholog of the same family from a different species, or
    * a profile built from same-family references (Pfam / HMMER), or
    * a generic CYP clan model (PF00067).

This script assembles those queries from the existing reference library.  The
actual search (hmmsearch / MMseqs2) is a GPU/CPU-heavy job and MUST run on
192.168.18.156.

Output
------
    work/model4_sequence_ranker/benchmark_queries/nonself_queries.tsv
        target_enzyme_id, target_name, target_organism, query_type,
        query_sequence_id, query_sequence, query_source
"""
from __future__ import annotations

import sqlite3
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "work/model4_sequence_ranker/benchmark_queries"


def family_of(name) -> str:
    s = "".join(str(name or "").lower().split())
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


def genus_of(org) -> str:
    return " ".join(str(org or "").lower().split()).split(" ")[0] if org else ""


def main() -> None:
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    refs = [dict(r) for r in conn.execute(
        "SELECT enzyme_id, frozen_cyp_name, organism, aa_length, sequence_sha256, "
        "protein_sequence FROM formal_reference_sequence WHERE protein_sequence IS NOT NULL "
        "AND trim(protein_sequence)<>''")]
    conn.close()
    OUT.mkdir(parents=True, exist_ok=True)

    by_family = defaultdict(list)
    for r in refs:
        f = family_of(r["frozen_cyp_name"])
        if f:
            by_family[f].append(r)

    rows = []
    for r in refs:
        f = family_of(r["frozen_cyp_name"])
        if not f:
            continue
        # (a) ortholog proxy: a same-family reference from a different genus
        proxies = [q for q in by_family[f]
                   if q["enzyme_id"] != r["enzyme_id"]
                   and genus_of(q["organism"]) != genus_of(r["organism"])]
        if proxies:
            # prefer the closest in sequence length (most likely ortholog)
            tl = r["aa_length"] or 0
            proxies.sort(key=lambda q: abs((q["aa_length"] or 0) - tl))
            q = proxies[0]
            rows.append({
                "target_enzyme_id": r["enzyme_id"],
                "target_name": r["frozen_cyp_name"],
                "target_organism": r["organism"],
                "target_family": f,
                "query_type": "ORTHOLOG_PROXY",
                "query_sequence_id": q["enzyme_id"],
                "query_name": q["frozen_cyp_name"],
                "query_organism": q["organism"],
                "query_length": q["aa_length"],
                "query_sequence": q["protein_sequence"],
            })
        # (b) family profile: the consensus of the family, built from the
        #     OTHER members only (leave-one-out)
        others = [q for q in by_family[f] if q["enzyme_id"] != r["enzyme_id"]]
        if len(others) >= 2:
            seqs = [q["protein_sequence"] for q in others]
            width = max(len(s) for s in seqs)
            n = len(seqs)
            cons = []
            for i in range(width):
                col = [s[i] for s in seqs if i < len(s)]
                cons.append(max(set(col), key=col.count))
            rows.append({
                "target_enzyme_id": r["enzyme_id"],
                "target_name": r["frozen_cyp_name"],
                "target_organism": r["organism"],
                "target_family": f,
                "query_type": "FAMILY_CONSENSUS_LOO",
                "query_sequence_id": f"CONSENSUS::{f}",
                "query_name": f"{f}_consensus",
                "query_organism": "multiple",
                "query_length": len(cons),
                "query_sequence": "".join(cons),
            })

    path = OUT / "nonself_queries.tsv"
    cols = ["target_enzyme_id", "target_name", "target_organism", "target_family",
            "query_type", "query_sequence_id", "query_name", "query_organism",
            "query_length", "query_sequence"]
    with path.open("w") as handle:
        handle.write("\t".join(cols) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[c]) for c in cols) + "\n")
    by_type = defaultdict(int)
    for row in rows:
        by_type[row["query_type"]] += 1
    print(f"[queries] {len(rows)} queries -> {path}")
    for t, n in sorted(by_type.items()):
        print(f"   {t}: {n}")


if __name__ == "__main__":
    main()
