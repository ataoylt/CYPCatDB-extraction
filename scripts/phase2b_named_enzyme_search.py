#!/usr/bin/env python3
"""Named-enzyme Europe PMC search for remaining Gold-gap pathways.

Writes under output/np_biosynth/phase2b/. Does not overwrite phase2 macrolide campaign.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from literature_pipeline import fetch_epmc_query_results_paginated  # noqa: E402

OUT = REPO / "output" / "np_biosynth" / "phase2b"

NAMED_QUERIES = {
    "aflatoxin": (
        '(OrdA OR AvnA OR VerA OR "ordA" OR "avnA" OR "verA") AND '
        '(aflatoxin OR sterigmatocystin OR versicolorin OR "Aspergillus flavus" '
        'OR "Aspergillus parasiticus" OR "Aspergillus nidulans") AND '
        '("cytochrome P450" OR CYP OR hydroxylat* OR "in vitro" OR microsome) '
        'NOT (CYP3A4 OR pharmacokinetics OR hepatocyte)'
    ),
    "trichothecene": (
        '(TRI4 OR TRI1 OR TRI11) AND (trichothecene OR Fusarium OR deoxynivalenol) AND '
        '("cytochrome P450" OR CYP OR hydroxylat* OR "in vitro" OR heterologous) '
        'NOT (CYP3A4 OR pharmacokinetics)'
    ),
    "lovastatin": (
        '(LovA OR "lovA gene" OR "lovastatin P450") AND '
        '(lovastatin OR monacolin OR compactin OR "Aspergillus terreus") AND '
        '("cytochrome P450" OR CYP OR epoxid* OR "in vitro" OR heterologous)'
    ),
    "meroterpenoid": (
        '(Pyr3 OR Pyr9 OR andrastin OR terretonin OR pyripyropene) AND '
        '("cytochrome P450" OR CYP) AND '
        '(Aspergillus OR Penicillium OR heterologous OR "in vitro" OR hydroxylat*) '
        'NOT (CYP3A4 OR pharmacokinetics)'
    ),
}


def main() -> None:
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--per-pathway", type=int, default=15)
    args, _ = ap.parse_known_args()
    OUT.mkdir(parents=True, exist_ok=True)

    all_pmids: list[str] = []
    seen: set[str] = set()
    summary = []
    for pid, query in NAMED_QUERIES.items():
        print(f"search {pid} …", flush=True)
        hits = fetch_epmc_query_results_paginated(
            query, max_results=args.per_pathway, page_size=min(25, args.per_pathway)
        )
        rows = []
        for h in hits:
            title = str(h.get("title") or "")
            p = str(h.get("pmid") or "").strip()
            rows.append(
                {
                    "pathway_id": pid,
                    "pmid": p,
                    "doi": str(h.get("doi") or ""),
                    "pmcid": str(h.get("pmcid") or ""),
                    "title": title,
                    "year": str(h.get("pubYear") or h.get("year") or ""),
                    "is_open_access": str(h.get("isOpenAccess") or ""),
                    "query": query,
                }
            )
            if p.isdigit() and p not in seen:
                seen.add(p)
                all_pmids.append(p)
        dest = OUT / f"{pid}_hits.csv"
        with dest.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(
                f,
                fieldnames=[
                    "pathway_id",
                    "pmid",
                    "doi",
                    "pmcid",
                    "title",
                    "year",
                    "is_open_access",
                    "query",
                ],
            )
            w.writeheader()
            w.writerows(rows)
        summary.append({"pathway_id": pid, "hits": str(len(rows)), "file": dest.name})
        print(f"  {len(rows)} hits → {dest.name}", flush=True)

    pmid_path = OUT / "named_enzyme_pmids.txt"
    pmid_path.write_text("\n".join(all_pmids) + ("\n" if all_pmids else ""), encoding="utf-8")
    with (OUT / "search_summary.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["pathway_id", "hits", "file"])
        w.writeheader()
        w.writerows(summary)
    print(f"unique PMIDs {len(all_pmids)} → {pmid_path}")


if __name__ == "__main__":
    main()
