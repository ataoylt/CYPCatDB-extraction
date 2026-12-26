#!/usr/bin/env python3
"""Phase 2: pathway-first Europe PMC search for Gold-gap pathways.

Does not expand plant species. Writes PMID queues under output/np_biosynth/phase2/.
Default: search only, no PDF download.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from literature_pipeline import fetch_epmc_query_results_paginated  # noqa: E402

OUT = REPO / "output" / "np_biosynth" / "phase2"

# Catalytic-event language, not "CYP450 + species".
GAP_QUERIES = {
    "aflatoxin": (
        '(aflatoxin OR sterigmatocystin OR versicolorin) AND biosynthesis AND '
        '("cytochrome P450" OR CYP OR OrdA OR "CYP64") AND '
        '("in vitro" OR microsome OR heterologous OR substrate OR hydroxylat*)'
    ),
    "trichothecene": (
        '(trichothecene OR deoxynivalenol OR "T-2 toxin") AND biosynthesis AND '
        '(TRI4 OR TRI1 OR "cytochrome P450" OR CYP) AND '
        '("in vitro" OR heterologous OR substrate OR convert*)'
    ),
    "lovastatin": (
        '(lovastatin OR compactin OR monacolin) AND '
        '("cytochrome P450" OR CYP OR lovA) AND '
        '("Aspergillus terreus" OR biosynthesis) AND '
        '("in vitro" OR heterologous OR substrate)'
    ),
    "macrolide": (
        '(erythromycin OR filipin OR epothilone OR rapamycin OR pikC OR eryF OR epoK) AND '
        '("cytochrome P450" OR CYP) AND biosynthesis AND '
        '(hydroxylat* OR epoxid* OR substrate OR "in vitro")'
    ),
    "meroterpenoid": (
        'meroterpenoid AND ("cytochrome P450" OR CYP) AND biosynthesis AND '
        '(Aspergillus OR Penicillium) AND '
        '(hydroxylat* OR substrate OR "in vitro" OR heterologous)'
    ),
}


def main() -> None:
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--per-pathway", type=int, default=20)
    args, _ = ap.parse_known_args()
    OUT.mkdir(parents=True, exist_ok=True)

    all_pmids: list[str] = []
    seen: set[str] = set()
    summary = []
    for pid, query in GAP_QUERIES.items():
        print(f"search {pid} …", flush=True)
        hits = fetch_epmc_query_results_paginated(
            query, max_results=args.per_pathway, page_size=min(25, args.per_pathway)
        )
        rows = []
        for h in hits:
            pmid = str(h.get("pmid") or h.get("id") or "").strip()
            if pmid.isdigit() is False and not pmid:
                pmid = str(h.get("pmid") or "")
            title = str(h.get("title") or "")
            rows.append(
                {
                    "pathway_id": pid,
                    "pmid": str(h.get("pmid") or ""),
                    "doi": str(h.get("doi") or ""),
                    "pmcid": str(h.get("pmcid") or ""),
                    "title": title,
                    "year": str(h.get("pubYear") or h.get("year") or ""),
                    "is_open_access": str(h.get("isOpenAccess") or ""),
                    "query": query,
                }
            )
            p = str(h.get("pmid") or "").strip()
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

    pmid_path = OUT / "gap_pathway_pmids.txt"
    pmid_path.write_text("\n".join(all_pmids) + ("\n" if all_pmids else ""), encoding="utf-8")
    with (OUT / "search_summary.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["pathway_id", "hits", "file"])
        w.writeheader()
        w.writerows(summary)
    print(f"unique PMIDs {len(all_pmids)} → {pmid_path}")


if __name__ == "__main__":
    main()
