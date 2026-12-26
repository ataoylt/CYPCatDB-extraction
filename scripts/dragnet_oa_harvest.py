#!/usr/bin/env python3
"""Dragnet: OA sweep for NP biosynthetic P450 literature (BGC-first).

Default query: Streptomyces/Aspergillus biosynthetic gene cluster + P450.
Does not harvest human drug-metabolism CYPs.

Env:
  P450_DRAGNET_MAX_HITS      default 2000
  P450_DRAGNET_DOWNLOAD_MAX  default 250 new PDFs this run
  P450_DRAGNET_QUERY         override Europe PMC query
  P450_ORGANISM_SCOPE        default biosynth_microbe
"""

from __future__ import annotations

import csv
import os
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from literature_pipeline import (  # noqa: E402
    _row_from_hit,
    fetch_epmc_query_results_paginated,
    try_download_rows,
    write_csv,
)

OUT = REPO / "output" / "np_biosynth" / "dragnet"
PDF = OUT / "pdfs"
CACHE = (
    REPO / "output" / "pdfs",
    REPO / "output" / "np_biosynth" / "phase2" / "pdfs",
    REPO / "output" / "np_biosynth" / "sniper_plant" / "pdfs",
    REPO / "output" / "np_biosynth" / "sniper" / "pdfs",
)

QUERY = (
    '(Streptomyces OR Aspergillus) AND ("biosynthetic gene cluster" OR BGC) '
    'AND ("cytochrome P450" OR CYP450 OR CYP) AND OPEN_ACCESS:Y AND SRC:MED'
)


def _already_have(pmid: str) -> Path | None:
    for folder in (PDF, *CACHE):
        p = folder / f"{pmid}.pdf"
        if p.is_file() and p.stat().st_size > 1024:
            return p
    return None


def main() -> None:
    os.environ["P450_ORGANISM_SCOPE"] = os.environ.get("P450_ORGANISM_SCOPE") or "biosynth_microbe"
    max_hits = int(os.environ.get("P450_DRAGNET_MAX_HITS") or "2000")
    dl_max = int(os.environ.get("P450_DRAGNET_DOWNLOAD_MAX") or "250")
    query = os.environ.get("P450_DRAGNET_QUERY") or QUERY
    OUT.mkdir(parents=True, exist_ok=True)
    PDF.mkdir(parents=True, exist_ok=True)

    print(f"EPMC BGC dragnet ({max_hits} hits)\n  {query}", flush=True)
    hits = fetch_epmc_query_results_paginated(
        query, max_results=max_hits, page_size=200, search_delay_sec=0.25
    )
    rows = []
    for h in hits:
        row = _row_from_hit(h, "dragnet_oa")
        pmid = str(row.get("pmid") or "").strip()
        if not pmid.isdigit():
            continue
        rows.append(row)
    print(f"OA MEDLINE hits with PMID: {len(rows)}", flush=True)

    copied = 0
    need_dl: list[dict] = []
    have: list[str] = []
    for row in rows:
        pmid = str(row["pmid"])
        dest = PDF / f"{pmid}.pdf"
        src = _already_have(pmid)
        if src and src.resolve() != dest.resolve():
            shutil.copy2(src, dest)
            copied += 1
            have.append(pmid)
            row["download_status"] = "copied_cache"
        elif dest.is_file():
            have.append(pmid)
            row["download_status"] = "skipped_exists"
        else:
            need_dl.append(row)
    print(f"already on disk {len(have)} (copied {copied}); missing {len(need_dl)}", flush=True)

    to_fetch = need_dl[:dl_max]
    if to_fetch:
        print(f"downloading {len(to_fetch)} OA PDFs…", flush=True)

        def on_progress(done: int, total: int, row: dict) -> None:
            print(
                f"  dl [{done}/{total}] {row.get('pmid')} {row.get('download_status')}",
                flush=True,
            )

        try_download_rows(to_fetch, PDF, skip_existing=True, on_progress=on_progress)

    present_new = []
    for row in to_fetch:
        pmid = str(row.get("pmid") or "")
        dest = PDF / f"{pmid}.pdf"
        if pmid and dest.is_file() and dest.stat().st_size > 1024:
            present_new.append(pmid)
    extract_max = int(os.environ.get("P450_DRAGNET_EXTRACT_MAX") or "40")
    extract_pmids = []
    seen_q: set[str] = set()
    for pmid in present_new + have:
        if pmid in seen_q:
            continue
        seen_q.add(pmid)
        extract_pmids.append(pmid)
        if len(extract_pmids) >= extract_max:
            break
    (OUT / "triage_keep_pmids.txt").write_text(
        "\n".join(extract_pmids) + ("\n" if extract_pmids else ""),
        encoding="utf-8",
    )
    (OUT / "all_local_pmids.txt").write_text(
        "\n".join(sorted({p.stem for p in PDF.glob('*.pdf')})) + "\n",
        encoding="utf-8",
    )
    meta_by = {str(r.get("pmid") or ""): r for r in rows}
    triage = []
    for pmid in extract_pmids:
        r = meta_by.get(pmid, {})
        triage.append(
            {
                "pathway_id": "dragnet",
                "pmid": pmid,
                "doi": r.get("doi") or "",
                "title": r.get("title") or "",
                "year": r.get("year") or "",
                "is_open_access": "Y",
                "decision": "KEEP",
                "reason": "dragnet_oa",
                "abstract_chars": "0",
            }
        )
    with (OUT / "triage.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "pathway_id",
                "pmid",
                "doi",
                "title",
                "year",
                "is_open_access",
                "decision",
                "reason",
                "abstract_chars",
            ],
        )
        w.writeheader()
        w.writerows(triage)
    write_csv(rows, OUT / "epmc_hits.csv")
    print(f"PDFs in dragnet dir {len(list(PDF.glob('*.pdf')))} → {PDF}")
    print(f"new this run {len(present_new)}; extract queue {len(extract_pmids)}")
    print(
        f"extract: P450_ORGANISM_SCOPE=biosynth_microbe P450_PHASE2_DIR={OUT} "
        "python scripts/extract_phase2_biosynthetic_events.py"
    )


if __name__ == "__main__":
    main()
