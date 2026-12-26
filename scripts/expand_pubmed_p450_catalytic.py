#!/usr/bin/env python3
"""Expand PubMed P450 catalytic PMID list via year-sliced esearch (retstart-safe).

Continues from an existing pubmed_p450_catalytic_pmids.txt, walks publication
years backward, and checkpoints new metadata into pubmed_p450_catalytic_meta.jsonl.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from download_pubmed_p450_catalytic import (  # noqa: E402
    _DEFAULT_QUERY,
    _delay,
    append_meta_checkpoint,
    efetch_meta,
    load_meta_checkpoint,
    pubmed_count,
    pubmed_esearch_all,
)

OUT = ROOT / "output"
PMID_LIST = OUT / "pubmed_p450_catalytic_pmids.txt"
META = OUT / "pubmed_p450_catalytic_meta.jsonl"


def load_pmids(path: Path) -> list[str]:
    if not path.is_file():
        return []
    seen: set[str] = set()
    out: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        pid = line.strip()
        if pid.isdigit() and pid not in seen:
            seen.add(pid)
            out.append(pid)
    return out


def year_slice_ids(base_query: str, year: int) -> list[str]:
    term = f"({base_query}) AND ({year}[pdat])"
    return pubmed_esearch_all(term, max_results=9999)


def main() -> None:
    base = (os.environ.get("P450_PUBMED_QUERY") or _DEFAULT_QUERY).strip()
    target = int(os.environ.get("P450_PUBMED_MAX", "36000"))
    start_year = int(os.environ.get("P450_EXPAND_START_YEAR", "2008"))
    end_year = int(os.environ.get("P450_EXPAND_END_YEAR", "1950"))
    efetch_chunk = int(os.environ.get("P450_EFETCH_CHUNK", "200"))
    efetch_batch = int(os.environ.get("P450_EFETCH_BATCH", "50"))

    total_hits = pubmed_count(base)
    target = min(target, total_hits)
    existing = load_pmids(PMID_LIST)
    initial_len = len(existing)
    seen = set(existing)
    print("=== expand PubMed catalytic (year slices) ===", flush=True)
    print(f"pubmed_total={total_hits} target={target} have={len(existing)}", flush=True)

    # If below target, walk years backward from start_year.
    for year in range(start_year, end_year - 1, -1):
        if len(seen) >= target:
            break
        ids = year_slice_ids(base, year)
        new = 0
        for pid in ids:
            if pid not in seen:
                seen.add(pid)
                existing.append(pid)
                new += 1
                if len(seen) >= target:
                    break
        print(
            f"  year={year} got={len(ids)} unique_total={len(seen)} (+{new})",
            flush=True,
        )
        if new == 0 and len(ids) == 0:
            continue

    existing = existing[:target]
    PMID_LIST.write_text("\n".join(existing) + "\n", encoding="utf-8")
    print(
        f"pmid_list={len(existing)} newly_listed={len(existing) - initial_len}",
        flush=True,
    )
    print(f"wrote {PMID_LIST} ({len(existing)} PMIDs)", flush=True)

    cached = load_meta_checkpoint(META)
    need = [p for p in existing if p not in cached]
    print(f"meta have={len(cached)} need={len(need)}", flush=True)
    if not need:
        print("=== expand done (no new meta) ===", flush=True)
        return

    for i in range(0, len(need), efetch_chunk):
        part = need[i : i + efetch_chunk]
        rows = efetch_meta(part, batch_size=efetch_batch)
        append_meta_checkpoint(META, rows)
        for rec in rows:
            cached[rec["pmid"]] = rec
        print(
            f"  meta {min(i + efetch_chunk, len(need))}/{len(need)} cache={len(cached)}",
            flush=True,
        )
        if i + efetch_chunk < len(need):
            _delay()

    print("=== expand done ===", flush=True)
    print(f"final_pmids={len(existing)} final_meta={len(cached)}", flush=True)


if __name__ == "__main__":
    main()
