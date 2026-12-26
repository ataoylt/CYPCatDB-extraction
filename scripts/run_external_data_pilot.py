#!/usr/bin/env python3
"""
External Data Enrichment pilot — discover GitHub/Zenodo/etc. from Gold-E literature.

Usage:
  python scripts/run_external_data_pilot.py --sample 50
  python scripts/run_external_data_pilot.py --sample 50 --stage-github
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

SSOT = ROOT / "output/provenance/PCYPCatDB_provenance_v3.csv"
STAGING = ROOT / "external_staging"
OUT_TSV = ROOT / "output/releases/PCYPCatDB_modular/external_source.tsv"
REPORT = ROOT / "output/external_data/pilot_report.json"


def _load_ssot() -> list[dict[str, str]]:
    with SSOT.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def _gold_e_pmids(rows: list[dict]) -> list[str]:
    pmids: set[str] = set()
    for r in rows:
        if (r.get("data_tier") or "") != "Gold":
            continue
        if (r.get("rc_label_complete") or "").upper() != "Y":
            continue
        p = (r.get("PubMed_ID") or "").strip()
        if p:
            pmids.add(p)
    return sorted(pmids)


def _lit_meta_for_pmid(rows: list[dict], pmid: str) -> dict[str, str]:
    for r in rows:
        if (r.get("PubMed_ID") or "").strip() == pmid:
            return {
                "literature_id": f"LIT_{pmid}",
                "pmid": pmid,
                "doi": (r.get("DOI") or "").strip(),
                "hint_path": (r.get("source_artifact_path") or "").strip(),
                "title": (r.get("文献标题") or "").strip()[:120],
            }
    return {"literature_id": f"LIT_{pmid}", "pmid": pmid, "doi": "", "hint_path": "", "title": ""}


def main() -> None:
    ap = argparse.ArgumentParser(description="External data discovery pilot (Gold-E PMIDs)")
    ap.add_argument("--sample", type=int, default=50, help="Number of unique PMIDs to scan")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--stage-github", action="store_true", help="Download high-value files from discovered GitHub repos")
    ap.add_argument("--relevance-min", type=float, default=0.45, help="Min relevance score for staging")
    ap.add_argument("--include-tool-citations", action="store_true", help="Do not filter generic tool GitHub cites")
    ap.add_argument("--no-crossref", action="store_true")
    args = ap.parse_args()

    from external_data_discovery import (
        EXTERNAL_SOURCE_FIELDS,
        discover_for_literature_filtered,
        filter_relevant_links,
        link_to_external_source_row,
        score_link_relevance,
        stage_github_repo,
    )

    rows = _load_ssot()
    pmids = _gold_e_pmids(rows)
    rng = random.Random(args.seed)
    sample = pmids if args.sample >= len(pmids) else rng.sample(pmids, args.sample)

    ext_rows: list[dict[str, str]] = []
    ext_counter = 0
    by_type: Counter[str] = Counter()
    papers_with_links = 0
    papers_with_relevant = 0
    total_raw_links = 0
    staging_manifests: list[dict] = []

    for pmid in sample:
        meta = _lit_meta_for_pmid(rows, pmid)
        all_links, relevant_links = discover_for_literature_filtered(
            literature_id=meta["literature_id"],
            pmid=pmid,
            doi=meta["doi"],
            repo_root=ROOT,
            hint_path=meta["hint_path"],
            use_crossref=not args.no_crossref,
            min_relevance=args.relevance_min,
        )
        links = all_links  # 全部记录；低相关标记 review
        total_raw_links += len(all_links)
        if all_links:
            papers_with_links += 1
        if relevant_links:
            papers_with_relevant += 1
        for lk in links:
            ext_counter += 1
            ext_id = f"EXT_{ext_counter:06d}"
            rel = score_link_relevance(lk)
            if rel >= args.relevance_min or args.include_tool_citations:
                status = "discovered"
            else:
                status = "review_low_relevance"
            if args.stage_github and lk.source_type == "GitHub" and rel >= args.relevance_min:
                manifest = stage_github_repo(
                    lk,
                    staging_root=STAGING,
                    pmid=pmid,
                    max_download=args.max_github_downloads,
                )
                staging_manifests.append({"pmid": pmid, **manifest})
                if manifest.get("files"):
                    status = "staged"
                    lk.file_name = manifest["files"][0].get("file_name", "")
            row = link_to_external_source_row(
                lk,
                literature_id=meta["literature_id"],
                pmid=pmid,
                doi=meta["doi"],
                ext_id=ext_id,
                ingestion_status=status,
            )
            row["relevance_score"] = f"{rel:.3f}"
            if staging_manifests and lk.source_type == "GitHub":
                row["commit_sha"] = staging_manifests[-1].get("commit_sha", "")
            ext_rows.append(row)
            by_type[lk.source_type] += 1

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    fields = list(EXTERNAL_SOURCE_FIELDS) + ["relevance_score"]
    with OUT_TSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(ext_rows)

    report = {
        "pilot": "External Data Enrichment",
        "sample_pmids": len(sample),
        "papers_with_any_external_links": papers_with_links,
        "papers_with_relevant_data_links": papers_with_relevant,
        "total_links_raw": total_raw_links,
        "total_links_exported": len(ext_rows),
        "by_source_type": dict(by_type),
        "staging_root": str(STAGING),
        "external_source_tsv": str(OUT_TSV),
        "github_staged": len(staging_manifests),
        "sample_pmids_list": sample,
    }
    REPORT.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
