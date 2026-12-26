#!/usr/bin/env python3
"""
782-literature External/Supplementary Data Discovery Audit.

Pipeline stage: Literature → Discovery Audit (no SSOT merge, no staging download)

Channels:
  1. Fulltext / supplementary explicit links
  2. Crossref DOI relationships
  3. DataCite dataset DOI relationships
  4. GitHub / Zenodo / Figshare / Dryad / OSF resource identification

Usage:
  python scripts/run_external_data_discovery_audit.py
  python scripts/run_external_data_discovery_audit.py --limit 20 --no-probe-files
  python scripts/run_external_data_discovery_audit.py --no-crossref --no-datacite
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

LITERATURE_TSV = ROOT / "output/releases/PCYPCatDB_modular/literature.tsv"
SSOT = ROOT / "output/provenance/PCYPCatDB_provenance_v3.csv"
OUT_DIR = ROOT / "output/external_data"
AUDIT_TSV = OUT_DIR / "external_discovery_audit.tsv"
SUMMARY_TSV = OUT_DIR / "literature_discovery_summary.tsv"
REPORT_JSON = OUT_DIR / "discovery_audit_report.json"


def _load_literature() -> list[dict[str, str]]:
    with LITERATURE_TSV.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _load_ssot() -> list[dict[str, str]]:
    with SSOT.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def _doi_map_from_ssot(rows: list[dict[str, str]]) -> dict[str, str]:
    m: dict[str, str] = {}
    for r in rows:
        pmid = (r.get("PubMed_ID") or "").strip()
        doi = (r.get("DOI") or "").strip()
        if pmid and doi and pmid not in m:
            m[pmid] = doi
    return m


def _build_summary(
    literature: list[dict[str, str]],
    audit_rows: list[dict[str, str]],
    fulltext_flags: dict[str, bool],
) -> list[dict[str, str]]:
    by_pmid: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in audit_rows:
        by_pmid[row["pmid"]].append(row)

    summaries: list[dict[str, str]] = []
    for lit in literature:
        pmid = (lit.get("pmid") or "").strip()
        rows = by_pmid.get(pmid, [])
        types = sorted({r["source_type"] for r in rows})
        scores = [float(r["relevance_score"]) for r in rows if r.get("relevance_score")]
        high_conf = sum(1 for r in rows if r.get("relation_confidence") == "high")
        supp = sum(1 for r in rows if r.get("source_type") == "Supplementary")
        all_fts: set[str] = set()
        for r in rows:
            for ft in (r.get("candidate_file_types") or "").split(";"):
                if ft:
                    all_fts.add(ft)
        best = max(scores) if scores else 0.0
        if high_conf:
            status = "high_priority"
        elif rows:
            status = "review"
        else:
            status = "none"

        summaries.append(
            {
                "literature_id": lit.get("literature_id") or f"LIT_{pmid}",
                "pmid": pmid,
                "doi": lit.get("doi") or "",
                "title": (lit.get("title") or "")[:200],
                "has_fulltext": "Y" if fulltext_flags.get(pmid) else "N",
                "has_external_source": "Y" if rows else "N",
                "n_sources_total": str(len(rows)),
                "n_high_confidence": str(high_conf),
                "n_supplementary_signals": str(supp),
                "source_types": ";".join(types),
                "best_relevance_score": f"{best:.3f}",
                "candidate_file_types": ";".join(sorted(all_fts)),
                "review_status": status,
            }
        )
    return summaries


def _build_report(
    literature: list[dict[str, str]],
    audit_rows: list[dict[str, str]],
    summaries: list[dict[str, str]],
    *,
    elapsed_sec: float,
) -> dict:
    n_lit = len(literature)
    papers_any = sum(1 for s in summaries if s["has_external_source"] == "Y")
    papers_high = sum(1 for s in summaries if s["n_high_confidence"] != "0" and int(s["n_high_confidence"]) > 0)
    by_type = Counter(r["source_type"] for r in audit_rows)
    high_conf_links = [r for r in audit_rows if r.get("relation_confidence") == "high"]

    def _count_file_group(grp: str) -> int:
        return sum(1 for r in audit_rows if grp in (r.get("candidate_file_types") or ""))

    def _count_signal(field: str) -> int:
        return sum(1 for r in audit_rows if r.get(field) == "Y")

    supp_structured = sum(
        1
        for r in audit_rows
        if r.get("source_type") == "Supplementary" and r.get("candidate_file_types")
    )

    return {
        "audit": "External/Supplementary Data Discovery Audit",
        "date": date.today().isoformat(),
        "elapsed_seconds": round(elapsed_sec, 1),
        "literature_total": n_lit,
        "statistics": {
            "literature_total": n_lit,
            "papers_with_any_external_source": papers_any,
            "papers_with_high_confidence_author_data": papers_high,
            "total_discovered_links": len(audit_rows),
            "high_confidence_links": len(high_conf_links),
            "by_source_type": dict(by_type),
            "github": by_type.get("GitHub", 0),
            "zenodo": by_type.get("Zenodo", 0),
            "figshare_dryad_osf": (
                by_type.get("Figshare", 0) + by_type.get("Dryad", 0) + by_type.get("OSF", 0)
            ),
            "crossref_datacite_dataset": (
                by_type.get("CrossrefDataset", 0) + by_type.get("DataCiteDataset", 0)
            ),
            "supplementary_signals": by_type.get("Supplementary", 0),
            "supplementary_with_structured_hint": supp_structured,
            "directly_downloadable": sum(1 for r in audit_rows if r.get("directly_downloadable") == "Y"),
            "csv_tsv_xlsx": _count_file_group("csv_tsv_xlsx"),
            "sdf_smi_mol": _count_file_group("sdf_smi_mol"),
            "fasta": _count_file_group("fasta"),
            "zip_tar_archive": _count_file_group("archive"),
            "may_contain_reaction_site": _count_signal("may_contain_reaction_site"),
            "may_contain_kinetics": _count_signal("may_contain_kinetics"),
            "may_contain_accession": _count_signal("may_contain_accession"),
        },
        "discovery_methods": dict(Counter(r.get("discovery_method", "") for r in audit_rows)),
        "relation_confidence": dict(Counter(r.get("relation_confidence", "") for r in audit_rows)),
        "outputs": {
            "audit_tsv": str(AUDIT_TSV),
            "summary_tsv": str(SUMMARY_TSV),
            "report_json": str(REPORT_JSON),
        },
        "notes": [
            "Discovery audit only — no SSOT merge, no file download.",
            "High-confidence = relation_confidence=high (availability + DOI relation + entity/file evidence).",
            "Supplementary table mentions counted even without URL.",
        ],
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="782-literature external data discovery audit")
    ap.add_argument("--limit", type=int, default=0, help="Limit literature count (0 = all)")
    ap.add_argument("--no-crossref", action="store_true")
    ap.add_argument("--no-datacite", action="store_true")
    ap.add_argument("--no-probe-files", action="store_true", help="Skip remote file-type probing")
    ap.add_argument("--sleep", type=float, default=0.12, help="Seconds between API-heavy papers")
    args = ap.parse_args()

    from external_data_discovery import (
        DISCOVERY_AUDIT_FIELDS,
        LITERATURE_AUDIT_SUMMARY_FIELDS,
        build_paper_contexts_from_rows,
        discover_audit_for_literature,
    )

    literature = _load_literature()
    ssot_rows = _load_ssot()
    doi_extra = _doi_map_from_ssot(ssot_rows)
    paper_ctx = build_paper_contexts_from_rows(ssot_rows)

    if args.limit > 0:
        literature = literature[: args.limit]

    audit_rows: list[dict[str, str]] = []
    fulltext_flags: dict[str, bool] = {}
    t0 = time.time()

    for i, lit in enumerate(literature, start=1):
        pmid = (lit.get("pmid") or "").strip()
        doi = (lit.get("doi") or doi_extra.get(pmid) or "").strip()
        lit_id = lit.get("literature_id") or f"LIT_{pmid}"
        paper = paper_ctx.get(pmid)

        rows, has_ft = discover_audit_for_literature(
            literature_id=lit_id,
            pmid=pmid,
            doi=doi,
            repo_root=ROOT,
            paper=paper,
            use_crossref=not args.no_crossref,
            use_datacite=not args.no_datacite,
            probe_files=not args.no_probe_files,
        )
        audit_rows.extend(rows)
        fulltext_flags[pmid] = has_ft

        if not args.no_crossref or not args.no_datacite:
            if doi:
                time.sleep(args.sleep)

        if i % 50 == 0:
            print(f"  [{i}/{len(literature)}] links={len(audit_rows)}", flush=True)

    summaries = _build_summary(literature, audit_rows, fulltext_flags)
    elapsed = time.time() - t0
    report = _build_report(literature, audit_rows, summaries, elapsed_sec=elapsed)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with AUDIT_TSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(DISCOVERY_AUDIT_FIELDS), delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(audit_rows)

    with SUMMARY_TSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(LITERATURE_AUDIT_SUMMARY_FIELDS), delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(summaries)

    REPORT_JSON.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    stats = report["statistics"]
    print("\n=== Discovery Audit Summary ===")
    print(f"Literature total:              {stats['literature_total']}")
    print(f"Papers with any external:      {stats['papers_with_any_external_source']}")
    print(f"High-confidence author data:     {stats['papers_with_high_confidence_author_data']}")
    print(f"GitHub / Zenodo / Fig+Dry+OSF:   {stats['github']} / {stats['zenodo']} / {stats['figshare_dryad_osf']}")
    print(f"Supplementary signals:         {stats['supplementary_signals']}")
    print(f"CSV/TSV/XLSX hints:              {stats['csv_tsv_xlsx']}")
    print(f"SDF/SMI/MOL hints:               {stats['sdf_smi_mol']}")
    print(f"FASTA hints:                     {stats['fasta']}")
    print(f"May contain kinetics:            {stats['may_contain_kinetics']}")
    print(f"May contain reaction site:       {stats['may_contain_reaction_site']}")
    print(f"Elapsed:                         {elapsed:.1f}s")
    print(f"\nReport → {REPORT_JSON}")


if __name__ == "__main__":
    main()
