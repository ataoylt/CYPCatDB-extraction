"""
策略三：从近五年植物 CYP 综述的参考文献列表挖掘 PMID，再批量下载 PDF。

流程：检索 Review → 拉取 EPMC references API → 去重 → 下载 → 写入 manifest。
"""

from __future__ import annotations

import csv
import os
import time
import urllib.parse
from pathlib import Path
from typing import Any

from literature_pipeline import (
    _EPMC_SEARCH,
    _http_get_json,
    _row_from_hit,
    fetch_record_by_pmid,
    row_has_valid_pdf,
    try_download_rows,
    write_csv,
)

_EPMC_REST = "https://www.ebi.ac.uk/europepmc/webservices/rest"

_MANIFEST_COLS = [
    "doi",
    "pmid",
    "pmcid",
    "title",
    "journal",
    "year",
    "is_open_access",
    "pdf_url_resolved",
    "download_status",
    "local_pdf_path",
    "source_hint",
    "notes",
]


def _review_search_query(*, years_back: int = 5) -> str:
    from datetime import date

    start_year = date.today().year - max(1, years_back)
    return (
        f'("plant cytochrome P450" OR "plant CYP") AND PUB_TYPE:review '
        f"AND FIRST_PDATE:[{start_year}-01-01 TO *]"
    )


def search_plant_cyp_reviews(*, max_results: int = 40, years_back: int = 5) -> list[dict[str, Any]]:
    query = _review_search_query(years_back=years_back)
    qs = urllib.parse.urlencode(
        {
            "query": query,
            "format": "json",
            "pageSize": str(min(max_results, 1000)),
            "resultType": "core",
            "sort": "CITED desc",
        }
    )
    data = _http_get_json(f"{_EPMC_SEARCH}?{qs}", timeout=90)
    if not data:
        return []
    results = (data.get("resultList") or {}).get("result") or []
    if isinstance(results, dict):
        results = [results]
    out = [h for h in results if isinstance(h, dict) and h.get("pmid")]
    return out[:max_results]


def fetch_references_for_pmid(pmid: str, *, page_size: int = 500) -> list[dict[str, Any]]:
    """Europe PMC /MED/{pmid}/references — returns reference dicts with id=PMID when matched."""
    refs: list[dict[str, Any]] = []
    offset = 1
    while True:
        qs = urllib.parse.urlencode(
            {"format": "json", "pageSize": str(page_size), "offSet": str(offset)}
        )
        url = f"{_EPMC_REST}/MED/{pmid}/references?{qs}"
        data = _http_get_json(url, timeout=90)
        if not data:
            break
        batch = (data.get("referenceList") or {}).get("reference") or []
        if isinstance(batch, dict):
            batch = [batch]
        if not batch:
            break
        refs.extend(batch)
        hit_count = int(data.get("hitCount") or 0)
        if offset + page_size > hit_count:
            break
        offset += page_size
        time.sleep(0.25)
    return refs


def mine_review_references(
    repo_root: Path,
    *,
    max_reviews: int = 25,
    years_back: int = 5,
    download: bool = True,
) -> dict[str, Any]:
    pdf_dir = repo_root / "output" / "pdfs"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    manifest = repo_root / "output" / "campaigns" / "review_reference_mining_manifest.csv"
    manifest.parent.mkdir(parents=True, exist_ok=True)

    reviews = search_plant_cyp_reviews(max_results=max_reviews, years_back=years_back)
    print(f"策略三：找到 {len(reviews)} 篇植物 CYP 综述（近 {years_back} 年）", flush=True)

    ref_pmids: dict[str, dict[str, str]] = {}
    for i, rev in enumerate(reviews, 1):
        rpmid = str(rev.get("pmid") or "")
        rtitle = str(rev.get("title") or "")[:120]
        print(f"  [{i}/{len(reviews)}] 解析参考文献 PMID={rpmid} …", flush=True)
        for ref in fetch_references_for_pmid(rpmid):
            src = str(ref.get("source") or "")
            rid = str(ref.get("id") or "").strip()
            if src != "MED" or not rid.isdigit():
                continue
            if rid not in ref_pmids:
                ref_pmids[rid] = {
                    "pmid": rid,
                    "source_review_pmid": rpmid,
                    "source_review_title": rtitle,
                    "ref_title": str(ref.get("title") or "")[:500],
                    "ref_journal": str(ref.get("journalAbbreviation") or ref.get("journalTitle") or ""),
                    "ref_year": str(ref.get("pubYear") or ""),
                }
        time.sleep(0.35)

    print(f"  综述参考文献去重后 PMID: {len(ref_pmids)}", flush=True)

    rows: list[dict[str, str]] = []
    for rid, meta in ref_pmids.items():
        hit = fetch_record_by_pmid(rid)
        if hit:
            row = _row_from_hit(hit, "review_ref_mining")
        else:
            row = {
                "pmid": rid,
                "doi": "",
                "pmcid": "",
                "title": meta["ref_title"],
                "journal": meta["ref_journal"],
                "year": meta["ref_year"],
                "is_open_access": "",
                "pdf_url_resolved": "",
                "download_status": "",
                "local_pdf_path": "",
                "source_hint": f"review_ref:{meta['source_review_pmid']}",
                "notes": meta["source_review_title"][:200],
            }
        row["source_hint"] = f"review_ref:{meta['source_review_pmid']}"
        row["notes"] = meta["source_review_title"][:200]
        rows.append({k: str(row.get(k, "")) for k in _MANIFEST_COLS})

    stats = {"downloaded": 0, "skipped_exists": 0, "failed": 0, "no_pdf_link": 0}
    if download and rows:
        to_dl = [r for r in rows if not row_has_valid_pdf(r, pdf_dir)]
        print(f"  尝试下载 {len(to_dl)} 篇（已有 PDF 跳过 {len(rows) - len(to_dl)}）", flush=True)
        delay = float(os.environ.get("P450_BULK_DOWNLOAD_DELAY_SEC", "0.15") or "0.15")

        def on_progress(done: int, total: int, row: dict[str, Any]) -> None:
            st = str(row.get("download_status") or "")
            if st == "downloaded":
                stats["downloaded"] += 1
            elif st == "skipped_exists":
                stats["skipped_exists"] += 1
            elif st == "no_pdf_link":
                stats["no_pdf_link"] += 1
            elif st.startswith("failed"):
                stats["failed"] += 1
            if done % 50 == 0 or done == total:
                print(
                    f"    [{done}/{total}] 新下 {stats['downloaded']} | "
                    f"失败 {stats['failed']} | 无链接 {stats['no_pdf_link']}",
                    flush=True,
                )
            if delay > 0 and st in ("downloaded", "failed"):
                time.sleep(delay)

        try_download_rows(to_dl, pdf_dir, skip_existing=True, on_progress=on_progress)

    prior: dict[str, dict[str, str]] = {}
    if manifest.is_file():
        with manifest.open(encoding="utf-8-sig", newline="") as f:
            for old in csv.DictReader(f):
                key = str(old.get("pmid") or old.get("doi") or "").lower()
                if key:
                    prior[key] = old
    for r in rows:
        key = str(r.get("pmid") or r.get("doi") or "").lower()
        if key:
            prior[key] = r
    merged = list(prior.values())
    write_csv(merged, manifest)

    summary = repo_root / "output" / "review_reference_mining_summary.txt"
    summary.write_text(
        f"reviews_scanned={len(reviews)}\n"
        f"unique_ref_pmids={len(ref_pmids)}\n"
        f"manifest_rows={len(merged)}\n"
        f"downloaded={stats['downloaded']}\n"
        f"failed={stats['failed']}\n"
        f"no_pdf_link={stats['no_pdf_link']}\n"
        f"manifest={manifest}\n",
        encoding="utf-8",
    )
    print(f"  清单: {manifest.resolve()}", flush=True)
    return {
        "reviews": len(reviews),
        "ref_pmids": len(ref_pmids),
        "manifest": str(manifest),
        "stats": stats,
    }
