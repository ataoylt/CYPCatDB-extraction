"""
批量从 Europe PMC 检索文献并尝试下载 PDF（支持分页、断点续跑）。

环境变量：
  P450_BULK_DOWNLOAD_TARGET   目标条数（元数据检索数，默认 1000）
  P450_EPMC_QUERY             检索式（默认偏开放获取以提高 PDF 成功率）
  P450_BULK_PAGE_SIZE         每页条数（默认 500，最大 1000）
  P450_BULK_SEARCH_DELAY_SEC  检索分页间隔（默认 0.35）
  P450_BULK_DOWNLOAD_DELAY_SEC  每篇 PDF 下载间隔（默认 0.15）
  P450_BULK_MANIFEST          清单 CSV 路径（默认 output/literature_bulk_manifest.csv）
"""

from __future__ import annotations

import csv
import os
import time
from pathlib import Path
from typing import Any

from literature_pipeline import (
    _merge_key,
    _row_from_hit,
    fetch_epmc_query_results_paginated,
    mark_row_if_pdf_exists,
    refresh_row_for_download,
    row_has_valid_pdf,
    try_download_rows,
    write_csv,
)

_DEFAULT_BULK_QUERY = "CYP450 AND plant AND OPEN_ACCESS:Y"

def _strict_filter_enabled() -> bool:
    v = (os.environ.get("P450_BULK_STRICT_FILTER") or "").strip().lower()
    return v in ("1", "true", "yes", "on")


def _fetch_cap() -> int:
    raw = (os.environ.get("P450_BULK_FETCH_CAP") or "").strip()
    if raw:
        try:
            return max(100, min(int(raw), 10000))
        except ValueError:
            pass
    return 2500


def _resolve_bulk_query() -> str:
    explicit = (
        os.environ.get("P450_EPMC_QUERY", "").strip()
        or os.environ.get("P450_RESEARCH_QUERY", "").strip()
    )
    if explicit:
        return explicit
    if _strict_filter_enabled():
        from literature_search_strategy import build_epmc_query

        oa = (os.environ.get("P450_BULK_OPEN_ACCESS_ONLY") or "").strip().lower() in (
            "1",
            "true",
            "yes",
        )
        return build_epmc_query(open_access=oa)
    return _DEFAULT_BULK_QUERY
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


def _env_int(name: str, default: int) -> int:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        return int(raw)
    except ValueError:
        return default


def _env_float(name: str, default: float) -> float:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        return float(raw)
    except ValueError:
        return default


def _bulk_query() -> str:
    return _resolve_bulk_query()


def _manifest_path(repo_root: Path) -> Path:
    raw = (os.environ.get("P450_BULK_MANIFEST") or "").strip()
    if raw:
        p = Path(raw).expanduser()
        return p if p.is_absolute() else (repo_root / p)
    return repo_root / "output" / "literature_bulk_manifest.csv"


def _load_existing_pmids(manifest: Path, pdf_dir: Path) -> set[str]:
    seen: set[str] = set()
    if manifest.is_file():
        with manifest.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                pid = str(row.get("pmid") or "").strip()
                if pid:
                    seen.add(pid)
    for pdf in pdf_dir.glob("*.pdf"):
        stem = pdf.stem
        if stem.isdigit():
            seen.add(stem)
    return seen


def run_bulk_download(repo_root: Path) -> dict[str, Any]:
    target = _env_int("P450_BULK_DOWNLOAD_TARGET", 1000)
    target = max(1, min(target, 10000))
    page_size = _env_int("P450_BULK_PAGE_SIZE", 500)
    search_delay = _env_float("P450_BULK_SEARCH_DELAY_SEC", 0.35)
    download_delay = _env_float("P450_BULK_DOWNLOAD_DELAY_SEC", 0.15)
    query = _bulk_query()

    out_dir = repo_root / "output"
    pdf_dir = out_dir / "pdfs"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    manifest = _manifest_path(repo_root)
    manifest.parent.mkdir(parents=True, exist_ok=True)

    strict = _strict_filter_enabled()
    fetch_max = _fetch_cap() if strict else target
    print(f"批量下载：目标 {target} 条元数据" + ("（严格过滤）" if strict else ""))
    print(f"检索式：{query}")
    print(f"PDF 目录：{pdf_dir.resolve()}")
    print(f"清单文件：{manifest.resolve()}")
    print("正在从 Europe PMC 分页拉取…", flush=True)

    hits = fetch_epmc_query_results_paginated(
        query,
        max_results=fetch_max,
        page_size=page_size,
        search_delay_sec=search_delay,
    )
    if strict:
        from literature_search_strategy import filter_hits_strict

        hits, fstats = filter_hits_strict(hits, target=target)
        print(
            f"严格过滤：拉取 {fstats['fetched']} → 保留 {fstats['kept']} "
            f"(黑名单 {fstats['blacklist']}, 纯组学水文 {fstats['genome_water']})",
            flush=True,
        )
    print(f"检索命中 {len(hits)} 条（请求上限 {target}）", flush=True)

    rows = [_row_from_hit(h, "bulk_epmc") for h in hits]
    existing_pmids = _load_existing_pmids(manifest, pdf_dir)
    if existing_pmids:
        before = len(rows)
        rows = [r for r in rows if str(r.get("pmid") or "") not in existing_pmids]
        print(f"跳过清单/目录中已有 PMID：{before - len(rows)} 条，待下载尝试 {len(rows)} 条", flush=True)

    stats = {"downloaded": 0, "skipped_exists": 0, "failed": 0, "no_pdf_link": 0}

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
        if done % 25 == 0 or done == total:
            pdf_count = len(list(pdf_dir.glob("*.pdf")))
            print(
                f"  [{done}/{total}] PDF 目录共 {pdf_count} 个文件 | "
                f"新下 {stats['downloaded']} | 已有 {stats['skipped_exists']} | "
                f"失败 {stats['failed']} | 无链接 {stats['no_pdf_link']}",
                flush=True,
            )
        if download_delay > 0 and st in ("downloaded", "failed"):
            time.sleep(download_delay)

    t0 = time.time()
    try_download_rows(rows, pdf_dir, skip_existing=True, on_progress=on_progress)

    # 合并写入清单（保留历史记录）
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
            prior[key] = {k: str(r.get(k, "")) for k in _MANIFEST_COLS}

    merged = list(prior.values())
    write_csv(merged, manifest)

    summary_path = out_dir / "literature_bulk_summary.txt"
    pdf_total = len(list(pdf_dir.glob("*.pdf")))
    elapsed = time.time() - t0
    summary = (
        f"query={query}\n"
        f"target={target}\n"
        f"metadata_fetched={len(hits)}\n"
        f"attempted_this_run={len(rows)}\n"
        f"pdf_files_in_dir={pdf_total}\n"
        f"downloaded_new={stats['downloaded']}\n"
        f"skipped_exists={stats['skipped_exists']}\n"
        f"failed={stats['failed']}\n"
        f"no_pdf_link={stats['no_pdf_link']}\n"
        f"elapsed_sec={elapsed:.0f}\n"
        f"manifest={manifest}\n"
    )
    summary_path.write_text(summary, encoding="utf-8")
    print("\n" + summary)
    return {
        "hits": len(hits),
        "pdf_total": pdf_total,
        "stats": stats,
        "manifest": str(manifest),
        "summary_path": str(summary_path),
    }


def _load_manifest_rows(manifest: Path) -> list[dict[str, str]]:
    if not manifest.is_file():
        return []
    with manifest.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def _rows_needing_retry(
    rows: list[dict[str, str]], pdf_dir: Path
) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for r in rows:
        st = str(r.get("download_status") or "")
        if row_has_valid_pdf(r, pdf_dir):
            continue
        if st.startswith("failed") or st == "no_pdf_link" or not st:
            out.append(dict(r))
    return out


def run_bulk_retry(repo_root: Path) -> dict[str, Any]:
    """对缺 PDF 或上次失败的条目重新拉链接并下载；最后写出完整清单。"""
    target = _env_int("P450_BULK_DOWNLOAD_TARGET", 1000)
    target = max(1, min(target, 10000))
    refresh_delay = _env_float("P450_BULK_RETRY_REFRESH_DELAY_SEC", 0.25)
    download_delay = _env_float("P450_BULK_DOWNLOAD_DELAY_SEC", 0.15)
    query = _bulk_query()

    out_dir = repo_root / "output"
    pdf_dir = out_dir / "pdfs"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    manifest = _manifest_path(repo_root)

    manifest_rows = _load_manifest_rows(manifest)
    if manifest_rows:
        to_retry = _rows_needing_retry(manifest_rows, pdf_dir)
        all_rows = [dict(r) for r in manifest_rows]
        print(f"从清单读取 {len(all_rows)} 条，需重试 {len(to_retry)} 条", flush=True)
    else:
        print("未找到清单，按原检索式重新拉取元数据…", flush=True)
        hits = fetch_epmc_query_results_paginated(
            query,
            max_results=target,
            page_size=_env_int("P450_BULK_PAGE_SIZE", 500),
            search_delay_sec=_env_float("P450_BULK_SEARCH_DELAY_SEC", 0.35),
        )
        all_rows = [_row_from_hit(h, "bulk_epmc") for h in hits]
        to_retry = [r for r in all_rows if not row_has_valid_pdf(r, pdf_dir)]
        print(f"检索 {len(all_rows)} 条，缺 PDF {len(to_retry)} 条", flush=True)

    if not to_retry:
        print("没有需要重试的条目。")
        for i, r in enumerate(all_rows):
            all_rows[i] = mark_row_if_pdf_exists(r, pdf_dir)
        write_csv(all_rows, manifest)
        return {"retry": 0, "pdf_total": len(list(pdf_dir.glob("*.pdf")))}

    print(f"刷新 {len(to_retry)} 条元数据与 PDF 链接…", flush=True)
    refreshed: list[dict[str, Any]] = []
    for i, r in enumerate(to_retry, 1):
        refreshed.append(refresh_row_for_download(r))
        if refresh_delay > 0 and i < len(to_retry):
            time.sleep(refresh_delay)
    to_retry = refreshed

    stats = {"downloaded": 0, "skipped_exists": 0, "failed": 0, "no_pdf_link": 0}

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
        if done % 25 == 0 or done == total:
            pdf_count = len(list(pdf_dir.glob("*.pdf")))
            print(
                f"  重试 [{done}/{total}] PDF 目录 {pdf_count} | "
                f"新下 {stats['downloaded']} | 仍失败 {stats['failed']} | 无链接 {stats['no_pdf_link']}",
                flush=True,
            )
        if download_delay > 0 and st in ("downloaded", "failed"):
            time.sleep(download_delay)

    t0 = time.time()
    try_download_rows(to_retry, pdf_dir, skip_existing=True, on_progress=on_progress)

    retry_by_key = {_merge_key(r): r for r in to_retry}
    if not manifest_rows:
        for i, r in enumerate(all_rows):
            k = _merge_key(r)
            if k in retry_by_key:
                all_rows[i] = {col: str(retry_by_key[k].get(col, "")) for col in _MANIFEST_COLS}
            else:
                all_rows[i] = mark_row_if_pdf_exists(all_rows[i], pdf_dir)
    else:
        merged: list[dict[str, str]] = []
        for r in all_rows:
            k = _merge_key(r)
            if k in retry_by_key:
                merged.append({col: str(retry_by_key[k].get(col, "")) for col in _MANIFEST_COLS})
            else:
                merged.append(mark_row_if_pdf_exists(r, pdf_dir))
        all_rows = merged

    write_csv(all_rows, manifest)
    pdf_total = len(list(pdf_dir.glob("*.pdf")))
    summary_path = out_dir / "literature_bulk_retry_summary.txt"
    summary = (
        f"retry_attempted={len(to_retry)}\n"
        f"downloaded_new={stats['downloaded']}\n"
        f"failed={stats['failed']}\n"
        f"no_pdf_link={stats['no_pdf_link']}\n"
        f"pdf_files_in_dir={pdf_total}\n"
        f"manifest_rows={len(all_rows)}\n"
        f"elapsed_sec={time.time() - t0:.0f}\n"
    )
    summary_path.write_text(summary, encoding="utf-8")
    print("\n" + summary)
    print(f"清单已更新: {manifest.resolve()}")
    return {"stats": stats, "pdf_total": pdf_total, "manifest": str(manifest)}


def _default_pmid_list_path(repo_root: Path) -> Path:
    return repo_root / "uniprot_plant_p450_pmids.txt"


def run_bulk_download_pmids(
    repo_root: Path,
    pmid_file: Path | None = None,
) -> dict[str, Any]:
    """
    从 PMID 列表文件批量拉元数据并下载 PDF（默认 uniprot_plant_p450_pmids.txt）。
    清单默认 output/campaigns/uniprot_plant_p450_manifest.csv（可用 P450_BULK_MANIFEST 覆盖）。
    """
    from literature_pipeline import (
        _row_from_hit,
        fetch_hits_for_pmid_list_batched,
        load_pmids_from_file,
        try_download_rows,
        write_csv,
    )

    path = (pmid_file or _default_pmid_list_path(repo_root)).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"PMID 列表不存在: {path}")

    pmids = load_pmids_from_file(path)
    if not pmids:
        raise ValueError(f"PMID 列表为空: {path}")

    download_delay = _env_float("P450_BULK_DOWNLOAD_DELAY_SEC", 0.15)
    search_delay = _env_float("P450_BULK_SEARCH_DELAY_SEC", 0.35)
    chunk = _env_int("P450_PMID_BATCH_CHUNK", 80)

    out_dir = repo_root / "output"
    pdf_dir = out_dir / "pdfs"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    manifest = _manifest_path(repo_root)
    if not (os.environ.get("P450_BULK_MANIFEST") or "").strip():
        manifest = out_dir / "campaigns" / "uniprot_plant_p450_manifest.csv"
    manifest.parent.mkdir(parents=True, exist_ok=True)

    print(f"PMID 列表：{path.name}，共 {len(pmids)} 条")
    print(f"PDF 目录：{pdf_dir.resolve()}")
    print(f"清单文件：{manifest.resolve()}")
    print("正在从 Europe PMC 批量拉取元数据…", flush=True)

    hits, meta_stats = fetch_hits_for_pmid_list_batched(
        pmids, chunk_size=chunk, search_delay_sec=search_delay
    )
    print(
        f"元数据：请求 {meta_stats['requested']} | Europe PMC 命中 {meta_stats['epmc_hit']} | "
        f"未命中 {meta_stats['miss']}",
        flush=True,
    )

    rows = [_row_from_hit(h, "uniprot_pmid_list") for h in hits]
    # 未命中条目仍写入清单，便于手动下载
    hit_set = {str(r.get("pmid") or "") for r in rows}
    for pid in pmids:
        if pid not in hit_set:
            rows.append(
                {
                    "doi": "",
                    "pmid": pid,
                    "pmcid": "",
                    "title": "",
                    "journal": "",
                    "year": "",
                    "is_open_access": "",
                    "pdf_url_resolved": "",
                    "source_hint": "pmid_epmc_miss",
                    "download_status": "no_epmc_metadata",
                    "local_pdf_path": "",
                    "notes": "Europe PMC 未返回该 PMID",
                }
            )

    from literature_pipeline import row_has_valid_pdf

    before = len(rows)
    to_dl = [r for r in rows if not row_has_valid_pdf(r, pdf_dir)]
    if before != len(to_dl):
        print(f"跳过本地已有 PDF：{before - len(to_dl)} 条，待下载尝试 {len(to_dl)} 条", flush=True)

    stats = {"downloaded": 0, "skipped_exists": 0, "failed": 0, "no_pdf_link": 0}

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
        if done % 25 == 0 or done == total:
            pdf_count = len(list(pdf_dir.glob("*.pdf")))
            print(
                f"  [{done}/{total}] PDF 目录共 {pdf_count} | 新下 {stats['downloaded']} | "
                f"已有 {stats['skipped_exists']} | 失败 {stats['failed']} | 无链接 {stats['no_pdf_link']}",
                flush=True,
            )
        if download_delay > 0 and st in ("downloaded", "failed"):
            time.sleep(download_delay)

    t0 = time.time()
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
            prior[key] = {k: str(r.get(k, "")) for k in _MANIFEST_COLS}
    merged = list(prior.values())
    write_csv(merged, manifest)

    missing_csv = manifest.parent / "uniprot_plant_p450_manual_download.csv"
    from literature_pipeline import row_has_valid_pdf

    miss_rows = []
    for r in merged:
        if not row_has_valid_pdf(r, pdf_dir):
            miss_rows.append(
                {
                    "pmid": r.get("pmid", ""),
                    "doi": r.get("doi", ""),
                    "title": str(r.get("title", ""))[:500],
                    "journal": r.get("journal", ""),
                    "year": r.get("year", ""),
                    "download_status": r.get("download_status", ""),
                    "pdf_url_resolved": r.get("pdf_url_resolved", ""),
                }
            )
    if miss_rows:
        with missing_csv.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(miss_rows[0].keys()))
            w.writeheader()
            w.writerows(miss_rows)

    pdf_total = len(list(pdf_dir.glob("*.pdf")))
    elapsed = time.time() - t0
    summary = (
        f"uniprot_pmid_bulk\n"
        f"pmid_file={path}\n"
        f"requested={len(pmids)}\n"
        f"epmc_hit={meta_stats['epmc_hit']}\n"
        f"downloaded={stats['downloaded']}\n"
        f"skipped_exists={stats['skipped_exists']}\n"
        f"failed={stats['failed']}\n"
        f"no_pdf_link={stats['no_pdf_link']}\n"
        f"manual_missing={len(miss_rows)}\n"
        f"pdf_files_in_dir={pdf_total}\n"
        f"elapsed_sec={elapsed:.0f}\n"
    )
    (out_dir / "uniprot_pmid_bulk_summary.txt").write_text(summary, encoding="utf-8")
    print("\n" + summary)
    print(f"清单: {manifest.resolve()}")
    if miss_rows:
        print(f"待手动下载: {missing_csv.resolve()} ({len(miss_rows)} 条)")
    return {
        "stats": stats,
        "meta_stats": meta_stats,
        "pdf_total": pdf_total,
        "manifest": str(manifest),
        "manual_missing": str(missing_csv) if miss_rows else "",
    }
