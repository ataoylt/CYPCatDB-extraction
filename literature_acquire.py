"""
PubMed 自动化检索 → 摘要预过滤 → OA PDF 批量下载 → 喂给 Crew 抽取管线。

环境变量：
  P450_ENTREZ_EMAIL / ENTREZ_EMAIL     NCBI Entrez 联系邮箱（必填）
  P450_ACQUIRE_QUERY                   自定义 PubMed 检索式
  P450_ACQUIRE_PRESET                  terpenoid | strategy1（默认 terpenoid）
  P450_ACQUIRE_MAX                     检索上限（默认 500）
  P450_ACQUIRE_MIN_TIER                high | medium（默认 high，medium 含 pathway 类）
  P450_ACQUIRE_DOWNLOAD                1/0 是否自动下载 OA PDF（默认 1）
  P450_NCBI_DELAY_SEC                  Entrez 请求间隔（默认 0.34）
  P450_ACQUIRE_SOURCE                pubmed | epmc（默认 epmc，覆盖面更广）
  P450_ACQUIRE_SINCE_YEAR            仅 epmc：限定首发年份下限，如 2023
  P450_ACQUIRE_OUTPUT_TAG            输出子目录名（默认 gold_acquire）
"""

from __future__ import annotations

import csv
import importlib.util
import json
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

from literature_bulk_download import run_bulk_download_pmids
from literature_search_strategy import (
    build_pubmed_strategy1_query,
    build_pubmed_terpenoid_gold_query,
    build_strategy1_experimental_query,
)

_EUTIL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
_PMID_IN_NAME = re.compile(r"^(\d{6,9})\.pdf$", re.I)
_PMID_IN_LIT = re.compile(r"PMID:(\d{6,9})", re.I)


def _entrez_email() -> str:
    email = (
        os.environ.get("P450_ENTREZ_EMAIL") or os.environ.get("ENTREZ_EMAIL") or ""
    ).strip()
    if not email:
        raise RuntimeError(
            "请设置 P450_ENTREZ_EMAIL 或 ENTREZ_EMAIL（NCBI Entrez 要求提供联系邮箱）"
        )
    return email


def _delay() -> None:
    time.sleep(float(os.environ.get("P450_NCBI_DELAY_SEC", "0.34")))


def _http_get(url: str, timeout: float = 90.0) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "plant-cyp450-crew/2.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def _load_cyp_classifier():
    repo = Path(__file__).resolve().parent
    path = repo / "scripts" / "audit_pending_cyp_relevance.py"
    spec = importlib.util.spec_from_file_location("audit_pending_cyp_relevance", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"无法加载 CYP 审计模块: {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.classify, mod._strip_html


def _resolve_source() -> str:
    return (os.environ.get("P450_ACQUIRE_SOURCE") or "epmc").strip().lower()


def _resolve_query() -> str:
    explicit = (os.environ.get("P450_ACQUIRE_QUERY") or "").strip()
    if explicit:
        q = explicit
    else:
        preset = (os.environ.get("P450_ACQUIRE_PRESET") or "terpenoid").strip().lower()
        src = _resolve_source()
        if preset in ("strategy1", "experimental", "s1"):
            q = (
                build_strategy1_experimental_query(open_access=False)
                if src == "epmc"
                else build_pubmed_strategy1_query()
            )
        elif src == "epmc":
            q = build_strategy1_experimental_query(open_access=False)
        else:
            q = build_pubmed_terpenoid_gold_query()
    since = (os.environ.get("P450_ACQUIRE_SINCE_YEAR") or "").strip()
    if since.isdigit() and _resolve_source() == "epmc":
        q = f'{q} AND FIRST_PDATE:[{since}-01-01 TO 3000]'
    return q


def _epmc_hit_to_paper(hit: dict[str, Any]) -> dict[str, str]:
    journal = str(hit.get("journalTitle") or "").strip()
    if not journal:
        ji = hit.get("journalInfo")
        if isinstance(ji, dict):
            j = ji.get("journal")
            if isinstance(j, dict):
                journal = str(j.get("title") or "").strip()
    return {
        "pmid": str(hit.get("pmid") or "").strip(),
        "title": str(hit.get("title") or "").strip(),
        "abstract": str(hit.get("abstractText") or "").strip(),
        "journal": journal,
        "year": str(hit.get("pubYear") or "").strip(),
        "doi": str(hit.get("doi") or "").strip(),
    }


def epmc_search_papers(query: str, *, max_results: int) -> list[dict[str, str]]:
    from literature_pipeline import fetch_epmc_query_results_paginated

    hits = fetch_epmc_query_results_paginated(query, max_results=max_results)
    papers = [_epmc_hit_to_paper(h) for h in hits]
    return [p for p in papers if p.get("pmid") or p.get("doi")]


def _env_int(name: str, default: int) -> int:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        return int(raw)
    except ValueError:
        return default


def _env_flag(name: str, default: bool = False) -> bool:
    raw = (os.environ.get(name) or "").strip().lower()
    if not raw:
        return default
    return raw in ("1", "true", "yes", "on")


def pubmed_esearch(query: str, *, max_results: int) -> list[str]:
    """PubMed esearch → PMID 列表。"""
    email = _entrez_email()
    params = {
        "db": "pubmed",
        "term": query,
        "retmax": str(max(1, min(max_results, 10000))),
        "retmode": "json",
        "email": email,
        "tool": "plant_cyp450_crew",
    }
    url = f"{_EUTIL}/esearch.fcgi?{urllib.parse.urlencode(params)}"
    raw = _http_get(url)
    data = json.loads(raw)
    ids = data.get("esearchresult", {}).get("idlist") or []
    return [str(x) for x in ids]


def _parse_pubmed_article(article_el: ET.Element) -> dict[str, str]:
    medline = article_el.find("MedlineCitation")
    if medline is None:
        return {}
    pmid_el = medline.find("PMID")
    pmid = (pmid_el.text or "").strip() if pmid_el is not None else ""
    art = medline.find("Article")
    if art is None:
        return {"pmid": pmid, "title": "", "abstract": "", "journal": "", "year": ""}

    title_el = art.find("ArticleTitle")
    title = "".join(title_el.itertext()).strip() if title_el is not None else ""

    abstract_parts: list[str] = []
    abstract_el = art.find("Abstract")
    if abstract_el is not None:
        for ab in abstract_el.findall("AbstractText"):
            label = ab.get("Label") or ab.get("NlmCategory") or ""
            text = "".join(ab.itertext()).strip()
            if label and text:
                abstract_parts.append(f"{label}: {text}")
            elif text:
                abstract_parts.append(text)
    abstract = " ".join(abstract_parts)

    journal = ""
    journal_el = art.find("Journal")
    if journal_el is not None:
        jt = journal_el.find("Title")
        if jt is not None:
            journal = "".join(jt.itertext()).strip()

    year = ""
    if journal_el is not None:
        ji = journal_el.find("JournalIssue")
        if ji is not None:
            pd = ji.find("PubDate")
            if pd is not None:
                y = pd.find("Year")
                if y is not None and y.text:
                    year = y.text.strip()
                elif pd.find("MedlineDate") is not None:
                    year = (pd.find("MedlineDate").text or "")[:4]

    doi = ""
    for id_el in art.findall("ELocationID"):
        if (id_el.get("EIdType") or "").lower() == "doi":
            doi = (id_el.text or "").strip()
            break

    return {
        "pmid": pmid,
        "title": title,
        "abstract": abstract,
        "journal": journal,
        "year": year,
        "doi": doi,
    }


def pubmed_efetch_batch(pmids: list[str], *, batch_size: int = 100) -> list[dict[str, str]]:
    """批量 efetch PubMed XML → 元数据行。"""
    if not pmids:
        return []
    email = _entrez_email()
    rows: list[dict[str, str]] = []
    for i in range(0, len(pmids), batch_size):
        batch = pmids[i : i + batch_size]
        params = {
            "db": "pubmed",
            "id": ",".join(batch),
            "retmode": "xml",
            "email": email,
            "tool": "plant_cyp450_crew",
        }
        url = f"{_EUTIL}/efetch.fcgi?{urllib.parse.urlencode(params)}"
        xml_text = _http_get(url, timeout=120)
        root = ET.fromstring(xml_text)
        for article in root.findall("PubmedArticle"):
            rec = _parse_pubmed_article(article)
            if rec.get("pmid"):
                rows.append(rec)
        if i + batch_size < len(pmids):
            _delay()
    return rows


def collect_known_pmids(repo_root: Path) -> set[str]:
    """已入库 / 已下载 / 已抽取的 PMID，用于去重。"""
    known: set[str] = set()
    pdf_dirs = [
        repo_root / "output" / "pdfs",
        Path.home() / "Desktop" / "pdf",
    ]
    for d in pdf_dirs:
        if not d.is_dir():
            continue
        for p in d.glob("*.pdf"):
            m = _PMID_IN_NAME.match(p.name)
            if m:
                known.add(m.group(1))

    rx_csv = repo_root / "output" / "reactions_from_downloaded_pdfs.csv"
    if rx_csv.is_file():
        with rx_csv.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                lit = row.get("文献ID") or ""
                for m in _PMID_IN_LIT.finditer(lit):
                    known.add(m.group(1))

    for rel in (
        "literature_manual_download_pending_strategy12.csv",
        "literature_manual_download_pending_strategy3.csv",
        "literature_bulk_manifest.csv",
    ):
        csv_path = repo_root / "output" / rel
        if not csv_path.is_file():
            continue
        with csv_path.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                pid = (row.get("pmid") or row.get("PMID") or "").strip()
                if pid.isdigit():
                    known.add(pid)

    acquire_dir = repo_root / "output" / "acquire"
    if acquire_dir.is_dir():
        for csv_path in acquire_dir.rglob("candidate_*.csv"):
            with csv_path.open(encoding="utf-8-sig", newline="") as f:
                for row in csv.DictReader(f):
                    pid = (row.get("pmid") or "").strip()
                    if pid.isdigit():
                        known.add(pid)
    return known


def score_candidates(
    rows: list[dict[str, str]],
    *,
    min_tier: str = "high",
) -> tuple[list[dict[str, str]], dict[str, int]]:
    classify, strip_html = _load_cyp_classifier()
    allowed = {"high"} if min_tier == "high" else {"high", "medium"}
    stats: dict[str, int] = {
        "input": len(rows),
        "high": 0,
        "medium": 0,
        "review": 0,
        "exclude": 0,
        "kept": 0,
    }
    scored: list[dict[str, str]] = []
    for row in rows:
        title = strip_html(row.get("title") or "")
        abstract = strip_html(row.get("abstract") or "")
        text = f"{title}\n{abstract}".strip()
        verdict, tier, reasons = classify(text)
        enriched = {
            **row,
            "cyp_relevance_verdict": verdict,
            "cyp_relevance_tier": tier,
            "cyp_relevance_reasons": "; ".join(reasons),
        }
        if tier == "high":
            stats["high"] += 1
        elif tier == "medium":
            stats["medium"] += 1
        elif tier in ("review", "low"):
            stats["review"] += 1
        else:
            stats["exclude"] += 1
        if tier in allowed:
            scored.append(enriched)
            stats["kept"] += 1
    return scored, stats


def _write_csv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields: list[str] = []
    for row in rows:
        for k in row:
            if k not in fields:
                fields.append(k)
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def run_literature_acquire(repo_root: Path) -> dict[str, Any]:
    """
    完整前置采集：PubMed 检索 → 摘要漏斗 → 去重 → OA 下载 → 输出 Crew 待抽取列表。
    """
    tag = (os.environ.get("P450_ACQUIRE_OUTPUT_TAG") or "gold_acquire").strip()
    out_dir = repo_root / "output" / "acquire" / tag
    out_dir.mkdir(parents=True, exist_ok=True)

    query = _resolve_query()
    max_results = _env_int("P450_ACQUIRE_MAX", 500)
    min_tier = (os.environ.get("P450_ACQUIRE_MIN_TIER") or "high").strip().lower()
    do_download = _env_flag("P450_ACQUIRE_DOWNLOAD", True)
    source = _resolve_source()

    print(f"{source.upper()} 检索（max={max_results}，min_tier={min_tier}）…")
    print(f"检索式: {query[:220]}{'…' if len(query) > 220 else ''}")

    if source == "pubmed":
        pmids = pubmed_esearch(query, max_results=max_results)
        print(f"PubMed 命中: {len(pmids)} 条 PMID")
        _delay()
        papers = pubmed_efetch_batch(pmids)
        print(f"元数据拉取: {len(papers)} 条")
    else:
        papers = epmc_search_papers(query, max_results=max_results)
        print(f"Europe PMC 命中: {len(papers)} 条（含 PMID/DOI）")

    all_csv = out_dir / "candidate_pubmed_raw.csv"
    _write_csv(papers, all_csv)
    print(f"原始候选 → {all_csv.resolve()}")

    scored, score_stats = score_candidates(papers, min_tier=min_tier)
    print(
        f"摘要预过滤: high={score_stats['high']} medium={score_stats['medium']} "
        f"review={score_stats['review']} exclude={score_stats['exclude']} → 保留 {score_stats['kept']}"
    )

    filtered_csv = out_dir / "candidate_cyp_scored.csv"
    _write_csv(
        [
            {
                **r,
                "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{r.get('pmid')}/"
                if r.get("pmid")
                else "",
                "doi_url": f"https://doi.org/{r.get('doi')}" if r.get("doi") else "",
            }
            for r in scored
        ],
        filtered_csv,
    )
    print(f"过滤后候选 → {filtered_csv.resolve()}")

    known = collect_known_pmids(repo_root)
    novel = []
    for r in scored:
        pmid = (r.get("pmid") or "").strip()
        doi = (r.get("doi") or "").strip().replace("/", "_")
        if pmid and pmid in known:
            continue
        pdf_dir = repo_root / "output" / "pdfs"
        if pmid and (pdf_dir / f"{pmid}.pdf").is_file():
            continue
        if doi and (pdf_dir / f"{doi}.pdf").is_file():
            continue
        novel.append(r)
    dup = len(scored) - len(novel)
    print(f"去重: 已有库内 {dup} 条，新候选 {len(novel)} 条")

    novel_csv = out_dir / "candidate_cyp_novel.csv"
    _write_csv(novel, novel_csv)

    pmid_list_path = out_dir / "download_pmids.txt"
    novel_pmids = [r["pmid"] for r in novel if (r.get("pmid") or "").strip()]
    pmid_list_path.write_text("\n".join(novel_pmids) + ("\n" if novel_pmids else ""), encoding="utf-8")

    dl_stats: dict[str, Any] = {}
    pdf_dir = repo_root / "output" / "pdfs"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    if do_download and novel_pmids:
        print(f"自动下载 OA PDF（{len(novel_pmids)} PMID）…")
        manifest = out_dir / "download_manifest.csv"
        os.environ["P450_BULK_MANIFEST"] = str(manifest.relative_to(repo_root))
        dl_stats = run_bulk_download_pmids(repo_root, pmid_file=pmid_list_path)
    doi_only = [
        r for r in novel if not (r.get("pmid") or "").strip() and (r.get("doi") or "").strip()
    ]
    if do_download and doi_only:
        from literature_pipeline import (
            fetch_record_by_doi,
            refresh_row_for_download,
            try_download_rows,
        )

        print(f"尝试 DOI 直链下载（{len(doi_only)} 篇预印本/无 PMID）…")
        dl_rows: list[dict[str, Any]] = []
        for r in doi_only:
            doi = (r.get("doi") or "").strip()
            hit = fetch_record_by_doi(doi) or {}
            row = {
                "doi": doi,
                "pmid": hit.get("pmid") or "",
                "pmcid": hit.get("pmcid") or "",
                "title": r.get("title") or hit.get("title") or "",
                "journal": r.get("journal") or hit.get("journalTitle") or "",
                "year": r.get("year") or hit.get("pubYear") or "",
                "source_hint": "acquire_doi",
                "download_status": "",
                "local_pdf_path": "",
                "notes": "",
            }
            refresh_row_for_download(row)
            dl_rows.append(row)
        doi_stats = {"downloaded": 0, "failed": 0, "no_link": 0}

        def _doi_progress(done: int, total: int, row: dict[str, Any]) -> None:
            st = str(row.get("download_status") or "")
            if st == "downloaded":
                doi_stats["downloaded"] += 1
            elif st == "no_pdf_link":
                doi_stats["no_link"] += 1
            elif st.startswith("failed"):
                doi_stats["failed"] += 1
            if done == total or done % 5 == 0:
                print(
                    f"  DOI [{done}/{total}] 新下 {doi_stats['downloaded']} | "
                    f"失败 {doi_stats['failed']} | 无链接 {doi_stats['no_link']}",
                    flush=True,
                )

        try_download_rows(dl_rows, pdf_dir, skip_existing=True, on_progress=_doi_progress)
        doi_manifest = out_dir / "download_manifest_doi.csv"
        _write_csv(dl_rows, doi_manifest)
        dl_stats = {**dl_stats, "doi_download": doi_stats}
    elif not novel_pmids and not doi_only:
        print("无新文献需下载。")
    elif not do_download:
        print("P450_ACQUIRE_DOWNLOAD=0，跳过自动下载。")

    extract_list = out_dir / "extract_pdf_new_pmids.txt"
    ready_pmids: list[str] = []
    for r in novel:
        pid = (r.get("pmid") or "").strip()
        doi = (r.get("doi") or "").strip().replace("/", "_")
        if pid and (pdf_dir / f"{pid}.pdf").is_file():
            ready_pmids.append(pid)
        elif doi and (pdf_dir / f"{doi}.pdf").is_file():
            ready_pmids.append(doi)
    extract_list.write_text(
        "\n".join(ready_pmids) + ("\n" if ready_pmids else ""), encoding="utf-8"
    )

    summary_lines = [
        f"source={source}",
        f"search_hit={len(papers)}",
        f"metadata_fetched={len(papers)}",
        f"score_high={score_stats['high']}",
        f"score_medium={score_stats['medium']}",
        f"score_kept={score_stats['kept']}",
        f"novel_after_dedup={len(novel)}",
        f"pdf_ready_for_extract={len(ready_pmids)}",
        f"raw_csv={all_csv.name}",
        f"scored_csv={filtered_csv.name}",
        f"novel_csv={novel_csv.name}",
        f"pmid_list={pmid_list_path.name}",
        f"extract_list={extract_list.name}",
    ]
    if dl_stats:
        summary_lines.extend(
            f"download_{k}={v}" for k, v in dl_stats.items() if isinstance(v, (int, str, float))
        )
    summary_path = out_dir / "acquire_summary.txt"
    summary_path.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    manual = out_dir / "manual_download_still_missing.csv"
    if (out_dir / "download_manifest.csv").is_file():
        missing_rows = []
        with (out_dir / "download_manifest.csv").open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                if row.get("pmid") not in set(novel_pmids):
                    continue
                if (row.get("download_status") or "") == "downloaded":
                    continue
                missing_rows.append(row)
        _write_csv(missing_rows, manual)

    print(f"\n采集摘要 → {summary_path.resolve()}")
    if ready_pmids:
        print(
            f"已有 PDF、可立即抽取 {len(ready_pmids)} 篇:\n"
            f"  P450_PDF_EXTRACT_RERUN_LIST={extract_list.relative_to(repo_root)} \\\n"
            f"  python p450_data_crew.py --extract-pdf-new"
        )

    return {
        "out_dir": str(out_dir),
        "source": source,
        "search_hit": len(papers),
        "kept": score_stats["kept"],
        "novel": len(novel),
        "pdf_ready": len(ready_pmids),
        "download": dl_stats,
        "summary": str(summary_path),
    }
