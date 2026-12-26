"""
从文献文本中提取 DOI / PMID，查询 Europe PMC 元数据，尝试下载开放获取 PDF，
并生成 CSV + Markdown 表格；Markdown 另存为 output/literature_identifiers.md。（OMID 非标准标识，本管线按 PMID 处理。）

文献条数来源（可叠加）：
1) 文本中出现的所有 DOI、PMID（及 OMID: 数字）；
2) 环境变量 P450_EXTRA_PMIDS_FILE 指向的文件中列出的 PMID；
3) Europe PMC 批量检索（可选）：默认 P450_LITERATURE_TABLE_SCOPE=user_snippet，**仅**解析 txt/列表中的 DOI/PMID，不广搜。
   需要以前的多篇检索时设 P450_LITERATURE_TABLE_SCOPE=full，或显式配置 P450_EPMC_QUERY。
   也可设 P450_LITERATURE_TABLE_EPMC_DISABLED=1 关闭一切批量检索。

build_rows_from_text 支持可选参数 epmc_query_override / epmc_max_override / extra_pmids_override（Web 用；为 None 时仍读 .env）。
"""

from __future__ import annotations

import csv
import json
import os
import re
import ssl
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

_EPMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
_UNPAYWALL = "https://api.unpaywall.org/v2/{doi}"
# 与 p450_data_crew 中 P450_RESEARCH_QUERY 默认一致；用于表格在未配置任何检索式时仍产出多篇。
_DEFAULT_TABLE_EPMC_FALLBACK_QUERY = "CYP450 AND (triterpene OR saponin) AND plant"


def _literature_table_epmc_disabled() -> bool:
    v = (os.environ.get("P450_LITERATURE_TABLE_EPMC_DISABLED") or "").strip().lower()
    return v in ("1", "true", "yes", "on")


def _literature_table_scope() -> str:
    """user_snippet（默认）：只认正文/文件中的 DOI·PMID；full：允许广域 EPMC 级联。"""
    v = (os.environ.get("P450_LITERATURE_TABLE_SCOPE") or "user_snippet").strip().lower()
    if v in ("full", "broad", "corpus", "epmc"):
        return "full"
    return "user_snippet"


def _user_agent() -> str:
    mail = (os.environ.get("P450_ENTREZ_EMAIL") or os.environ.get("UNPAYWALL_EMAIL") or "literature-pipeline@local").strip()
    return f"plant_cyp450_crew/0.1 (mailto:{mail})"


def _ssl_verify_disabled() -> bool:
    v = (os.environ.get("DEEPSEEK_SSL_VERIFY") or "").strip().lower()
    return v in ("0", "false", "no", "off")


def _http_get_json(url: str, timeout: int = 45, *, retries: int = 4) -> dict[str, Any] | None:
    """GET JSON；对 429/5xx 与瞬时网络错误自动退避重试。"""
    import time

    ctx = ssl.create_default_context()
    if _ssl_verify_disabled():
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
    req = urllib.request.Request(url, headers={"User-Agent": _user_agent(), "Accept": "application/json"})
    backoff = 2.0
    last_err: Exception | None = None
    for attempt in range(max(1, retries)):
        try:
            with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
                raw = resp.read().decode("utf-8", errors="replace")
                return json.loads(raw)
        except urllib.error.HTTPError as e:
            last_err = e
            if e.code in (429, 500, 502, 503, 504) and attempt + 1 < retries:
                time.sleep(backoff)
                backoff = min(backoff * 2, 30.0)
                continue
            return None
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError, OSError) as e:
            last_err = e
            if attempt + 1 < retries:
                time.sleep(backoff)
                backoff = min(backoff * 2, 30.0)
                continue
            return None
    if last_err is not None:
        print(f"  [warn] HTTP JSON 请求失败（已重试 {retries} 次）: {last_err}", flush=True)
    return None


def _clean_doi(s: str) -> str:
    t = s.strip().rstrip(").,;]>'\"")
    t = re.sub(r"^https?://(dx\.)?doi\.org/", "", t, flags=re.I)
    return t


def strip_comment_lines(text: str) -> str:
    """去掉以 # 开头的行（便于在 snippet 里写说明而不被当成 DOI/PMID）。"""
    return "\n".join(
        ln for ln in (text or "").splitlines() if not ln.strip().startswith("#")
    )


def extract_dois(text: str) -> list[str]:
    core = re.compile(r"\b(10\.\d{4,9}/[^\s\])>,\"\'<>]+)", re.I)
    out: list[str] = []
    seen: set[str] = set()
    for m in core.finditer(text or ""):
        d = _clean_doi(m.group(1))
        if d not in seen and len(d) > 7:
            seen.add(d)
            out.append(d)
    return out


def extract_pmids(text: str) -> list[str]:
    patterns = [
        re.compile(r"\bPMID\s*[:#]?\s*(\d{6,9})\b", re.I),
        re.compile(r"\bPubMed\s*[:#]?\s*(\d{6,9})\b", re.I),
        re.compile(r"\bOMID\s*[:#]?\s*(\d{6,9})\b", re.I),
    ]
    seen: set[str] = set()
    out: list[str] = []
    for pat in patterns:
        for m in pat.finditer(text or ""):
            pid = m.group(1)
            if pid not in seen:
                seen.add(pid)
                out.append(pid)
    return out


def _epmc_search(query: str) -> dict[str, Any] | None:
    qs = urllib.parse.urlencode(
        {"query": query, "format": "json", "pageSize": "5", "resultType": "core"}
    )
    return _http_get_json(f"{_EPMC_SEARCH}?{qs}")


def _first_hit(data: dict[str, Any] | None) -> dict[str, Any] | None:
    if not data:
        return None
    rl = data.get("resultList") or {}
    results = rl.get("result") or []
    if isinstance(results, dict):
        results = [results]
    return results[0] if results else None


def fetch_record_by_doi(doi: str) -> dict[str, Any] | None:
    q = f'DOI:"{_clean_doi(doi)}"'
    return _first_hit(_epmc_search(q))


def fetch_record_by_pmid(pmid: str) -> dict[str, Any] | None:
    q = f"ext_id:{pmid} AND src:MED"
    return _first_hit(_epmc_search(q))


def fetch_epmc_query_results(query: str, page_size: int) -> list[dict[str, Any]]:
    """Europe PMC 关键词检索，返回多条命中的 core 记录（需含 pmid 或 doi）。"""
    return fetch_epmc_query_results_paginated(query, max_results=page_size, page_size=page_size)


def fetch_epmc_query_results_paginated(
    query: str,
    *,
    max_results: int = 1000,
    page_size: int = 500,
    search_delay_sec: float = 0.35,
) -> list[dict[str, Any]]:
    """Europe PMC 分页检索（cursorMark），最多返回 max_results 条。"""
    import time

    max_results = max(1, min(int(max_results), 10000))
    page_size = max(1, min(int(page_size), 1000))
    out: list[dict[str, Any]] = []
    seen: set[str] = set()
    cursor = "*"
    while len(out) < max_results:
        take = min(page_size, max_results - len(out))
        qs = urllib.parse.urlencode(
            {
                "query": query,
                "format": "json",
                "pageSize": str(take),
                "resultType": "core",
                "cursorMark": cursor,
            }
        )
        data = _http_get_json(f"{_EPMC_SEARCH}?{qs}", timeout=90)
        if not data:
            break
        rl = data.get("resultList") or {}
        results = rl.get("result") or []
        if isinstance(results, dict):
            results = [results]
        if not results:
            break
        for h in results:
            if not isinstance(h, dict) or not (h.get("pmid") or h.get("doi")):
                continue
            key = str(h.get("pmid") or h.get("doi") or "").lower()
            if not key or key in seen:
                continue
            seen.add(key)
            out.append(h)
            if len(out) >= max_results:
                break
        next_cursor = data.get("nextCursorMark")
        if not next_cursor or next_cursor == cursor:
            break
        cursor = next_cursor
        if search_delay_sec > 0:
            time.sleep(search_delay_sec)
    return out


def _pmids_from_list_file() -> list[str]:
    """从文本文件读取 PMID 列表（一行一个，可含 PMID: 前缀或行内注释 #）。"""
    raw = os.environ.get("P450_EXTRA_PMIDS_FILE", "").strip()
    if not raw:
        return []
    path = Path(raw)
    if not path.is_file():
        return []
    seen: set[str] = set()
    out: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        m = re.search(r"(\d{6,9})", line)
        if m:
            pid = m.group(1)
            if pid not in seen:
                seen.add(pid)
                out.append(pid)
    return out


def _format_hits_as_corpus_chunks(hits: list[dict[str, Any]], *, label_prefix: str = "文献") -> str:
    chunks: list[str] = []
    for i, h in enumerate(hits, 1):
        pmid = str(h.get("pmid") or "")
        doi = str(h.get("doi") or "")
        title = str(h.get("title") or "").replace("\n", " ")[:400]
        ab = str(h.get("abstractText") or "").replace("\n", " ")[:900]
        journal = _journal_title(h)
        year = str(h.get("pubYear") or "")
        chunks.append(
            f"[{label_prefix}{i}] PMID={pmid} DOI={doi} YEAR={year} JOURNAL={journal}\n"
            f"TITLE: {title}\nABSTRACT: {ab}\n"
        )
    return "\n---\n".join(chunks)


def fetch_hits_for_pmids_and_dois(pmids: list[str], dois: list[str]) -> list[dict[str, Any]]:
    """仅按给定 PMID / DOI 从 Europe PMC 拉元数据（用于与用户文献对齐）。"""
    by_key: dict[str, dict[str, Any]] = {}
    for pmid in pmids:
        hit = fetch_record_by_pmid(pmid)
        if hit:
            key = str(hit.get("pmid") or hit.get("doi") or f"pmid:{pmid}")
            by_key[key] = hit
    for doi in dois:
        hit = fetch_record_by_doi(doi)
        if hit:
            key = str(hit.get("pmid") or hit.get("doi") or f"doi:{_clean_doi(doi)}")
            by_key[key] = hit
    return list(by_key.values())


def load_pmids_from_file(path: Path) -> list[str]:
    """从文本文件读取 PMID（一行一个，可含 PMID: 前缀或 # 注释）。"""
    seen: set[str] = set()
    out: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        m = re.search(r"(\d{6,9})", line)
        if m:
            pid = m.group(1)
            if pid not in seen:
                seen.add(pid)
                out.append(pid)
    return out


def fetch_hits_for_pmid_list_batched(
    pmids: list[str],
    *,
    chunk_size: int = 80,
    search_delay_sec: float = 0.35,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """
    按 PMID 列表批量拉 Europe PMC 元数据（分块 OR 检索，避免逐条请求过慢）。
    返回 (hits, stats)；stats 含 requested / epmc_hit / miss。
    """
    import time

    chunk_size = max(10, min(int(chunk_size), 200))
    by_key: dict[str, dict[str, Any]] = {}
    requested = len(pmids)
    for i in range(0, len(pmids), chunk_size):
        chunk = pmids[i : i + chunk_size]
        # 须用括号包裹 OR，否则 Europe PMC 只返回极少数命中
        q = "(" + " OR ".join(f"ext_id:{p}" for p in chunk) + ") AND src:MED"
        batch = fetch_epmc_query_results_paginated(
            q,
            max_results=len(chunk) + 5,
            page_size=min(1000, len(chunk) + 5),
            search_delay_sec=0,
        )
        for h in batch:
            key = str(h.get("pmid") or h.get("doi") or "").lower()
            if key:
                by_key[key] = h
        if search_delay_sec > 0 and i + chunk_size < len(pmids):
            time.sleep(search_delay_sec)
    hit_pmids = {str(h.get("pmid") or "") for h in by_key.values()}
    miss = sum(1 for p in pmids if p not in hit_pmids)
    stats = {"requested": requested, "epmc_hit": len(by_key), "miss": miss}
    return list(by_key.values()), stats


def format_literature_corpus_for_llm(query: str, max_results: int = 15) -> str:
    """
    将 Europe PMC 多篇命中文献格式化为一段上下文，供智能体阅读。
    单关键词/单标签也会返回多条（由检索命中条数决定，上限 max_results）。
    """
    q = (query or "").strip()
    if not q:
        return json.dumps({"error": "empty_query"}, ensure_ascii=False)
    lim = max(1, min(int(max_results), 50))
    hits = fetch_epmc_query_results(q, lim)
    if not hits:
        return json.dumps({"error": "no_hits", "query": q}, ensure_ascii=False)
    body = _format_hits_as_corpus_chunks(hits)
    header = f"Europe PMC 检索式「{q}」共 {len(hits)} 条（上限 {lim}）。以下为逐篇摘录：\n\n"
    return header + body


def format_user_snippet_literature_for_llm(snippet_text: str) -> str:
    """
    仅围绕用户提供的文献片段：先附全文片段，再只拉片段内出现的 PMID/DOI 的 Europe PMC 摘要。
    避免广域关键词检索混入无关论文。
    """
    text = strip_comment_lines(snippet_text or "")
    pmids = extract_pmids(text)
    dois = extract_dois(text)
    for pid in _pmids_from_list_file():
        if pid not in pmids:
            pmids.append(pid)
    parts: list[str] = [
        "【用户文献片段（优先依据，反应信息须能在此找到依据）】\n",
        text.strip() or "（片段为空）",
        "\n",
    ]
    if pmids or dois:
        hits = fetch_hits_for_pmids_and_dois(pmids, dois)
        if hits:
            parts.append(
                f"\n【片段内标识对应的 Europe PMC 摘要，共 {len(hits)} 篇；"
                f"PMID 列表={','.join(pmids) or '无'}；DOI 列表={','.join(dois) or '无'}】\n\n"
            )
            parts.append(_format_hits_as_corpus_chunks(hits, label_prefix="标识文献"))
        else:
            parts.append(
                "\n【Europe PMC 未命中片段中的 PMID/DOI；请仅依据上方用户片段填写表格。】\n"
            )
    else:
        parts.append(
            "\n【片段中未解析到 PMID/DOI；请仅依据上方用户片段填写表格，勿编造文献编号。】\n"
        )
    return "".join(parts)


def _journal_title(hit: dict[str, Any]) -> str:
    ji = hit.get("journalInfo") or {}
    if not isinstance(ji, dict):
        return ""
    j = ji.get("journal") or {}
    return str(j.get("title") or j.get("medlineAbbreviation") or "")


def _pick_pdf_url(hit: dict[str, Any]) -> str | None:
    ft_list = (hit.get("fullTextUrlList") or {}).get("fullTextUrl") or []
    if isinstance(ft_list, dict):
        ft_list = [ft_list]
    for item in ft_list:
        if not isinstance(item, dict):
            continue
        if item.get("documentStyle") == "pdf" and item.get("availabilityCode") == "OA":
            u = item.get("url")
            if u:
                return str(u)
    if str(hit.get("hasPDF", "")).upper() == "Y":
        pmcid = hit.get("pmcid")
        if pmcid:
            return f"https://europepmc.org/articles/{pmcid}?pdf=render"
    return None


def _unpaywall_pdf_url(doi: str) -> str | None:
    email = (os.environ.get("UNPAYWALL_EMAIL") or os.environ.get("P450_ENTREZ_EMAIL") or "").strip()
    if not email:
        return None
    enc = urllib.parse.quote(_clean_doi(doi), safe="")
    url = _UNPAYWALL.format(doi=enc) + f"?email={urllib.parse.quote(email)}"
    data = _http_get_json(url)
    if not data:
        return None
    loc = data.get("best_oa_location") or {}
    if isinstance(loc, dict):
        return loc.get("url_for_pdf") or loc.get("url_for_landing_page")
    return None


def _pmc_slug(pmcid: str) -> str:
    s = str(pmcid).strip()
    if not s:
        return ""
    return s if s.upper().startswith("PMC") else f"PMC{s}"


def _pdf_download_urls(row: dict[str, Any]) -> list[str]:
    """按优先级尝试多个 PDF 入口（Europe PMC 偶发 500 时换 NCBI PMC）。"""
    seen: set[str] = set()
    out: list[str] = []
    for u in [row.get("pdf_url_resolved") or ""]:
        u = str(u).strip()
        if u and u not in seen:
            seen.add(u)
            out.append(u)
    slug = _pmc_slug(row.get("pmcid") or "")
    if slug:
        for u in (
            f"https://europepmc.org/api/getPdf?pmcid={slug}",
            f"https://pmc.ncbi.nlm.nih.gov/articles/{slug}/pdf/",
            f"https://www.ncbi.nlm.nih.gov/pmc/articles/{slug}/pdf/",
            f"https://europepmc.org/articles/{slug}?download=pdf",
            f"https://europepmc.org/articles/{slug}?pdf=render",
        ):
            if u not in seen:
                seen.add(u)
                out.append(u)
    return out


def _download_request_headers(url: str) -> dict[str, str]:
    """PMC / Europe PMC 常对脚本 UA 返回 HTML，改用浏览器式请求头。"""
    ua = (
        os.environ.get("PMC_HTTP_USER_AGENT")
        or "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
        "(KHTML, like Gecko) Chrome/122.0.0.0 Safari/537.36"
    )
    low = url.lower()
    ref = "https://www.ncbi.nlm.nih.gov/"
    if "europepmc.org" in low:
        ref = "https://europepmc.org/"
    elif "ebi.ac.uk" in low:
        ref = "https://www.ebi.ac.uk/"
    return {
        "User-Agent": ua,
        "Accept": "application/pdf,application/octet-stream;q=0.9,*/*;q=0.8",
        "Accept-Language": "en-US,en;q=0.9",
        "Referer": ref,
        "Connection": "close",
    }


def _download(url: str, dest: Path) -> tuple[bool, str]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    ctx = ssl.create_default_context()
    if _ssl_verify_disabled():
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
    req = urllib.request.Request(url, headers=_download_request_headers(url))
    try:
        with urllib.request.urlopen(req, timeout=120, context=ctx) as resp:
            data = resp.read()
        if len(data) < 4:
            return False, "空响应"
        if not data.lstrip().startswith(b"%PDF"):
            return False, "非 PDF 内容（可能为 HTML/登录页）"
        dest.write_bytes(data)
        return True, "downloaded"
    except Exception as e:
        return False, str(e)[:200]


def refresh_row_for_download(row: dict[str, Any]) -> dict[str, Any]:
    """重新从 Europe PMC / Unpaywall 获取元数据与 PDF 链接（用于失败重试）。"""
    pmid = str(row.get("pmid") or "").strip()
    doi = str(row.get("doi") or "").strip()
    hint = str(row.get("source_hint") or "retry")
    hit = fetch_record_by_pmid(pmid) if pmid else None
    if not hit and doi:
        hit = fetch_record_by_doi(doi)
    if hit:
        fresh = _row_from_hit(hit, hint)
        if not fresh.get("pdf_url_resolved") and fresh.get("doi"):
            u = _unpaywall_pdf_url(str(fresh["doi"]))
            if u:
                fresh["pdf_url_resolved"] = u
                fresh["notes"] = (fresh.get("notes") or "") + "; unpaywall_retry"
        return fresh
    out = dict(row)
    if doi and not out.get("pdf_url_resolved"):
        u = _unpaywall_pdf_url(doi)
        if u:
            out["pdf_url_resolved"] = u
            out["notes"] = (out.get("notes") or "").strip() + "; unpaywall_retry"
    return out


def pdf_dest_for_row(row: dict[str, Any], pdf_dir: Path) -> Path:
    stem = row.get("pmid") or str(row.get("doi", "paper")).replace("/", "_")[:120]
    return pdf_dir / f"{stem}.pdf"


def row_has_valid_pdf(row: dict[str, Any], pdf_dir: Path) -> bool:
    return _pdf_file_valid(pdf_dest_for_row(row, pdf_dir))


def mark_row_if_pdf_exists(row: dict[str, Any], pdf_dir: Path) -> dict[str, Any]:
    dest = pdf_dest_for_row(row, pdf_dir)
    if _pdf_file_valid(dest):
        row = dict(row)
        st = str(row.get("download_status") or "")
        if not st or st.startswith("failed") or st == "no_pdf_link":
            row["download_status"] = "skipped_exists"
        row["local_pdf_path"] = str(dest.resolve())
    return row


def _row_from_hit(hit: dict[str, Any], source_hint: str) -> dict[str, Any]:
    doi = str(hit.get("doi") or "")
    pmid = str(hit.get("pmid") or "")
    pmcid = str(hit.get("pmcid") or "")
    title = str(hit.get("title") or "").replace("\n", " ")
    journal = _journal_title(hit)
    year = str(hit.get("pubYear") or (hit.get("journalInfo") or {}).get("yearOfPublication") or "")
    oa = str(hit.get("isOpenAccess") or "")
    pdf_url = _pick_pdf_url(hit)
    return {
        "doi": doi,
        "pmid": pmid,
        "pmcid": pmcid,
        "title": title[:800],
        "journal": journal,
        "year": year,
        "is_open_access": oa,
        "pdf_url_resolved": pdf_url or "",
        "source_hint": source_hint,
        "download_status": "",
        "local_pdf_path": "",
        "notes": "",
    }


def _merge_key(row: dict[str, Any]) -> str:
    return (row.get("pmid") or row.get("doi") or "unknown").lower()


def build_rows_from_text(
    text: str,
    *,
    epmc_query_override: str | None = None,
    epmc_max_override: int | None = None,
    extra_pmids_override: list[str] | None = None,
) -> list[dict[str, Any]]:
    text = strip_comment_lines(text)
    dois = extract_dois(text)
    pmids = extract_pmids(text)
    for pid in _pmids_from_list_file():
        if pid not in pmids:
            pmids.append(pid)
    if extra_pmids_override is not None:
        for line in extra_pmids_override:
            m = re.search(r"(\d{6,9})", str(line).strip())
            if m:
                pid = m.group(1)
                if pid not in pmids:
                    pmids.append(pid)
    by_key: dict[str, dict[str, Any]] = {}

    for doi in dois:
        hit = fetch_record_by_doi(doi)
        if not hit:
            k = f"doi:{_clean_doi(doi).lower()}"
            by_key[k] = {
                "doi": _clean_doi(doi),
                "pmid": "",
                "pmcid": "",
                "title": "",
                "journal": "",
                "year": "",
                "is_open_access": "",
                "pdf_url_resolved": _unpaywall_pdf_url(doi) or "",
                "source_hint": "doi_only_epmc_miss",
                "download_status": "",
                "local_pdf_path": "",
                "notes": "Europe PMC 未命中；已尝试 Unpaywall（若配置了 UNPAYWALL_EMAIL）",
            }
            continue
        row = _row_from_hit(hit, "doi")
        if not row.get("pdf_url_resolved") and row.get("doi"):
            u = _unpaywall_pdf_url(str(row["doi"]))
            if u:
                row["pdf_url_resolved"] = u
                row["notes"] = (row.get("notes") or "") + "; unpaywall_pdf"
        by_key[_merge_key(row)] = row

    for pmid in pmids:
        hit = fetch_record_by_pmid(pmid)
        if not hit:
            k = f"pmid:{pmid}"
            if k not in by_key:
                by_key[k] = {
                    "doi": "",
                    "pmid": pmid,
                    "pmcid": "",
                    "title": "",
                    "journal": "",
                    "year": "",
                    "is_open_access": "",
                    "pdf_url_resolved": "",
                    "source_hint": "pmid_epmc_miss",
                    "download_status": "",
                    "local_pdf_path": "",
                    "notes": "Europe PMC 未命中该 PMID",
                }
            continue
        row = _row_from_hit(hit, "pmid")
        key = _merge_key(row)
        if key in by_key:
            old = by_key[key]
            if not old.get("doi") and row.get("doi"):
                old["doi"] = row["doi"]
            if not old.get("pdf_url_resolved") and row.get("pdf_url_resolved"):
                old["pdf_url_resolved"] = row["pdf_url_resolved"]
            old["notes"] = (old.get("notes") or "") + "; merged_pmid_query"
        else:
            by_key[key] = row

    if epmc_query_override is not None:
        # Web：传 null 时见下方 scope；传 "" 表示明确不跑 Europe PMC 批量检索。
        eq = epmc_query_override.strip()
    else:
        eq = os.environ.get("P450_EPMC_QUERY", "").strip()
        if (
            not eq
            and not _literature_table_epmc_disabled()
            and _literature_table_scope() == "full"
        ):
            eq = os.environ.get("P450_RESEARCH_QUERY", "").strip()
        if (
            not eq
            and not _literature_table_epmc_disabled()
            and _literature_table_scope() == "full"
        ):
            eq = _DEFAULT_TABLE_EPMC_FALLBACK_QUERY
    if epmc_max_override is not None:
        lim = int(epmc_max_override)
    else:
        try:
            lim = int(os.environ.get("P450_EPMC_MAX_RESULTS", "20"))
        except ValueError:
            lim = 20
    lim = max(1, min(lim, 100))
    if eq:
        for hit in fetch_epmc_query_results(eq, lim):
            row = _row_from_hit(hit, "epmc_query")
            key = _merge_key(row)
            if key in by_key:
                old = by_key[key]
                for f in ("doi", "pmcid", "title", "journal", "year", "is_open_access", "pdf_url_resolved"):
                    v = row.get(f)
                    if v and not old.get(f):
                        old[f] = v
                old["notes"] = (old.get("notes") or "").strip()
                old["notes"] = (old["notes"] + "; epmc_query_dup").strip("; ")
            else:
                by_key[key] = row

    return list(by_key.values())


def _pdf_file_valid(dest: Path) -> bool:
    try:
        if not dest.is_file() or dest.stat().st_size < 1024:
            return False
        return dest.read_bytes()[:4] == b"%PDF"
    except OSError:
        return False


def try_download_rows(
    rows: list[dict[str, Any]],
    pdf_dir: Path,
    *,
    skip_existing: bool = True,
    on_progress: Any | None = None,
) -> None:
    for i, row in enumerate(rows):
        urls = _pdf_download_urls(row)
        if not urls:
            row["download_status"] = row.get("download_status") or "no_pdf_link"
            base = (row.get("notes") or "").strip()
            extra = "无可用 PDF 链接（可能订阅墙）"
            row["notes"] = f"{base} | {extra}".strip(" |") if base else extra
            if on_progress:
                on_progress(i + 1, len(rows), row)
            continue
        stem = row.get("pmid") or str(row.get("doi", "paper")).replace("/", "_")[:120]
        dest = pdf_dir / f"{stem}.pdf"
        if skip_existing and _pdf_file_valid(dest):
            row["download_status"] = "skipped_exists"
            row["local_pdf_path"] = str(dest.resolve())
            if on_progress:
                on_progress(i + 1, len(rows), row)
            continue
        last_msg = ""
        tried: list[str] = []
        for url in urls:
            tried.append(url)
            ok, msg = _download(url, dest)
            if ok:
                row["download_status"] = "downloaded"
                row["local_pdf_path"] = str(dest.resolve())
                row["pdf_url_resolved"] = url
                base = (row.get("notes") or "").strip()
                hint = f"pdf_ok_via={url[:80]}"
                row["notes"] = f"{base} | {hint}".strip(" |") if base else hint
                break
            last_msg = msg
        else:
            row["download_status"] = f"failed:{last_msg}"
            row["local_pdf_path"] = ""
            base = (row.get("notes") or "").strip()
            fail = f"tried={len(tried)} err={last_msg[:160]}"
            row["notes"] = f"{base} | {fail}".strip(" |") if base else fail
        if on_progress:
            on_progress(i + 1, len(rows), row)


def rows_to_markdown(rows: list[dict[str, Any]]) -> str:
    cols = [
        "doi",
        "pmid",
        "pmcid",
        "title",
        "journal",
        "year",
        "is_open_access",
        "download_status",
        "local_pdf_path",
        "notes",
    ]

    def esc(s: str) -> str:
        return str(s).replace("|", "\\|").replace("\n", " ")[:200]

    header = "| " + " | ".join(cols) + " |"
    sep = "| " + " | ".join(["---"] * len(cols)) + " |"
    lines = [header, sep]
    for r in rows:
        lines.append("| " + " | ".join(esc(r.get(c, "")) for c in cols) + " |")
    return "\n".join(lines)


def write_csv(rows: list[dict[str, Any]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = [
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
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in cols})


def write_literature_markdown(path: Path, body: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body, encoding="utf-8")


def finalize_literature_table(repo_root: Path, rows: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], Path, Path, str]:
    out_dir = repo_root / "output"
    pdf_dir = out_dir / "pdfs"
    try_download_rows(rows, pdf_dir)
    csv_path = out_dir / "literature_identifiers.csv"
    write_csv(rows, csv_path)
    md = rows_to_markdown(rows)
    if _literature_table_scope() == "user_snippet":
        md = (
            "> **文献标识表范围**：仅 `P450_LIT_SNIPPET` 正文及其中 DOI/PMID（与 Crew 反应表默认一致）。"
            " 需广搜时请设 `P450_LITERATURE_TABLE_SCOPE=full` 或填写 `P450_EPMC_QUERY`。\n\n"
            + md
        )
    if rows and not any((r.get("download_status") or "") == "downloaded" for r in rows):
        md += (
            "\n\n---\n**PDF**：未自动下到文件时，多为接口返回 HTML。请用 CSV 里的 **`pdf_url_resolved`** 或 "
            "**`https://doi.org/`+doi** 在浏览器打开；或在 `.env` 配置 **`PMC_HTTP_USER_AGENT`** 后重试。\n"
        )
    md_path = out_dir / "literature_identifiers.md"
    write_literature_markdown(md_path, md)
    return rows, csv_path, md_path, md


def run_literature_identifiers_pipeline(
    literature_path: Path | None,
    repo_root: Path,
) -> tuple[list[dict[str, Any]], Path, Path, str]:
    """
    读取文献正文（PDF 转 md / snippet txt）-> 提取 DOI/PMID -> 补全 -> CSV + Markdown 文件。
    literature_path 为 None 时走 literature_text.resolve_literature_text（含 P450_LIT_PDF）。
    返回 (rows, csv_path, md_path, markdown_table)。
    """
    if literature_path is not None and literature_path.is_file():
        raw = literature_path.read_text(encoding="utf-8")
    else:
        from literature_text import resolve_literature_text

        raw, _, _ = resolve_literature_text(repo_root)
    rows = build_rows_from_text(strip_comment_lines(raw))
    return finalize_literature_table(repo_root, rows)


def run_literature_identifiers_for_web(
    repo_root: Path,
    literature_text: str,
    *,
    epmc_query: str | None = None,
    epmc_max: int | None = None,
    extra_pmids: list[str] | None = None,
) -> tuple[list[dict[str, Any]], Path, Path, str]:
    """
    Web 入口：与 CLI 共用 build_rows_from_text。
    epmc_query 为 None 时按 .env 级联默认检索式；epmc_max 为 None 时读 .env。
    传入空字符串的 epmc_query 表示明确不跑 Europe PMC 批量检索。
    返回 (rows, csv_path, md_path, markdown_table)。
    """
    rows = build_rows_from_text(
        literature_text,
        epmc_query_override=epmc_query,
        epmc_max_override=epmc_max,
        extra_pmids_override=extra_pmids,
    )
    return finalize_literature_table(repo_root, rows)
