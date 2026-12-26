#!/usr/bin/env python3
"""
Rename Desktop/pdf/*.pdf to {PMID}.pdf and reconcile with literature_manual_download_pending.csv.

Usage:
  python scripts/rename_desktop_pdfs_to_pmid.py
  python scripts/rename_desktop_pdfs_to_pmid.py --dry-run
  python scripts/rename_desktop_pdfs_to_pmid.py --pdf-dir /path/to/pdfs
"""

from __future__ import annotations

import argparse
import csv
import difflib
import re
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from literature_pipeline import fetch_epmc_query_results_paginated, fetch_record_by_pmid


def norm_title(text: str) -> str:
    text = re.sub(r"<[^>]+>", " ", text)
    text = re.sub(r"[^\w\s]", " ", text.lower())
    return " ".join(text.split())


def extract_title_from_filename(name: str) -> str:
    stem = Path(name).stem.strip()
    for sep in (r"\s+Source\s+", r"\s+Sou\s+"):
        parts = re.split(sep, stem, maxsplit=1, flags=re.I)
        if len(parts) > 1:
            return parts[0].strip()
    return stem


def load_title_index(repo_root: Path) -> dict[str, list[dict[str, str]]]:
    """norm_title -> [{pmid, doi, title, source}]"""
    index: dict[str, list[dict[str, str]]] = {}
    paths: list[tuple[str, Path]] = [
        ("pending", repo_root / "output" / "literature_manual_download_pending.csv"),
    ]
    campaigns = repo_root / "output" / "campaigns"
    if campaigns.is_dir():
        for p in sorted(campaigns.glob("*manifest*.csv")):
            paths.append((p.stem.replace("_manifest", ""), p))
    bulk = repo_root / "output" / "literature_bulk_manifest.csv"
    if bulk.is_file():
        paths.append(("literature_bulk", bulk))

    for source, path in paths:
        if not path.is_file():
            continue
        with path.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                pmid = str(row.get("pmid") or "").strip()
                doi = str(row.get("doi") or "").strip()
                title = str(row.get("title") or "").strip()
                if not title and not pmid:
                    continue
                key = norm_title(title) if title else f"pmid:{pmid}"
                index.setdefault(key, []).append(
                    {"pmid": pmid, "doi": doi, "title": title, "source": source}
                )
    return index


def load_pending_by_pmid(repo_root: Path) -> dict[str, dict[str, str]]:
    path = repo_root / "output" / "literature_manual_download_pending.csv"
    out: dict[str, dict[str, str]] = {}
    if not path.is_file():
        return out
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            pmid = str(row.get("pmid") or "").strip()
            if pmid:
                out[pmid] = row
    return out


def _first_words(text: str, n: int = 4) -> str:
    parts = text.split()
    return " ".join(parts[:n]) if parts else ""


def _build_word_buckets(index: dict[str, list[dict[str, str]]]) -> dict[str, list[tuple[str, dict[str, str]]]]:
    """Group titles by first 3-4 words to narrow prefix comparisons."""
    buckets: dict[str, list[tuple[str, dict[str, str]]]] = {}
    for key, rows in index.items():
        if len(key) < 12:
            continue
        row = rows[0]
        for n in (3, 4, 5):
            fw = _first_words(key, n)
            if len(fw) >= 10:
                buckets.setdefault(fw, []).append((key, row))
    return buckets


def _build_prefix_buckets(index: dict[str, list[dict[str, str]]]) -> dict[str, list[tuple[str, dict[str, str]]]]:
    """Map title prefixes (20-70 chars) to rows for truncated filename lookup."""
    buckets: dict[str, list[tuple[str, dict[str, str]]]] = {}
    for key, rows in index.items():
        if len(key) < 20:
            continue
        row = rows[0]
        for length in range(20, min(len(key) + 1, 72), 4):
            buckets.setdefault(key[:length], []).append((key, row))
    return buckets


def _candidate_keys(
    ne: str,
    prefix_buckets: dict[str, list[tuple[str, dict[str, str]]]],
    word_buckets: dict[str, list[tuple[str, dict[str, str]]]],
) -> list[tuple[str, dict[str, str]]]:
    seen: set[str] = set()
    out: list[tuple[str, dict[str, str]]] = []

    def add(items: list[tuple[str, dict[str, str]]]) -> None:
        for key, row in items:
            if key not in seen:
                seen.add(key)
                out.append((key, row))

    add(prefix_buckets.get(ne, []))
    for length in range(len(ne), max(19, len(ne) - 16), -4):
        add(prefix_buckets.get(ne[:length], []))
    for n in (5, 4, 3):
        add(word_buckets.get(_first_words(ne, n), []))
    return out


def match_from_index(
    extracted: str,
    index: dict[str, list[dict[str, str]]],
    prefix_buckets: dict[str, list[tuple[str, dict[str, str]]]] | None = None,
    word_buckets: dict[str, list[tuple[str, dict[str, str]]]] | None = None,
) -> tuple[dict[str, str] | None, str]:
    ne = norm_title(extracted)
    if not ne or len(ne) < 8:
        return None, ""

    if ne in index:
        return index[ne][0], "exact_norm"

    best_score = 0.0
    best_row: dict[str, str] | None = None
    best_method = ""

    for key, row in _candidate_keys(ne, prefix_buckets or {}, word_buckets or {}):
        score = 0.0
        method = ""

        if len(ne) >= 20 and (key.startswith(ne) or key[: len(ne)] == ne):
            score = 0.95
            method = "trunc_prefix"
        elif len(key) >= len(ne) >= 20:
            head = key[: len(ne)]
            ratio = difflib.SequenceMatcher(None, ne, head).ratio()
            if ratio >= 0.92:
                score = ratio
                method = "trunc_fuzzy"
        elif ne in key or key in ne:
            score = min(len(ne), len(key)) / max(len(ne), len(key))
            method = "substring"
        else:
            plen = min(50, len(ne), len(key))
            if plen >= 20 and ne[:plen] == key[:plen]:
                score = plen / max(len(ne), len(key)) + 0.05
                method = "prefix"

        if score > best_score:
            best_score = score
            best_row = row
            best_method = method

    if best_row and best_score >= 0.55:
        return best_row, best_method

    keys = [k for k in index if len(k) >= 12]
    close = difflib.get_close_matches(ne, keys, n=1, cutoff=0.86)
    if close:
        return index[close[0]][0], "fuzzy"

    return None, ""


def search_pmid_by_title(title: str) -> str | None:
    q = f'TITLE:"{title[:120]}"'
    hits = fetch_epmc_query_results_paginated(q, max_results=3, page_size=3, search_delay_sec=0.4)
    nt = norm_title(title)
    for h in hits:
        ht = norm_title(str(h.get("title") or ""))
        if not ht:
            continue
        ratio = difflib.SequenceMatcher(None, nt, ht).ratio()
        if ratio >= 0.88 or nt in ht or ht in nt:
            pmid = str(h.get("pmid") or "").strip()
            if pmid:
                return pmid
    return None


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pdf-dir", default=str(Path.home() / "Desktop" / "pdf"))
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--epmc-fallback", action="store_true", default=True)
    parser.add_argument("--no-epmc-fallback", action="store_false", dest="epmc_fallback")
    args = parser.parse_args()

    pdf_dir = Path(args.pdf_dir).expanduser()
    if not pdf_dir.is_dir():
        raise SystemExit(f"目录不存在: {pdf_dir}")

    index = load_title_index(REPO)
    prefix_buckets = _build_prefix_buckets(index)
    word_buckets = _build_word_buckets(index)
    pending_by_pmid = load_pending_by_pmid(REPO)
    files = sorted(set(pdf_dir.glob("*.pdf")) | set(pdf_dir.glob("*.PDF")))

    rename_rows: list[dict[str, str]] = []
    renamed_pmids: set[str] = set()
    unresolved: list[str] = []

    print(f"PDF 目录: {pdf_dir} ({len(files)} 个文件)")
    print(f"待手动下载表 PMID 数: {len(pending_by_pmid)}")
    print(f"标题索引条目: {len(index)}")

    for i, path in enumerate(files, 1):
        name = path.name
        if re.fullmatch(r"\d+\.pdf", name, re.I):
            pmid = Path(name).stem
            in_pending = pmid in pending_by_pmid
            rename_rows.append(
                {
                    "original_name": name,
                    "extracted_title": "",
                    "pmid": pmid,
                    "doi": pending_by_pmid.get(pmid, {}).get("doi", ""),
                    "match_method": "already_pmid",
                    "new_name": f"{pmid}.pdf",
                    "in_pending_table": "yes" if in_pending else "no",
                    "pending_source": pending_by_pmid.get(pmid, {}).get("source", ""),
                    "action": "skip",
                }
            )
            renamed_pmids.add(pmid)
            continue

        extracted = extract_title_from_filename(name)
        hit, method = match_from_index(extracted, index, prefix_buckets, word_buckets)
        pmid = str(hit.get("pmid") or "").strip() if hit else ""
        doi = str(hit.get("doi") or "").strip() if hit else ""

        if not pmid and args.epmc_fallback and len(extracted) >= 15:
            if i % 20 == 0:
                print(f"  EPMC 回退检索 [{i}/{len(files)}] …", flush=True)
            pmid = search_pmid_by_title(extracted) or ""
            if pmid:
                method = "epmc_title"
                rec = fetch_record_by_pmid(pmid)
                if rec:
                    doi = str(rec.get("doi") or doi)

        if not pmid:
            unresolved.append(name)
            rename_rows.append(
                {
                    "original_name": name,
                    "extracted_title": extracted[:300],
                    "pmid": "",
                    "doi": "",
                    "match_method": "unresolved",
                    "new_name": "",
                    "in_pending_table": "no",
                    "pending_source": "",
                    "action": "unresolved",
                }
            )
            continue

        in_pending = pmid in pending_by_pmid
        new_name = f"{pmid}.pdf"
        target = pdf_dir / new_name
        action = "rename"
        if target.exists() and target.resolve() != path.resolve():
            action = "collision_skip"
        elif not args.dry_run:
            if target.resolve() != path.resolve():
                path.rename(target)

        rename_rows.append(
            {
                "original_name": name,
                "extracted_title": extracted[:300],
                "pmid": pmid,
                "doi": doi,
                "match_method": method,
                "new_name": new_name,
                "in_pending_table": "yes" if in_pending else "no",
                "pending_source": pending_by_pmid.get(pmid, {}).get("source", ""),
                "action": action if not args.dry_run else f"dry_run_{action}",
            }
        )
        renamed_pmids.add(pmid)

    # reconciliation with pending table
    covered = renamed_pmids & set(pending_by_pmid)
    pending_still_missing = set(pending_by_pmid) - renamed_pmids
    renamed_not_in_pending = renamed_pmids - set(pending_by_pmid)

    out_dir = REPO / "output"
    out_dir.mkdir(parents=True, exist_ok=True)
    report = out_dir / "desktop_pdf_rename_report.csv"
    fields = [
        "original_name",
        "extracted_title",
        "pmid",
        "doi",
        "match_method",
        "new_name",
        "in_pending_table",
        "pending_source",
        "action",
    ]
    with report.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rename_rows)

    recon = out_dir / "desktop_pdf_pending_reconciliation.txt"
    recon.write_text(
        "\n".join(
            [
                f"desktop_pdf_dir={pdf_dir}",
                f"total_files={len(files)}",
                f"renamed_or_already_pmid={sum(1 for r in rename_rows if r['pmid'])}",
                f"unresolved={len(unresolved)}",
                f"in_pending_table_matched={len(covered)}",
                f"renamed_but_NOT_in_pending={len(renamed_not_in_pending)}",
                f"pending_still_without_desktop_pdf={len(pending_still_missing)}",
                "",
                "说明:",
                "- in_pending_table_matched: 桌面 PDF 与待手动下载表中 PMID 一致（您刚下的文献）",
                "- renamed_but_NOT_in_pending: 已解析出 PMID，但不在待手动下载表（可能已自动下过或来自其他来源）",
                "- pending_still_without_desktop_pdf: 待手动下载表里还没有对应桌面 PDF 的条目",
                "",
                f"详细对照: {report}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    in_pending_count = sum(1 for r in rename_rows if r.get("in_pending_table") == "yes")
    print("\n=== 完成 ===")
    print(f"已匹配 PMID: {sum(1 for r in rename_rows if r['pmid'])}")
    print(f"  其中在待手动下载表中: {in_pending_count}")
    print(f"未解析: {len(unresolved)}")
    print(f"报告: {report}")
    print(f"核对摘要: {recon}")
    if args.dry_run:
        print("(dry-run 模式，未实际重命名)")


if __name__ == "__main__":
    main()
