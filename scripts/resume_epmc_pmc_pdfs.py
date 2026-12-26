#!/usr/bin/env python3
"""Resume OA PMC PDF downloads via Europe PMC (?pdf=render).

NCBI PMC is behind a PoW gate; Unpaywall often lacks url_for_pdf.
This script is resume-safe against output/pdfs/{PMID}.pdf.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import ssl
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "output" / "pubmed_p450_catalytic_meta.jsonl"
PDF = ROOT / "output" / "pdfs"
MANIFEST = ROOT / "output" / "literature_bulk_manifest_pubmed_p450_catalytic.csv"
FAILED = ROOT / "output" / "pubmed_p450_catalytic_epmc_failed.txt"
COLS = [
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
UA = (
    "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
    "(KHTML, like Gecko) Chrome/122.0.0.0 Safari/537.36"
)


def valid_pdf(p: Path) -> bool:
    try:
        if not p.is_file() or p.stat().st_size < 1000:
            return False
        with p.open("rb") as f:
            return f.read(5) == b"%PDF-"
    except OSError:
        return False


def pmc_slug(pmcid: str) -> str:
    s = str(pmcid).strip()
    return s if s.upper().startswith("PMC") else f"PMC{s}"


def download_one(pmid: str, pmcid: str, dest: Path, timeout: float) -> tuple[str, str]:
    """Return (status, detail). status in downloaded|failed."""
    if valid_pdf(dest):
        return "skipped_exists", str(dest)
    slug = pmc_slug(pmcid)
    urls = [
        f"https://europepmc.org/api/getPdf?pmcid={slug}",
        f"https://europepmc.org/articles/{slug}?pdf=render",
        f"https://europepmc.org/articles/{slug}?download=pdf",
    ]
    ctx = ssl.create_default_context()
    last_err = "no_url"
    dest.parent.mkdir(parents=True, exist_ok=True)
    for url in urls:
        req = urllib.request.Request(
            url,
            headers={
                "User-Agent": UA,
                "Accept": "application/pdf,application/octet-stream;q=0.9,*/*;q=0.8",
                "Referer": "https://europepmc.org/",
                "Connection": "close",
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
                data = resp.read()
            if not data.startswith(b"%PDF"):
                last_err = f"not_pdf:{resp.headers.get('Content-Type', '')}"
                continue
            tmp = dest.with_suffix(".part")
            tmp.write_bytes(data)
            tmp.replace(dest)
            return "downloaded", url
        except Exception as e:  # noqa: BLE001
            last_err = f"{type(e).__name__}:{e}"
            continue
    return "failed", last_err[:180]


def load_candidates() -> list[dict]:
    by_pmid: dict[str, dict] = {}
    for line in META.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        try:
            r = json.loads(line)
        except json.JSONDecodeError:
            continue
        pmid = str(r.get("pmid") or "").strip()
        if pmid:
            by_pmid[pmid] = r
    have = {p.stem for p in PDF.glob("*.pdf") if valid_pdf(p)}
    out = []
    for pmid, r in by_pmid.items():
        pmcid = str(r.get("pmcid") or "").strip()
        if not pmcid or pmid in have:
            continue
        out.append(
            {
                "doi": r.get("doi") or "",
                "pmid": pmid,
                "pmcid": pmc_slug(pmcid),
                "title": r.get("title") or "",
                "journal": r.get("journal") or "",
                "year": r.get("year") or "",
                "is_open_access": "Y",
                "pdf_url_resolved": f"https://europepmc.org/articles/{pmc_slug(pmcid)}?pdf=render",
                "download_status": "",
                "local_pdf_path": "",
                "source_hint": "pubmed_catalytic_epmc_resume",
                "notes": "epmc_render",
            }
        )
    # Mid-years first (historically more stable on EPMC than brand-new PMC)
    def sort_key(row: dict) -> tuple:
        try:
            y = int(str(row.get("year") or "9999")[:4])
        except ValueError:
            y = 9999
        # prefer 2015-2024, then older, then newest
        band = 0 if 2015 <= y <= 2024 else (1 if y < 2015 else 2)
        return (band, y, row["pmid"])

    out.sort(key=sort_key)
    return out


def merge_manifest(rows: list[dict]) -> None:
    prior: dict[str, dict] = {}
    if MANIFEST.is_file():
        with MANIFEST.open(encoding="utf-8-sig", newline="") as f:
            for old in csv.DictReader(f):
                key = str(old.get("pmid") or old.get("doi") or "").lower()
                if key:
                    prior[key] = old
    for r in rows:
        key = str(r.get("pmid") or "").lower()
        if key:
            prior[key] = {k: str(r.get(k, "")) for k in COLS}
    MANIFEST.parent.mkdir(parents=True, exist_ok=True)
    with MANIFEST.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        w.writeheader()
        for row in prior.values():
            w.writerow({k: row.get(k, "") for k in COLS})


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=int(os.environ.get("P450_EPMC_WORKERS", "3")))
    ap.add_argument("--timeout", type=float, default=float(os.environ.get("P450_EPMC_TIMEOUT", "55")))
    ap.add_argument("--limit", type=int, default=0, help="0 = all remaining")
    args = ap.parse_args()

    PDF.mkdir(parents=True, exist_ok=True)
    candidates = load_candidates()
    if args.limit > 0:
        candidates = candidates[: args.limit]
    print(f"pdfs={sum(1 for p in PDF.glob('*.pdf') if valid_pdf(p))} remaining={len(candidates)} workers={args.workers}", flush=True)

    stats = {"downloaded": 0, "failed": 0, "skipped_exists": 0}
    failed_pmids: list[str] = []
    done = 0
    total = len(candidates)

    def job(row: dict) -> dict:
        dest = PDF / f"{row['pmid']}.pdf"
        status, detail = download_one(row["pmid"], row["pmcid"], dest, args.timeout)
        row = dict(row)
        row["download_status"] = status if status != "failed" else f"failed:{detail[:160]}"
        if status == "downloaded":
            row["local_pdf_path"] = str(dest.resolve())
            row["pdf_url_resolved"] = detail
        elif status == "skipped_exists":
            row["local_pdf_path"] = str(dest.resolve())
        return row

    results: list[dict] = []
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = {ex.submit(job, row): row["pmid"] for row in candidates}
        for fut in as_completed(futs):
            row = fut.result()
            results.append(row)
            st = row["download_status"]
            if st == "downloaded":
                stats["downloaded"] += 1
            elif st == "skipped_exists":
                stats["skipped_exists"] += 1
            else:
                stats["failed"] += 1
                failed_pmids.append(row["pmid"])
            done += 1
            if done % 25 == 0 or done == total:
                n_pdf = sum(1 for p in PDF.glob("*.pdf") if valid_pdf(p))
                print(
                    f"  [{done}/{total}] pdfs={n_pdf} new={stats['downloaded']} "
                    f"fail={stats['failed']} skip={stats['skipped_exists']}",
                    flush=True,
                )

    FAILED.write_text("\n".join(failed_pmids) + ("\n" if failed_pmids else ""), encoding="utf-8")
    merge_manifest(results)
    n_pdf = sum(1 for p in PDF.glob("*.pdf") if valid_pdf(p))
    summary = ROOT / "output" / "literature_pubmed_catalytic_summary.txt"
    summary.write_text(
        "\n".join(
            [
                f"resume_remaining_with_pmc={total}",
                f"downloaded={stats['downloaded']}",
                f"failed={stats['failed']}",
                f"skipped_exists={stats['skipped_exists']}",
                f"pdf_dir_count={n_pdf}",
                f"failed_list={FAILED}",
                f"manifest={MANIFEST}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    print("=== done ===", flush=True)
    print(summary.read_text(encoding="utf-8"), flush=True)


if __name__ == "__main__":
    main()
