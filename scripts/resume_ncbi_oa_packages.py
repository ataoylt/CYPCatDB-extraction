#!/usr/bin/env python3
"""Download missing PMC PDFs via NCBI OA package API (oa.fcgi + tar.gz).

Complements Europe PMC resume: only PMCIDs in the NCBI OA subset succeed.
Resume-safe against output/pdfs/{PMID}.pdf.
"""
from __future__ import annotations

import argparse
import io
import json
import os
import re
import ssl
import tarfile
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "output" / "pubmed_p450_catalytic_meta.jsonl"
PDF = ROOT / "output" / "pdfs"
UA = (
    "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
    "(KHTML, like Gecko) Chrome/122.0.0.0 Safari/537.36 plant_cyp450_crew"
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


def http_get(url: str, timeout: float) -> bytes:
    ctx = ssl.create_default_context()
    req = urllib.request.Request(
        url,
        headers={
            "User-Agent": UA,
            "Accept": "*/*",
            "Connection": "close",
        },
    )
    with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
        return resp.read()


def oa_tgz_url(pmcid: str, timeout: float) -> str | None:
    slug = pmc_slug(pmcid)
    xml = http_get(
        f"https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id={slug}",
        timeout,
    ).decode("utf-8", "replace")
    m = re.search(r'href="(ftp://[^"]+\.tar\.gz)"', xml)
    if not m:
        return None
    return m.group(1).replace("ftp://ftp.ncbi.nlm.nih.gov/", "https://ftp.ncbi.nlm.nih.gov/")


def extract_pdf_from_tgz(data: bytes) -> bytes | None:
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tar:
        members = [m for m in tar.getmembers() if m.name.lower().endswith(".pdf")]
        if not members:
            return None
        # prefer main article PDF (often largest)
        members.sort(key=lambda m: m.size, reverse=True)
        f = tar.extractfile(members[0])
        if f is None:
            return None
        pdf = f.read()
        return pdf if pdf.startswith(b"%PDF") else None


def download_one(pmid: str, pmcid: str, dest: Path, timeout: float) -> tuple[str, str]:
    if valid_pdf(dest):
        return "skipped_exists", str(dest)
    try:
        tgz_url = oa_tgz_url(pmcid, min(timeout, 30))
    except Exception as e:  # noqa: BLE001
        return "failed", f"oa_lookup:{type(e).__name__}:{e}"[:160]
    if not tgz_url:
        return "not_oa", "not_in_ncbi_oa_subset"
    try:
        data = http_get(tgz_url, timeout)
        pdf = extract_pdf_from_tgz(data)
        if not pdf:
            return "failed", "no_pdf_in_package"
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(".part")
        tmp.write_bytes(pdf)
        tmp.replace(dest)
        return "downloaded", tgz_url
    except Exception as e:  # noqa: BLE001
        return "failed", f"{type(e).__name__}:{e}"[:160]


def load_candidates() -> list[tuple[str, str]]:
    by: dict[str, dict] = {}
    for line in META.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        try:
            r = json.loads(line)
        except json.JSONDecodeError:
            continue
        pmid = str(r.get("pmid") or "").strip()
        if pmid:
            by[pmid] = r
    have = {p.stem for p in PDF.glob("*.pdf") if valid_pdf(p)}
    out: list[tuple[str, str]] = []
    for pmid, r in by.items():
        if pmid in have:
            continue
        pmcid = str(r.get("pmcid") or "").strip()
        if pmcid:
            out.append((pmid, pmc_slug(pmcid)))
    out.sort(key=lambda x: x[0], reverse=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=int(os.environ.get("P450_NCBI_OA_WORKERS", "3")))
    ap.add_argument("--timeout", type=float, default=float(os.environ.get("P450_NCBI_OA_TIMEOUT", "90")))
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    PDF.mkdir(parents=True, exist_ok=True)
    candidates = load_candidates()
    if args.limit > 0:
        candidates = candidates[: args.limit]
    print(
        f"pdfs={sum(1 for p in PDF.glob('*.pdf') if valid_pdf(p))} "
        f"ncbi_oa_candidates={len(candidates)} workers={args.workers}",
        flush=True,
    )

    stats = {"downloaded": 0, "failed": 0, "not_oa": 0, "skipped_exists": 0}
    done = 0
    total = len(candidates)

    def job(item: tuple[str, str]) -> tuple[str, str, str]:
        pmid, pmcid = item
        status, detail = download_one(pmid, pmcid, PDF / f"{pmid}.pdf", args.timeout)
        time.sleep(0.05)
        return pmid, status, detail

    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = [ex.submit(job, c) for c in candidates]
        for fut in as_completed(futs):
            pmid, status, detail = fut.result()
            if status == "downloaded":
                stats["downloaded"] += 1
            elif status == "skipped_exists":
                stats["skipped_exists"] += 1
            elif status == "not_oa":
                stats["not_oa"] += 1
            else:
                stats["failed"] += 1
            done += 1
            if done % 25 == 0 or done == total:
                n_pdf = sum(1 for p in PDF.glob("*.pdf") if valid_pdf(p))
                print(
                    f"  [{done}/{total}] pdfs={n_pdf} new={stats['downloaded']} "
                    f"not_oa={stats['not_oa']} fail={stats['failed']} skip={stats['skipped_exists']}",
                    flush=True,
                )

    n_pdf = sum(1 for p in PDF.glob("*.pdf") if valid_pdf(p))
    summary = ROOT / "output" / "literature_ncbi_oa_catalytic_summary.txt"
    summary.write_text(
        "\n".join(
            [
                f"candidates={total}",
                f"downloaded={stats['downloaded']}",
                f"not_oa={stats['not_oa']}",
                f"failed={stats['failed']}",
                f"pdf_dir_count={n_pdf}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    print("=== done ===", flush=True)
    print(summary.read_text(encoding="utf-8"), flush=True)


if __name__ == "__main__":
    main()
