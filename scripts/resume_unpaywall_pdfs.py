#!/usr/bin/env python3
"""Download missing PDFs via Unpaywall url_for_pdf for PubMed catalytic meta."""
from __future__ import annotations

import argparse
import csv
import json
import os
import ssl
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
META = ROOT / "output" / "pubmed_p450_catalytic_meta.jsonl"
PDF = ROOT / "output" / "pdfs"
MANIFEST = ROOT / "output" / "literature_bulk_manifest_pubmed_p450_catalytic.csv"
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


def email() -> str:
    e = (os.environ.get("UNPAYWALL_EMAIL") or os.environ.get("P450_ENTREZ_EMAIL") or "").strip()
    if not e:
        raise SystemExit("Set UNPAYWALL_EMAIL or P450_ENTREZ_EMAIL")
    return e


def unpaywall_pdf(doi: str) -> str | None:
    enc = urllib.parse.quote(doi.strip(), safe="")
    url = f"https://api.unpaywall.org/v2/{enc}?email={urllib.parse.quote(email())}"
    req = urllib.request.Request(url, headers={"User-Agent": "plant_cyp450_crew/unpaywall"})
    with urllib.request.urlopen(req, timeout=25) as resp:
        data = json.load(resp)
    loc = data.get("best_oa_location") or {}
    if isinstance(loc, dict):
        return loc.get("url_for_pdf") or None
    return None


def download_url(url: str, dest: Path, timeout: float) -> tuple[bool, str]:
    ctx = ssl.create_default_context()
    req = urllib.request.Request(
        url,
        headers={
            "User-Agent": UA,
            "Accept": "application/pdf,application/octet-stream;q=0.9,*/*;q=0.8",
        },
    )
    with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
        data = resp.read()
    if not data.startswith(b"%PDF"):
        return False, f"not_pdf:{resp.headers.get('Content-Type', '')}"
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".part")
    tmp.write_bytes(data)
    tmp.replace(dest)
    return True, url


def load_candidates(*, include_with_pmc: bool) -> list[dict]:
    by: dict[str, dict] = {}
    for line in META.read_text(encoding="utf-8").splitlines():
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
    out = []
    for pmid, r in by.items():
        if pmid in have:
            continue
        doi = str(r.get("doi") or "").strip()
        if not doi:
            continue
        if (not include_with_pmc) and r.get("pmcid"):
            continue
        out.append(
            {
                "doi": doi,
                "pmid": pmid,
                "pmcid": r.get("pmcid") or "",
                "title": r.get("title") or "",
                "journal": r.get("journal") or "",
                "year": r.get("year") or "",
                "is_open_access": "",
                "pdf_url_resolved": "",
                "download_status": "",
                "local_pdf_path": "",
                "source_hint": "pubmed_catalytic_unpaywall",
                "notes": "unpaywall",
            }
        )
    out.sort(key=lambda x: x["pmid"], reverse=True)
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
        key = str(r.get("pmid") or r.get("doi") or "").lower()
        if key:
            prior[key] = {k: str(r.get(k, "")) for k in COLS}
    with MANIFEST.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        w.writeheader()
        for row in prior.values():
            w.writerow({k: row.get(k, "") for k in COLS})


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=int(os.environ.get("P450_UNPAYWALL_WORKERS", "2")))
    ap.add_argument("--timeout", type=float, default=30.0)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--include-with-pmc", action="store_true")
    args = ap.parse_args()

    PDF.mkdir(parents=True, exist_ok=True)
    candidates = load_candidates(include_with_pmc=args.include_with_pmc)
    if args.limit > 0:
        candidates = candidates[: args.limit]
    print(
        f"pdfs={sum(1 for p in PDF.glob('*.pdf') if valid_pdf(p))} "
        f"unpaywall_candidates={len(candidates)} workers={args.workers}",
        flush=True,
    )

    stats = {"downloaded": 0, "failed": 0, "nolink": 0, "skipped_exists": 0}
    done = 0
    total = len(candidates)
    results: list[dict] = []

    def job(row: dict) -> dict:
        row = dict(row)
        dest = PDF / f"{row['pmid']}.pdf"
        if valid_pdf(dest):
            row["download_status"] = "skipped_exists"
            row["local_pdf_path"] = str(dest.resolve())
            return row
        try:
            pdf_url = unpaywall_pdf(row["doi"])
        except Exception as e:  # noqa: BLE001
            row["download_status"] = f"failed:unpaywall:{type(e).__name__}"
            return row
        if not pdf_url:
            row["download_status"] = "no_pdf_link"
            return row
        row["pdf_url_resolved"] = pdf_url
        try:
            ok, detail = download_url(pdf_url, dest, args.timeout)
        except Exception as e:  # noqa: BLE001
            row["download_status"] = f"failed:{type(e).__name__}:{e}"[:180]
            return row
        if ok:
            row["download_status"] = "downloaded"
            row["local_pdf_path"] = str(dest.resolve())
            row["is_open_access"] = "Y"
            row["notes"] = f"unpaywall|{detail[:80]}"
        else:
            row["download_status"] = f"failed:{detail}"[:180]
        time.sleep(0.15)
        return row

    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = [ex.submit(job, r) for r in candidates]
        for fut in as_completed(futs):
            row = fut.result()
            results.append(row)
            st = row["download_status"]
            if st == "downloaded":
                stats["downloaded"] += 1
            elif st == "skipped_exists":
                stats["skipped_exists"] += 1
            elif st == "no_pdf_link":
                stats["nolink"] += 1
            else:
                stats["failed"] += 1
            done += 1
            if done % 25 == 0 or done == total:
                n_pdf = sum(1 for p in PDF.glob("*.pdf") if valid_pdf(p))
                print(
                    f"  [{done}/{total}] pdfs={n_pdf} new={stats['downloaded']} "
                    f"nolink={stats['nolink']} fail={stats['failed']} skip={stats['skipped_exists']}",
                    flush=True,
                )

    merge_manifest(results)
    n_pdf = sum(1 for p in PDF.glob("*.pdf") if valid_pdf(p))
    summary = ROOT / "output" / "literature_unpaywall_catalytic_summary.txt"
    summary.write_text(
        "\n".join(
            [
                f"candidates={total}",
                f"downloaded={stats['downloaded']}",
                f"no_pdf_link={stats['nolink']}",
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
