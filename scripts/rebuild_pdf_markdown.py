#!/usr/bin/env python3
"""Rebuild output/literature_from_pdf/*.md from output/pdfs using PyMuPDF blocks.

  P450_PDF_ENGINE=auto python scripts/rebuild_pdf_markdown.py
  python scripts/rebuild_pdf_markdown.py --force --workers 8
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def _convert_one(payload: tuple[str, str, str, bool]) -> dict[str, str]:
    pdf_s, md_s, repo_s, force = payload
    os.environ.setdefault("P450_PDF_ENGINE", "auto")
    if repo_s not in sys.path:
        sys.path.insert(0, repo_s)
    from literature_text import markdown_layout_engine, pdf_to_markdown

    md_path = Path(md_s)
    if not force and md_path.is_file() and markdown_layout_engine(md_path) == "pymupdf_blocks":
        return {"pdf": Path(pdf_s).name, "status": "skip"}
    try:
        pdf_to_markdown(Path(pdf_s), md_path, repo_root=Path(repo_s))
        return {"pdf": Path(pdf_s).name, "status": "ok"}
    except Exception as exc:
        return {"pdf": Path(pdf_s).name, "status": "error", "error": str(exc)[:240]}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdf-dir", type=Path, default=REPO / "output" / "pdfs")
    ap.add_argument("--md-dir", type=Path, default=REPO / "output" / "literature_from_pdf")
    ap.add_argument("--workers", type=int, default=max(2, min(8, (os.cpu_count() or 4))))
    ap.add_argument("--force", action="store_true", help="rewrite even if already pymupdf_blocks")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--offset", type=int, default=0)
    args = ap.parse_args()

    os.environ.setdefault("P450_PDF_ENGINE", "auto")
    pdfs = sorted(args.pdf_dir.glob("*.pdf"), key=lambda p: p.name.lower())
    if args.offset:
        pdfs = pdfs[args.offset :]
    if args.limit > 0:
        pdfs = pdfs[: args.limit]
    args.md_dir.mkdir(parents=True, exist_ok=True)

    jobs = [
        (
            str(pdf.resolve()),
            str((args.md_dir / f"{pdf.stem}.md").resolve()),
            str(REPO),
            bool(args.force),
        )
        for pdf in pdfs
    ]
    t0 = time.time()
    ok = skip = err = 0
    errors: list[dict[str, str]] = []
    n = len(jobs)
    print(f"rebuild {n} PDFs → {args.md_dir} workers={args.workers} engine={os.environ.get('P450_PDF_ENGINE')}", flush=True)

    if args.workers <= 1:
        results = [_convert_one(j) for j in jobs]
        for i, rec in enumerate(results, 1):
            if rec["status"] == "ok":
                ok += 1
            elif rec["status"] == "skip":
                skip += 1
            else:
                err += 1
                errors.append(rec)
            if i % 100 == 0 or i == n:
                print(f"  {i}/{n} ok={ok} skip={skip} err={err}", flush=True)
    else:
        done = 0
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futs = [pool.submit(_convert_one, j) for j in jobs]
            for fut in as_completed(futs):
                rec = fut.result()
                done += 1
                if rec["status"] == "ok":
                    ok += 1
                elif rec["status"] == "skip":
                    skip += 1
                else:
                    err += 1
                    errors.append(rec)
                if done % 100 == 0 or done == n:
                    print(f"  {done}/{n} ok={ok} skip={skip} err={err}", flush=True)

    report = {
        "n": n,
        "ok": ok,
        "skip": skip,
        "err": err,
        "seconds": round(time.time() - t0, 1),
        "errors": errors[:50],
    }
    out = REPO / "output" / "rebuild_pdf_markdown.report.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"done ok={ok} skip={skip} err={err} {report['seconds']}s → {out}", flush=True)
    if err:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
