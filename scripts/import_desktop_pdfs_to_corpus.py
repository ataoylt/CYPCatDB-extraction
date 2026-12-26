#!/usr/bin/env python3
"""Copy PMID-named PDFs from Desktop/pdf into output/pdfs for extraction."""

from __future__ import annotations

import csv
import re
import shutil
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DESKTOP = Path.home() / "Desktop" / "pdf"
OUT_PDFS = REPO / "output" / "pdfs"
REPORT = REPO / "output" / "desktop_pdf_import_report.csv"
EXTRACT_LIST = REPO / "output" / "desktop_pdf_imported_for_extract.txt"


def main() -> None:
    OUT_PDFS.mkdir(parents=True, exist_ok=True)
    pmid_re = re.compile(r"^\d+\.pdf$", re.I)

    copied: list[str] = []
    skipped_exists: list[str] = []
    skipped_non_pmid: list[str] = []

    for src in sorted(DESKTOP.iterdir()):
        if not src.is_file() or src.suffix.lower() != ".pdf":
            continue
        if not pmid_re.match(src.name):
            skipped_non_pmid.append(src.name)
            continue
        dst = OUT_PDFS / src.name
        if dst.exists() and dst.stat().st_size > 0:
            skipped_exists.append(src.name)
            continue
        shutil.copy2(src, dst)
        copied.append(src.name)

    with REPORT.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["action", "filename"])
        for name in copied:
            w.writerow(["copied", name])
        for name in skipped_exists:
            w.writerow(["already_in_corpus", name])
        for name in skipped_non_pmid:
            w.writerow(["skipped_non_pmid", name])

    EXTRACT_LIST.write_text("\n".join(copied) + ("\n" if copied else ""), encoding="utf-8")

    print(f"桌面 PDF 目录: {DESKTOP}")
    print(f"管线 PDF 目录: {OUT_PDFS}")
    print(f"新复制: {len(copied)}")
    print(f"已在库中: {len(skipped_exists)}")
    print(f"非 PMID 命名跳过: {len(skipped_non_pmid)}")
    print(f"导入报告: {REPORT}")
    print(f"待抽取列表: {EXTRACT_LIST}")


if __name__ == "__main__":
    main()
