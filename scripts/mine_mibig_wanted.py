#!/usr/bin/env python3
"""Reverse-mine MIBiG empty-substrate P450 rows via cluster PMIDs.

Writes wanted PMID lists, optionally downloads PDFs into output/pdfs with a
dedicated manifest, and extracts into the microbial table — not the plant main CSV.

  python scripts/mine_mibig_wanted.py
  python scripts/mine_mibig_wanted.py --download
  python scripts/mine_mibig_wanted.py --extract   # LLM + QC on the new table only
  python scripts/mine_mibig_wanted.py --qc        # Claim + BM3 mutant_id audit

Do not run recover_claims_strict on the plant table to fill MIBiG E–S–P.
That script only repairs Claim quotes on rows that already exist.
"""

from __future__ import annotations

import csv
import os
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

WANTED_CSV = REPO / "output" / "biosynth_microbe" / "reactions_from_wanted_pdfs.csv"


def _write_pdf_name_list(pmid_file: Path, dest: Path) -> int:
    names = []
    for ln in pmid_file.read_text(encoding="utf-8").splitlines():
        pid = ln.strip()
        if pid.isdigit():
            names.append(f"{pid}.pdf")
    dest.write_text("\n".join(names) + ("\n" if names else ""), encoding="utf-8")
    return len(names)


def qc_wanted_extract(csv_path: Path = WANTED_CSV) -> None:
    if not csv_path.is_file():
        print(f"尚无抽取表，跳过 QC：{csv_path}")
        return
    out = csv_path.with_name(csv_path.stem + "_claim_qc.csv")
    subprocess.run(
        [
            sys.executable,
            str(REPO / "scripts" / "validate_claim_quotes.py"),
            "--csv",
            str(csv_path),
            "--text-col",
            "supporting_sentence",
            "--out",
            str(out),
        ],
        check=False,
    )
    with csv_path.open(encoding="utf-8-sig", newline="") as f:
        data = list(csv.DictReader(f))
    bm3_re = re.compile(r"cyp102a1|p450[\s-]?bm-?3|\bbm3\b", re.I)
    bm3 = [
        r
        for r in data
        if bm3_re.search(f"{r.get('酶') or ''} {r.get('基因') or ''} {r.get('ai_notes') or ''}")
    ]
    missing_mut = []
    for r in bm3:
        mid = (r.get("mutant_id") or "").strip()
        if not mid:
            m = re.search(r"mutant_id:([^\s;]+)", r.get("ai_notes") or "")
            mid = m.group(1) if m else ""
        if not mid:
            missing_mut.append(r)
    low_path = csv_path.parent / "wanted_extract_low_confidence.csv"
    qc_rows: list[dict[str, str]] = []
    if out.is_file():
        with out.open(encoding="utf-8-sig", newline="") as f:
            qc_rows = list(csv.DictReader(f))
    low = [
        r
        for r in qc_rows
        if (r.get("claim_confidence") or "").lower() in {"low", "empty", "missing_source"}
    ]
    fields = list(low[0].keys()) if low else ["source_file", "酶", "底物", "产物", "claim_confidence"]
    with low_path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(low)
    report = csv_path.parent / "wanted_extract_qc_summary.md"
    report.write_text(
        "\n".join(
            [
                "# 微生物通缉 PDF 抽取 QC",
                "",
                f"- 抽取表：`{csv_path.name}` 共 {len(data)} 行",
                f"- Claim 子串校验：`{out.name}`",
                f"- 低置信/空 Claim/缺正文：{len(low)} 行 → `{low_path.name}`",
                f"- BM3/CYP102A1 行：{len(bm3)}；缺 mutant_id：{len(missing_mut)}",
                "",
                "缺 mutant_id 的 BM3 行不得进入 ML 基准。`--full` 仅在 Claim ok 比例和 BM3 突变体覆盖可接受后再开。",
                "",
            ]
        ),
        encoding="utf-8",
    )
    print(
        f"QC: rows={len(data)} claim_low={len(low)} bm3={len(bm3)} "
        f"bm3_missing_mutant={len(missing_mut)} → {report}"
    )


def main() -> None:
    import argparse

    from harvest_biosynth_microbe import main as harvest_main
    from harvest_biosynth_microbe import write_wanted_pmid_lists

    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--extract", action="store_true")
    ap.add_argument("--qc", action="store_true", help="只对已有 wanted 抽取表做 Claim/BM3 校验")
    ap.add_argument(
        "--full",
        action="store_true",
        help="download every cluster PMID (default: 3 per BGC + BM3 seeds)",
    )
    args, _ = ap.parse_known_args()

    stats = write_wanted_pmid_lists()
    print(
        f"MIBiG P450 BGCs={stats['n_bgc']} unique PMIDs={stats['n_full']} "
        f"priority={stats['n_priority']}"
    )
    print(f"  full      {stats['full']}")
    print(f"  priority  {stats['priority']}")
    print(f"  BM3       {stats['bm3']}")
    print(f"  download  {stats['download']}")

    pmid_file = stats["full"] if args.full else stats["download"]
    name_list = REPO / "output" / "biosynth_microbe" / "wanted_pdf_names.txt"
    n_names = _write_pdf_name_list(pmid_file, name_list)
    print(f"PDF name list ({n_names}): {name_list}")

    if args.download:
        os.environ["P450_BULK_MANIFEST"] = str(
            REPO / "output" / "biosynth_microbe" / "wanted_manifest.csv"
        )
        from literature_bulk_download import run_bulk_download_pmids

        run_bulk_download_pmids(REPO, pmid_file=pmid_file)

    if args.extract:
        os.environ["P450_ORGANISM_SCOPE"] = os.environ.get(
            "P450_ORGANISM_SCOPE", "biosynth_microbe"
        )
        os.environ.setdefault("P450_PDF_ENGINE", "auto")
        os.environ["P450_EXTRACT_CSV"] = str(WANTED_CSV)
        os.environ["P450_EXTRACT_MD"] = str(
            REPO / "output" / "biosynth_microbe" / "reactions_from_wanted_pdfs.md"
        )
        os.environ["P450_EXTRACT_DONE_FILE"] = str(
            REPO / "output" / "biosynth_microbe" / "extract_wanted_done.txt"
        )
        os.environ["P450_PDF_EXTRACT_RERUN_LIST"] = str(name_list)
        from pdf_corpus_extract import batch_extract_from_pdf_dir

        try:
            from p450_data_crew import build_llm

            llm = build_llm()
        except Exception as e:
            print(f"无法初始化 LLM（{e}），跳过抽取。", flush=True)
            llm = None
        if llm is not None:
            batch_extract_from_pdf_dir(REPO, llm=llm, only_new=True)
            harvest_main()
            qc_wanted_extract(WANTED_CSV)

    if args.qc and not args.extract:
        qc_wanted_extract(WANTED_CSV)


if __name__ == "__main__":
    main()
