#!/usr/bin/env python3
"""Full sequence recovery for reactions_from_downloaded_pdfs main table."""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import re
import shutil
import sys
import time
from collections import Counter
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

MAIN_DEFAULT = REPO / "output/reactions_from_downloaded_pdfs.csv"
MIN_AA = 50
SKIP_ENZ = frozenset({"", "-", "cyp", "cyp450", "cyp450_unspecified", "cyp450（推测）"})

SEQ_COLS = [
    "enzyme_fasta",
    "protein_sequence",
    "sequence_source",
    "sequence_accession",
    "sequence_confidence",
    "sequence_available",
    "sequence_retrieval_method",
    "sequence_length",
    "gold_sequence_eligible",
]


def _load_dotenv(path: Path) -> None:
    if not path.is_file():
        return
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        k, v = k.strip(), v.strip().strip('"').strip("'")
        if k and k not in os.environ:
            os.environ[k] = v


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _pmid(row: dict[str, str]) -> str:
    if (row.get("PubMed_ID") or "").strip():
        return (row.get("PubMed_ID") or "").strip()
    lit = (row.get("文献ID") or "").strip()
    if "PMID:" in lit.upper():
        return lit.split(";")[0].split(":")[-1].strip()
    m = re.search(r"\b(\d{5,9})\b", lit)
    if m:
        return m.group(1)
    sf = (row.get("source_file") or "").strip()
    if sf.lower().endswith(".pdf"):
        return Path(sf).stem
    return ""


def _adapt_row(row: dict[str, str]) -> dict[str, str]:
    out = dict(row)
    out["PubMed_ID"] = _pmid(out)
    if not (out.get("基因") or "").strip():
        out["基因"] = (out.get("酶") or "").strip()
    return out


def _seq_len(row: dict[str, str]) -> int:
    from sequence_provenance import fasta_sequence

    fa = (row.get("enzyme_fasta") or "").strip()
    if fa:
        return len(fasta_sequence(fa))
    return len((row.get("protein_sequence") or "").replace(" ", ""))


def _needs_sequence(row: dict[str, str]) -> bool:
    enz = (row.get("酶") or row.get("基因") or "").strip().lower()
    if enz in SKIP_ENZ or len(enz) < 2:
        return False
    return _seq_len(row) < MIN_AA


def _row_key(row: dict[str, str]) -> str:
    """Stable key: enzyme + organism only (accessions change after fetch)."""
    return "|".join(
        [
            (row.get("酶") or row.get("基因") or "").strip().upper(),
            (row.get("source_organism") or "").strip().lower()[:80],
        ]
    )


def _work_dedupe_key(row: dict[str, str]) -> str:
    """Dedupe API work with accession when present."""
    return "|".join(
        [
            (row.get("uniprot_accession") or "").strip().upper(),
            (row.get("genbank_id") or "").strip().upper(),
            _row_key(row),
        ]
    )


def _seed_from_chem_seq(rows: list[dict[str, str]], chem_path: Path) -> int:
    if not chem_path.is_file():
        return 0
    chem = list(csv.DictReader(chem_path.open(encoding="utf-8-sig", newline="")))
    by_key: dict[tuple[str, str, str, str], dict[str, str]] = {}
    for r in chem:
        if _seq_len(r) < MIN_AA:
            continue
        k = (
            _pmid(r),
            (r.get("酶") or "").strip().lower(),
            (r.get("底物") or "").strip().lower(),
            (r.get("产物") or "").strip().lower(),
        )
        by_key[k] = r
    seeded = 0
    for r in rows:
        if _seq_len(r) >= MIN_AA:
            continue
        hit = by_key.get(
            (
                _pmid(r),
                (r.get("酶") or "").strip().lower(),
                (r.get("底物") or "").strip().lower(),
                (r.get("产物") or "").strip().lower(),
            )
        )
        if not hit:
            continue
        for col in ("enzyme_fasta", "protein_sequence", "sequence_source", "sequence_accession", "sequence_confidence"):
            if (hit.get(col) or "").strip():
                r[col] = hit[col]
        if (r.get("protein_sequence") or "").strip() and not (r.get("enzyme_fasta") or "").strip():
            r["enzyme_fasta"] = f">{r.get('酶') or 'seq'}\n{r['protein_sequence']}"
        if _seq_len(r) >= MIN_AA:
            seeded += 1
    return seeded


def _ensure_cols(rows: list[dict[str, str]], fields: list[str]) -> list[str]:
    for c in SEQ_COLS:
        if c not in fields:
            fields.append(c)
    return fields


def _apply_hit(row: dict[str, str], hit: dict[str, str]) -> None:
    for k, v in hit.items():
        if v:
            row[k] = v
    if (row.get("enzyme_fasta") or "").strip() and not (row.get("protein_sequence") or "").strip():
        from sequence_provenance import fasta_sequence

        row["protein_sequence"] = fasta_sequence(row.get("enzyme_fasta") or "")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", type=Path, default=MAIN_DEFAULT)
    ap.add_argument(
        "--chem-seq",
        type=Path,
        default=REPO / "output/reactions_from_downloaded_pdfs_with_chem_seq.csv",
    )
    ap.add_argument("--limit", type=int, default=0, help="Limit unique recovery targets (0=all)")
    ap.add_argument("--no-tier3", action="store_true")
    ap.add_argument("--no-api", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    _load_dotenv(REPO / ".env")
    os.environ.setdefault("P450_ENTREZ_EMAIL", os.environ.get("ENTREZ_EMAIL", "plantcypdb.seq.recovery@example.com"))

    tier = _load_mod("recover_sequences_tiered", REPO / "scripts/recover_sequences_tiered.py")
    api = _load_mod("backfill_pubv2_release_via_api", REPO / "scripts/backfill_pubv2_release_via_api.py")
    from sequence_provenance import annotate_sequence_provenance, fasta_sequence

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    with args.csv.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    fields = _ensure_cols(rows, fields)

    seeded = _seed_from_chem_seq(rows, args.chem_seq)
    rows = [_adapt_row(r) for r in rows]

    targets = [r for r in rows if _needs_sequence(r)]
    uniq: dict[str, dict[str, str]] = {}
    for r in targets:
        uniq.setdefault(_row_key(r), dict(r))

    work = list(uniq.values())
    work.sort(
        key=lambda r: (
            0 if (r.get("genbank_id") or r.get("uniprot_accession") or "").strip() else 1,
            (r.get("confidence") or "") != "High",
            _pmid(r),
        )
    )
    if args.limit > 0:
        work = work[: args.limit]

    cache_path = REPO / "output/cache/sequence_recovery_tiers.json"
    cache: dict = {}
    if cache_path.is_file():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    stats: dict = {
        "seeded_from_chem_seq": seeded,
        "rows_total": len(rows),
        "rows_needing_before": len(targets),
        "unique_targets": len(work),
        "tiered_filled": 0,
        "api_filled": 0,
        "by_tier": {},
        "api_sources": {},
    }
    print(
        f"Main-table sequence recovery: {len(work)} unique targets "
        f"(from {len(targets)} rows, seeded={seeded}, tier3={'off' if args.no_tier3 else 'on'})",
        flush=True,
    )

    results_by_key: dict[str, dict[str, str]] = {}
    tier_miss: list[dict[str, str]] = []
    t0 = time.time()

    for i, row in enumerate(work, 1):
        rec = tier.recover_row(REPO, row, cache=cache, enable_tier3=not args.no_tier3)
        key = _row_key(row)
        if rec.get("ok"):
            stats["tiered_filled"] += 1
            t = str(rec.get("tier") or "?")
            stats["by_tier"][t] = stats["by_tier"].get(t, 0) + 1
        else:
            tier_miss.append(row)

        ann = annotate_sequence_provenance(row, min_aa=MIN_AA)
        for k, v in ann.items():
            row[k] = v
        if (row.get("enzyme_fasta") or "").strip():
            row["protein_sequence"] = fasta_sequence(row.get("enzyme_fasta") or "")
        if _seq_len(row) >= MIN_AA:
            results_by_key[key] = {c: row.get(c, "") for c in SEQ_COLS + ["genbank_id", "uniprot_accession"]}

        if i % 25 == 0 or i == len(work):
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")
            print(
                f"  tiered [{i}/{len(work)}] filled={stats['tiered_filled']} miss={len(tier_miss)}",
                flush=True,
            )

    cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")

    if not args.no_api and tier_miss:
        api_targets = [r for r in tier_miss if _needs_sequence(r)]
        api_uniq: dict[str, dict[str, str]] = {}
        for r in api_targets:
            api_uniq.setdefault(_row_key(r), dict(r))
        api_work = list(api_uniq.values())
        print(f"API fallback targets: {len(api_work)}", flush=True)
        api_stats = api.backfill_sequences(api_work, only_missing=True, limit=0)
        stats["api_targets"] = api_stats.get("targets", len(api_work))
        stats["api_filled"] = api_stats.get("filled", 0)
        stats["api_sources"] = api_stats.get("sources", {})
        for row in api_work:
            key = _row_key(row)
            ann = annotate_sequence_provenance(row, min_aa=MIN_AA)
            for k, v in ann.items():
                row[k] = v
            if (row.get("enzyme_fasta") or "").strip():
                row["protein_sequence"] = fasta_sequence(row.get("enzyme_fasta") or "")
            if _seq_len(row) >= MIN_AA:
                results_by_key[key] = {c: row.get(c, "") for c in SEQ_COLS + ["genbank_id", "uniprot_accession"]}

    # propagate to all rows
    for r in rows:
        hit = results_by_key.get(_row_key(r))
        if hit and (hit.get("enzyme_fasta") or hit.get("protein_sequence")):
            _apply_hit(r, hit)

    for r in rows:
        ann = annotate_sequence_provenance(r, min_aa=MIN_AA)
        for k, v in ann.items():
            if k in fields or k in SEQ_COLS:
                r[k] = v
        if (r.get("enzyme_fasta") or "").strip():
            r["protein_sequence"] = fasta_sequence(r.get("enzyme_fasta") or "")

    stats["rows_with_sequence_after"] = sum(1 for r in rows if _seq_len(r) >= MIN_AA)
    stats["still_missing"] = sum(1 for r in rows if _needs_sequence(r))
    stats["elapsed_seconds"] = round(time.time() - t0, 1)

    report = REPO / "output/table_clean" / f"main_sequence_recovery_{stamp}.json"
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text(json.dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8")

    if not args.dry_run:
        backup = args.csv.with_name(f"{args.csv.stem}.pre_seq_recover_{stamp}.bak.csv")
        shutil.copy2(args.csv, backup)
        fields = _ensure_cols(rows, fields)
        with args.csv.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        stats["backup"] = str(backup)

        import subprocess

        subprocess.run(
            [sys.executable, str(REPO / "scripts/export_main_with_chem_seq.py")],
            cwd=str(REPO),
            check=True,
        )

    print(json.dumps(stats, ensure_ascii=False, indent=2))
    print(f"Report → {report}")


if __name__ == "__main__":
    main()
