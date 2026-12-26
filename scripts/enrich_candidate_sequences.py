#!/usr/bin/env python3
"""
Enrich candidate-layer enzyme sequences after chem dry-run.

Does NOT promote to SSOT. Writes under output/post_extract_dryrun/chem/.

Usage:
  python scripts/enrich_candidate_sequences.py
  python scripts/enrich_candidate_sequences.py --limit 500
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
import time
from collections import Counter
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _load(path: Path, delim: str = ",") -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delim))


def _write(path: Path, rows: list[dict[str, str]], delim: str = "\t") -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields: list[str] = []
    seen: set[str] = set()
    for r in rows:
        for k in r:
            if k not in seen:
                seen.add(k)
                fields.append(k)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter=delim, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _load_tier_mod():
    spec = importlib.util.spec_from_file_location(
        "recover_sequences_tiered",
        ROOT / "scripts/recover_sequences_tiered.py",
    )
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> None:
    ap = argparse.ArgumentParser(description="Candidate-layer enzyme sequence enrichment")
    ap.add_argument("--cleaned", type=Path, default=ROOT / "output/reactions_cleaned.csv")
    ap.add_argument(
        "--chem-candidates",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/chem/chem_candidates.tsv",
    )
    ap.add_argument("--out-dir", type=Path, default=ROOT / "output/post_extract_dryrun/chem")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--no-tier3", action="store_true", help="Skip family-inferred Tier3")
    args = ap.parse_args()

    from sequence_provenance import annotate_sequence_provenance

    tier = _load_tier_mod()
    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    cleaned = _load(args.cleaned)
    chem = _load(args.chem_candidates, delim="\t") if args.chem_candidates.exists() else []

    # Prefer KEEP/RC-eligible/REVIEW with resolved enzyme for sequence priority
    priority_pmids: set[str] = set()
    for r in chem:
        if r.get("promotion_ready") == "Y" or r.get("rc_eligible") == "Y":
            if (r.get("pmid") or "").strip():
                priority_pmids.add(r["pmid"].strip())

    def _need(r: dict[str, str]) -> bool:
        fasta = (r.get("enzyme_fasta") or "").strip()
        if fasta and len(tier._fasta_seq(fasta)) >= 50:
            return False
        enz = (r.get("酶") or r.get("基因") or "").strip()
        acc = (r.get("uniprot_accession") or r.get("genbank_id") or "").strip()
        return bool(enz or acc)

    targets = [r for r in cleaned if _need(r)]
    # stable unique by enzyme+organism+accession to avoid hammering APIs
    uniq: dict[str, dict[str, str]] = {}
    for r in targets:
        key = "|".join(
            [
                (r.get("uniprot_accession") or "").strip().upper(),
                (r.get("genbank_id") or "").strip().upper(),
                (r.get("酶") or r.get("基因") or "").strip().upper(),
                (r.get("source_organism") or "").strip().lower()[:60],
            ]
        )
        if key not in uniq:
            uniq[key] = r
        else:
            # prefer priority PMID rows
            pmid = ""
            lit = r.get("文献ID") or ""
            import re

            m = re.search(r"(\d{5,9})", lit)
            pmid = m.group(1) if m else ""
            if pmid in priority_pmids:
                uniq[key] = r

    work = list(uniq.values())
    # prioritize promotion-ready / accession-present
    def _rank(r: dict[str, str]) -> tuple[int, int]:
        has_acc = 1 if (r.get("uniprot_accession") or r.get("genbank_id") or "").strip() else 0
        lit = r.get("文献ID") or ""
        import re

        m = re.search(r"(\d{5,9})", lit)
        pmid = m.group(1) if m else ""
        pri = 1 if pmid in priority_pmids else 0
        return (-pri, -has_acc)

    work.sort(key=_rank)
    if args.limit > 0:
        work = work[: args.limit]

    cache_path = ROOT / "output/cache/sequence_recovery_tiers.json"
    cache: dict = {}
    if cache_path.is_file():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    print(f"[seq-enrich] unique enzyme targets: {len(work)} (from {len(targets)} cleaned rows needing seq)", flush=True)
    t0 = time.time()
    filled = 0
    by_tier: Counter[str] = Counter()
    results_by_key: dict[str, dict[str, str]] = {}

    for i, row in enumerate(work, 1):
        rec = tier.recover_row(ROOT, row, cache=cache, enable_tier3=not args.no_tier3)
        key = "|".join(
            [
                (row.get("uniprot_accession") or "").strip().upper(),
                (row.get("genbank_id") or "").strip().upper(),
                (row.get("酶") or row.get("基因") or "").strip().upper(),
                (row.get("source_organism") or "").strip().lower()[:60],
            ]
        )
        if rec.get("ok"):
            filled += 1
            by_tier[str(rec.get("tier") or "?")] += 1
            # recover_row mutates row
        ann = annotate_sequence_provenance(row, min_aa=50)
        for k, v in ann.items():
            row[k] = v
        results_by_key[key] = {
            "enzyme_fasta": row.get("enzyme_fasta") or "",
            "uniprot_accession": row.get("uniprot_accession") or "",
            "genbank_id": row.get("genbank_id") or "",
            "sequence_source": row.get("sequence_source") or "",
            "sequence_available": row.get("sequence_available") or "",
            "sequence_confidence": row.get("sequence_confidence") or "",
            "sequence_length": row.get("sequence_length") or "",
        }
        if i % 25 == 0 or i == len(work):
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")
            print(f"  [{i}/{len(work)}] filled={filled}", flush=True)

    cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")

    # Merge onto cleaned copy
    for r in cleaned:
        key = "|".join(
            [
                (r.get("uniprot_accession") or "").strip().upper(),
                (r.get("genbank_id") or "").strip().upper(),
                (r.get("酶") or r.get("基因") or "").strip().upper(),
                (r.get("source_organism") or "").strip().lower()[:60],
            ]
        )
        hit = results_by_key.get(key)
        if hit and (hit.get("enzyme_fasta") or "").strip():
            for k, v in hit.items():
                if v:
                    r[k] = v

    cleaned_out = out_dir / "reactions_cleaned.with_sequences.candidate.csv"
    _write(cleaned_out, cleaned, delim=",")

    # Merge key fields onto chem_candidates by enzyme name + pmid soft match
    if chem:
        seq_by_enzyme: dict[str, dict[str, str]] = {}
        for key, hit in results_by_key.items():
            enz = key.split("|")[2]
            if enz and (hit.get("enzyme_fasta") or "").strip():
                seq_by_enzyme[enz] = hit
        for r in chem:
            enz = (r.get("enzyme_canonical") or r.get("enzyme_raw") or "").strip().upper()
            hit = seq_by_enzyme.get(enz)
            if hit:
                r["enzyme_fasta"] = hit.get("enzyme_fasta") or ""
                r["sequence_available"] = hit.get("sequence_available") or ""
                r["sequence_source"] = hit.get("sequence_source") or ""
                r["sequence_confidence"] = hit.get("sequence_confidence") or ""
                r["sequence_length"] = hit.get("sequence_length") or ""
                if hit.get("uniprot_accession") and not (r.get("uniprot_accession") or "").strip():
                    r["uniprot_accession"] = hit["uniprot_accession"]
        chem_out = out_dir / "chem_candidates.with_sequences.tsv"
        _write(chem_out, chem, delim="\t")
    else:
        chem_out = out_dir / "chem_candidates.with_sequences.tsv"

    with_seq = sum(1 for r in cleaned if (r.get("enzyme_fasta") or "").strip())
    report = {
        "audit": "candidate_sequence_enrichment",
        "date": date.today().isoformat(),
        "ssot_untouched": True,
        "unique_targets": len(work),
        "filled": filled,
        "by_tier": dict(by_tier),
        "cleaned_rows_with_fasta": with_seq,
        "cleaned_rows_total": len(cleaned),
        "elapsed_seconds": round(time.time() - t0, 1),
        "outputs": {
            "cleaned_with_sequences": str(cleaned_out),
            "chem_with_sequences": str(chem_out),
        },
    }
    report_path = out_dir / "sequence_enrichment_report.json"
    report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))
    print(f"Report → {report_path}")


if __name__ == "__main__":
    main()
