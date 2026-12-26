#!/usr/bin/env python3
"""
Batch-fill PUB-v2 release fields via public APIs:

  Protein sequence  ← UniProt REST (+ NCBI Protein / local PCPD fallback)
  SMILES            ← PubChem → CIR → OPSIN → ChEBI cascade (prefer isomeric)

Updates:
  - output/provenance/releases/PCYPCatDB-PUB-v2_release_table.csv
  - optionally patches cohort SSOT enzyme_fasta / smiles source columns
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))


def _fasta_seq(raw: str) -> str:
    if not raw:
        return ""
    parts = []
    for line in raw.replace("\r", "").split("\n"):
        s = line.strip()
        if not s or s.startswith(">"):
            continue
        parts.append(re.sub(r"[^A-Za-z*]", "", s))
    return "".join(parts)


def _load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _write_csv(path: Path, rows: list[dict[str, str]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = fieldnames or list(rows[0].keys())
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _uniprot_by_accession(acc: str, delay: float = 0.5) -> str:
    """Direct UniProt entry fetch → amino-acid sequence."""
    from bio_enrich import _http_get

    acc = (acc or "").strip().split(".")[0]
    if not acc:
        return ""
    url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
    status, body = _http_get(url, timeout=60)
    if delay > 0:
        time.sleep(delay)
    if status != 200 or not body or body.lstrip().startswith("{"):
        return ""
    return _fasta_seq(body)


def backfill_sequences(
    cohort: list[dict[str, str]],
    *,
    only_missing: bool = True,
    limit: int = 0,
) -> dict[str, Any]:
    from bio_enrich import _load_cache, _save_cache, get_enzyme_entry_with_local_fallback

    cache_path = REPO / "output" / "cache" / "uniprot_fasta.json"
    cache = _load_cache(cache_path)
    stats = {
        "targets": 0,
        "filled": 0,
        "by_accession": 0,
        "by_gene_org": 0,
        "already": 0,
        "miss": 0,
        "sources": {},
    }

    # unique queries for missing rows
    targets: list[dict[str, str]] = []
    for row in cohort:
        has = bool(_fasta_seq(row.get("enzyme_fasta") or ""))
        if only_missing and has:
            stats["already"] += 1
            continue
        targets.append(row)
    if limit > 0:
        targets = targets[:limit]
    stats["targets"] = len(targets)

    print(f"Sequence targets: {len(targets)}", flush=True)
    for i, row in enumerate(targets, 1):
        gene = (row.get("酶") or row.get("基因") or "").strip()
        org = (row.get("accepted_organism_name") or row.get("source_organism") or "").strip()
        tax = (row.get("ncbi_taxid") or "3193").strip() or "3193"
        acc = (row.get("uniprot_accession") or "").strip()
        gb = (row.get("genbank_id") or "").strip()
        seq = ""
        source = ""

        # 1) accession direct
        if acc and not re.match(r"^(OP|XP|NP|WP|YP)_", acc, re.I):
            # likely UniProt-style
            seq = _uniprot_by_accession(acc)
            if seq:
                source = "uniprot_accession"
                stats["by_accession"] += 1

        # 2) gene + organism cascade
        if not seq:
            ent = get_enzyme_entry_with_local_fallback(
                gene,
                organism_name=org,
                taxonomy_id=tax,
                genbank_id=gb or acc,
                cache=cache,
                repo_root=REPO,
            )
            seq = _fasta_seq(ent.get("enzyme_fasta") or "")
            if seq:
                source = ent.get("sequence_source") or ent.get("query_mode") or "uniprot_search"
                stats["by_gene_org"] += 1
                if not acc and ent.get("uniprot_accession"):
                    row["uniprot_accession"] = ent["uniprot_accession"]
                if ent.get("genbank_id") and not row.get("genbank_id"):
                    row["genbank_id"] = ent["genbank_id"]
                if ent.get("sequence_source"):
                    row["sequence_source"] = ent["sequence_source"]

        if seq:
            # store as minimal FASTA
            hdr = row.get("uniprot_accession") or gene or row.get("记录ID") or "seq"
            row["enzyme_fasta"] = f">{hdr}\n{seq}"
            stats["filled"] += 1
            stats["sources"][source] = stats["sources"].get(source, 0) + 1
        else:
            stats["miss"] += 1

        if i % 25 == 0 or i == len(targets):
            _save_cache(cache_path, cache)
            print(
                f"  [{i}/{len(targets)}] filled={stats['filled']} miss={stats['miss']}",
                flush=True,
            )

    _save_cache(cache_path, cache)
    return stats


def backfill_smiles(
    cohort: list[dict[str, str]],
    *,
    refresh_all: bool = False,
    limit_compounds: int = 0,
) -> dict[str, Any]:
    """Fill/upgrade SMILES via PubChem→CIR→OPSIN→ChEBI. Keeps existing if API misses."""
    from bio_enrich import _load_cache, _save_cache, get_compound_from_pubchem, normalize_compound_name

    cache_path = REPO / "output" / "cache" / "pubchem_smiles.json"
    cache = _load_cache(cache_path)
    stats = {"compounds": 0, "api_hit": 0, "api_miss": 0, "rows_updated_sub": 0, "rows_updated_prod": 0}

    names: set[str] = set()
    for row in cohort:
        for key in ("底物", "产物"):
            n = normalize_compound_name(row.get(key))
            if not n:
                continue
            if refresh_all:
                names.add(n)
            else:
                # only if smiles empty OR no source tag
                if key == "底物":
                    smi = (row.get("substrate_smiles") or "").strip()
                    src = (row.get("substrate_smiles_source") or "").strip()
                else:
                    smi = (row.get("product_smiles") or "").strip()
                    src = (row.get("product_smiles_source") or "").strip()
                if (not smi) or (not src):
                    names.add(n)

    name_list = sorted(names)
    if limit_compounds > 0:
        name_list = name_list[:limit_compounds]
    stats["compounds"] = len(name_list)
    print(f"SMILES compound queries: {len(name_list)}", flush=True)

    resolved: dict[str, dict[str, str]] = {}
    for i, name in enumerate(name_list, 1):
        rec = get_compound_from_pubchem(name, cache=cache)
        resolved[name] = rec
        if rec.get("smiles_used"):
            stats["api_hit"] += 1
        else:
            stats["api_miss"] += 1
        if i % 50 == 0 or i == len(name_list):
            _save_cache(cache_path, cache)
            print(
                f"  [{i}/{len(name_list)}] hit={stats['api_hit']} miss={stats['api_miss']}",
                flush=True,
            )

    _save_cache(cache_path, cache)

    for row in cohort:
        for kind, name_key, smi_key, iso_key, src_key in (
            ("sub", "底物", "substrate_smiles", "substrate_smiles_isomeric", "substrate_smiles_source"),
            ("prod", "产物", "product_smiles", "product_smiles_isomeric", "product_smiles_source"),
        ):
            n = normalize_compound_name(row.get(name_key))
            if not n or n not in resolved:
                continue
            rec = resolved[n]
            used = (rec.get("smiles_used") or "").strip()
            if not used:
                continue
            old = (row.get(smi_key) or "").strip()
            # Prefer API isomeric; only overwrite empty or when API claims stereo / better source
            api_src = (rec.get("smiles_source") or "pubchem").strip()
            iso = (rec.get("isomeric_smiles") or used).strip()
            if not old:
                row[smi_key] = used
                row[iso_key] = iso
                row[src_key] = api_src
                stats["rows_updated_sub" if kind == "sub" else "rows_updated_prod"] += 1
            elif not (row.get(src_key) or "").strip():
                # keep structure, annotate source; upgrade to isomeric if current has no stereo and API does
                row[src_key] = api_src or "api_verified"
                if "@" not in old and ("@" in iso or "/" in iso or "\\" in iso):
                    row[smi_key] = used
                    row[iso_key] = iso
                stats["rows_updated_sub" if kind == "sub" else "rows_updated_prod"] += 1

    return stats


def rebuild_release(cohort: list[dict[str, str]], release_path: Path) -> Path:
    from export_pubv2_release_table import enrich_literature, row_to_release

    # prefer minimal columns matching existing release
    existing_cols = None
    if release_path.is_file():
        with release_path.open(encoding="utf-8-sig", newline="") as fh:
            existing_cols = list(csv.DictReader(fh).fieldnames or [])

    cache = REPO / "output/provenance/releases/pmid_literature_cache.json"
    manifest = REPO / "output/literature_bulk_manifest.csv"
    pmids = sorted({(r.get("PubMed_ID") or "").strip() for r in cohort if (r.get("PubMed_ID") or "").strip()})
    lit = enrich_literature(pmids, cache_path=cache, manifest_path=manifest, fetch=False)
    out_rows = [row_to_release(r, lit.get((r.get("PubMed_ID") or "").strip(), {})) for r in cohort]
    cols = existing_cols or list(out_rows[0].keys())
    _write_csv(release_path, out_rows, cols)
    return release_path


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cohort",
        type=Path,
        default=REPO / "output/provenance/cohorts/PCYPCatDB-PUB-v2.csv",
    )
    ap.add_argument(
        "--release",
        type=Path,
        default=REPO / "output/provenance/releases/PCYPCatDB-PUB-v2_release_table.csv",
    )
    ap.add_argument("--skip-seq", action="store_true")
    ap.add_argument("--skip-smiles", action="store_true")
    ap.add_argument("--refresh-smiles", action="store_true", help="Query all compounds, not only unsourced")
    ap.add_argument("--limit-seq", type=int, default=0)
    ap.add_argument("--limit-smiles", type=int, default=0)
    ap.add_argument("--write-cohort", action="store_true", help="Write enriched fields back to cohort CSV")
    args = ap.parse_args()

    # NCBI polite pool
    if not (os.environ.get("P450_ENTREZ_EMAIL") or os.environ.get("ENTREZ_EMAIL")):
        os.environ["P450_ENTREZ_EMAIL"] = "plantcypdb.release@local"

    cohort = _load_csv(args.cohort)
    report: dict[str, Any] = {"cohort": str(args.cohort), "n": len(cohort)}

    if not args.skip_seq:
        report["sequence"] = backfill_sequences(cohort, limit=args.limit_seq)
    if not args.skip_smiles:
        report["smiles"] = backfill_smiles(
            cohort, refresh_all=args.refresh_smiles, limit_compounds=args.limit_smiles
        )

    if args.write_cohort:
        _write_csv(args.cohort, cohort, list(cohort[0].keys()))
        print(f"Cohort updated → {args.cohort}", flush=True)

    # Always rebuild release from (possibly mutated) in-memory cohort
    # If not writing cohort, rebuild from memory copy via temporary merge into release only
    rebuild_release(cohort, args.release)
    # Mirror to 程序设计报告 if present
    mirror = Path("/Users/yangliantao/Desktop/程序设计报告/data/releases/PCYPCatDB-PUB-v2_release_table.csv")
    if mirror.parent.is_dir():
        import shutil

        shutil.copy2(args.release, mirror)

    # coverage snapshot
    from export_pubv2_release_table import coverage_report, row_to_release, enrich_literature

    lit = enrich_literature(
        sorted({(r.get("PubMed_ID") or "").strip() for r in cohort if (r.get("PubMed_ID") or "").strip()}),
        cache_path=REPO / "output/provenance/releases/pmid_literature_cache.json",
        manifest_path=REPO / "output/literature_bulk_manifest.csv",
        fetch=False,
    )
    release_rows = [row_to_release(r, lit.get((r.get("PubMed_ID") or "").strip(), {})) for r in cohort]
    cov = coverage_report(release_rows)
    report["coverage"] = cov
    out_report = args.release.with_suffix(".api_backfill.report.json")
    out_report.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print(f"Report → {out_report}")
    print(f"Release → {args.release}")
    for col in ("Protein sequence", "Substrate SMILES", "Product SMILES"):
        s = cov["fields"].get(col, {})
        print(f"  {col}: {s.get('filled')}/{cov['n_rows']} ({s.get('pct')}%)")


if __name__ == "__main__":
    # allow importing export helpers as module name
    sys.path.insert(0, str(REPO / "scripts"))
    main()
