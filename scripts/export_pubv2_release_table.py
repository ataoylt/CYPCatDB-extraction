#!/usr/bin/env python3
"""
Export PCYPCatDB-PUB-v2 as a publication-ready flat table.

Columns (requested):
  PMID, Title, Authors, Journal, Year, Plant species, CYP name, CYP family,
  Protein sequence, Substrate name, Product name, Substrate SMILES,
  Product SMILES, Reaction type, Reaction center, Evidence text
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from sequence_provenance import annotate_sequence_provenance, fasta_sequence  # noqa: E402

RELEASE_COLS = [
    "record_id",
    "PMID",
    "Title",
    "Authors",
    "Journal",
    "Year",
    "Plant species",
    "CYP name",
    "CYP family",
    "Protein sequence",
    "sequence_available",
    "sequence_source",
    "sequence_confidence",
    "sequence_accession",
    "sequence_retrieval_method",
    "gold_sequence_eligible",
    "Substrate name",
    "Product name",
    "Substrate SMILES",
    "Product SMILES",
    "Reaction type",
    "Reaction center",
    "Evidence text",
    # provenance helpers (kept for audit; omit via --minimal)
    "DOI",
    "rc_mapping_method",
    "uniprot_accession",
]


def _strip_html(text: str) -> str:
    return re.sub(r"<[^>]+>", "", text or "").strip()


def _derive_cyp_family(enzyme: str, family: str) -> str:
    fam = (family or "").strip()
    if fam:
        return fam
    m = re.search(r"(CYP\d+[A-Z]?)", enzyme or "", flags=re.I)
    if not m:
        return ""
    # CYP75B → CYP75B (keep subfamily token as stored elsewhere); broaden to CYP75 if needed
    token = m.group(1).upper()
    m2 = re.match(r"(CYP\d+)", token)
    return m2.group(1) if m2 else token


def _reaction_center(row: dict[str, str]) -> str:
    sub = (row.get("sub_atom_idx") or "").strip()
    prod = (row.get("prod_atom_idx") or "").strip()
    bonds = (row.get("rc_changed_bonds") or "").strip()
    parts = []
    if sub:
        parts.append(f"substrate_atoms={sub}")
    if prod:
        parts.append(f"product_atoms={prod}")
    if bonds:
        parts.append(f"changed_bonds={bonds}")
    return "; ".join(parts)


def _evidence_text(row: dict[str, str]) -> str:
    for key in ("evidence_span", "supporting_sentence", "evidence_claim"):
        val = (row.get(key) or "").strip()
        if val:
            return val
    notes = (row.get("ai_notes") or "").strip()
    if not notes:
        return ""
    # drop noisy prefixes sometimes left by extractors
    notes = re.sub(r"^(ation;\s*)+", "", notes, flags=re.I)
    notes = re.sub(r"\s*;\s*section=unknown\s*$", "", notes, flags=re.I)
    return notes.strip()


def _journal_from_hit(hit: dict[str, Any]) -> str:
    if hit.get("journalTitle"):
        return str(hit["journalTitle"]).strip()
    ji = hit.get("journalInfo") or {}
    if isinstance(ji, dict):
        j = ji.get("journal") or {}
        if isinstance(j, dict):
            return str(j.get("title") or j.get("medlineAbbreviation") or "").strip()
        return str(ji.get("journal") or "").strip()
    return ""


def _year_from_hit(hit: dict[str, Any]) -> str:
    if hit.get("pubYear"):
        return str(hit["pubYear"]).strip()
    ji = hit.get("journalInfo") or {}
    if isinstance(ji, dict) and ji.get("yearOfPublication"):
        return str(ji["yearOfPublication"]).strip()
    for key in ("firstPublicationDate", "electronicPublicationDate", "dateOfCreation"):
        raw = str(hit.get(key) or "")
        m = re.match(r"(\d{4})", raw)
        if m:
            return m.group(1)
    return ""


def _load_manifest_meta(path: Path) -> dict[str, dict[str, str]]:
    if not path.is_file():
        return {}
    out: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            pmid = (row.get("pmid") or "").strip()
            if not pmid:
                continue
            out[pmid] = {
                "Title": _strip_html(row.get("title") or ""),
                "Journal": (row.get("journal") or "").strip(),
                "Year": (row.get("year") or "").strip(),
                "Authors": "",
            }
    return out


def _load_cache(path: Path) -> dict[str, dict[str, str]]:
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except json.JSONDecodeError:
        return {}


def _save_cache(path: Path, cache: dict[str, dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(cache, ensure_ascii=False, indent=2), encoding="utf-8")


def enrich_literature(
    pmids: list[str],
    *,
    cache_path: Path,
    manifest_path: Path,
    delay_sec: float = 0.25,
    fetch: bool = True,
) -> dict[str, dict[str, str]]:
    """Return PMID → {Title, Authors, Journal, Year}."""
    meta = _load_manifest_meta(manifest_path)
    cache = _load_cache(cache_path)
    # merge: cache overrides manifest when denser
    for pmid, val in cache.items():
        cur = meta.get(pmid, {})
        merged = {**cur, **{k: v for k, v in val.items() if v}}
        meta[pmid] = merged

    missing = [
        p
        for p in pmids
        if p
        and not (
            (meta.get(p) or {}).get("Authors")
            and (meta.get(p) or {}).get("Journal")
            and (meta.get(p) or {}).get("Year")
        )
    ]
    if fetch and missing:
        from literature_pipeline import fetch_record_by_pmid

        print(f"Fetching Europe PMC metadata for {len(missing)} PMIDs…", flush=True)
        for i, pmid in enumerate(missing, 1):
            hit = fetch_record_by_pmid(pmid)
            if not hit:
                if i % 50 == 0:
                    print(f"  [{i}/{len(missing)}] …", flush=True)
                if delay_sec:
                    time.sleep(delay_sec)
                continue
            payload = {
                "Title": _strip_html(str(hit.get("title") or "")),
                "Authors": str(hit.get("authorString") or "").strip(),
                "Journal": _journal_from_hit(hit),
                "Year": _year_from_hit(hit),
            }
            cur = meta.get(pmid, {})
            meta[pmid] = {**cur, **{k: v for k, v in payload.items() if v}}
            cache[pmid] = meta[pmid]
            if i % 50 == 0:
                _save_cache(cache_path, cache)
                print(f"  [{i}/{len(missing)}] cached", flush=True)
            if delay_sec:
                time.sleep(delay_sec)
        _save_cache(cache_path, cache)
    else:
        _save_cache(cache_path, {**cache, **{p: meta[p] for p in meta if p in cache or p in pmids}})
    return meta


def row_to_release(row: dict[str, str], lit: dict[str, str]) -> dict[str, str]:
    pmid = (row.get("PubMed_ID") or "").strip()
    title = _strip_html(lit.get("Title") or row.get("文献标题") or "")
    plant = (
        (row.get("accepted_organism_name") or "").strip()
        or (row.get("source_organism") or "").strip()
    )
    enzyme = (row.get("酶") or "").strip()
    # Prefer freeze-written fields; recompute if missing (idempotent).
    if (row.get("sequence_confidence") or "").strip():
        seq_meta = {
            "sequence_available": (row.get("sequence_available") or "").strip(),
            "sequence_source": (row.get("sequence_source") or "").strip(),
            "sequence_confidence": (row.get("sequence_confidence") or "").strip(),
            "sequence_accession": (row.get("sequence_accession") or "").strip(),
            "sequence_retrieval_method": (row.get("sequence_retrieval_method") or "").strip(),
            "gold_sequence_eligible": (row.get("gold_sequence_eligible") or "").strip(),
        }
    else:
        seq_meta = annotate_sequence_provenance(row)
    seq = fasta_sequence(row.get("enzyme_fasta") or "")
    # Hide non-viable / unavailable sequences from the public protein column
    if seq_meta.get("sequence_available") == "NO":
        seq = ""
    return {
        "record_id": (row.get("记录ID") or "").strip(),
        "PMID": pmid,
        "Title": title,
        "Authors": (lit.get("Authors") or "").strip(),
        "Journal": (lit.get("Journal") or "").strip(),
        "Year": (lit.get("Year") or "").strip(),
        "Plant species": plant,
        "CYP name": enzyme,
        "CYP family": _derive_cyp_family(enzyme, row.get("cyp_family") or ""),
        "Protein sequence": seq,
        "sequence_available": seq_meta.get("sequence_available") or "",
        "sequence_source": seq_meta.get("sequence_source") or "",
        "sequence_confidence": seq_meta.get("sequence_confidence") or "",
        "sequence_accession": seq_meta.get("sequence_accession") or "",
        "sequence_retrieval_method": seq_meta.get("sequence_retrieval_method") or "",
        "gold_sequence_eligible": seq_meta.get("gold_sequence_eligible") or "",
        "Substrate name": (row.get("底物") or "").strip(),
        "Product name": (row.get("产物") or "").strip(),
        "Substrate SMILES": (row.get("substrate_smiles") or "").strip(),
        "Product SMILES": (row.get("product_smiles") or "").strip(),
        "Reaction type": (row.get("reaction_type") or "").strip(),
        "Reaction center": _reaction_center(row),
        "Evidence text": _evidence_text(row),
        "DOI": (row.get("DOI") or "").strip(),
        "rc_mapping_method": (row.get("rc_mapping_method") or "").strip(),
        "uniprot_accession": (row.get("uniprot_accession") or "").strip(),
    }


def coverage_report(rows: list[dict[str, str]]) -> dict[str, Any]:
    n = len(rows)
    out: dict[str, Any] = {"n_rows": n, "fields": {}}
    skip = {
        "DOI",
        "rc_mapping_method",
        "uniprot_accession",
        "record_id",
        "sequence_source",
        "sequence_confidence",
        "sequence_accession",
        "sequence_retrieval_method",
        "gold_sequence_eligible",
        "sequence_available",
    }
    for col in RELEASE_COLS:
        if col in skip:
            continue
        filled = sum(1 for r in rows if (r.get(col) or "").strip())
        out["fields"][col] = {"filled": filled, "pct": round(100.0 * filled / n, 1) if n else 0.0}
    out["n_unique_pmid"] = len({r["PMID"] for r in rows if r.get("PMID")})
    out["sequence_available_YES"] = sum(1 for r in rows if (r.get("sequence_available") or "") == "YES")
    out["gold_sequence_eligible_Y"] = sum(1 for r in rows if (r.get("gold_sequence_eligible") or "") == "Y")
    from collections import Counter

    out["sequence_confidence"] = dict(Counter((r.get("sequence_confidence") or "SEQ_NONE") for r in rows))
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cohort",
        type=Path,
        default=REPO / "output/provenance/cohorts/PCYPCatDB-PUB-v2.csv",
    )
    ap.add_argument(
        "--out",
        type=Path,
        default=REPO / "output/provenance/releases/PCYPCatDB-PUB-v2_release_table.csv",
    )
    ap.add_argument(
        "--cache",
        type=Path,
        default=REPO / "output/provenance/releases/pmid_literature_cache.json",
    )
    ap.add_argument(
        "--manifest",
        type=Path,
        default=REPO / "output/literature_bulk_manifest.csv",
    )
    ap.add_argument("--no-fetch", action="store_true", help="Do not call Europe PMC")
    ap.add_argument("--minimal", action="store_true", help="Only the 16 requested columns (+record_id)")
    ap.add_argument("--delay", type=float, default=0.2)
    args = ap.parse_args()

    with args.cohort.open(encoding="utf-8-sig", newline="") as fh:
        src = list(csv.DictReader(fh))

    pmids = sorted({(r.get("PubMed_ID") or "").strip() for r in src if (r.get("PubMed_ID") or "").strip()})
    lit_by_pmid = enrich_literature(
        pmids,
        cache_path=args.cache,
        manifest_path=args.manifest,
        delay_sec=args.delay,
        fetch=not args.no_fetch,
    )

    out_rows = [row_to_release(r, lit_by_pmid.get((r.get("PubMed_ID") or "").strip(), {})) for r in src]

    cols = [
        c
        for c in RELEASE_COLS
        if not args.minimal
        or c
        in {
            "record_id",
            "PMID",
            "Title",
            "Authors",
            "Journal",
            "Year",
            "Plant species",
            "CYP name",
            "CYP family",
            "Protein sequence",
            "Substrate name",
            "Product name",
            "Substrate SMILES",
            "Product SMILES",
            "Reaction type",
            "Reaction center",
            "Evidence text",
        }
    ]

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(out_rows)

    report = coverage_report(out_rows)
    report_path = args.out.with_suffix(".coverage.json")
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"Wrote {len(out_rows)} rows → {args.out}")
    print(f"Coverage → {report_path}")
    for col, stats in report["fields"].items():
        print(f"  {col}: {stats['filled']}/{report['n_rows']} ({stats['pct']}%)")


if __name__ == "__main__":
    main()
