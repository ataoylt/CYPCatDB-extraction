#!/usr/bin/env python3
"""
Post-PDF-extract merge audit (dry-run).

Compares candidate extraction evidence against SSOT without promoting.
Principle: 1 new evidence ≠ 1 new catalytic event.

Usage:
  python scripts/post_extract_merge_audit.py
  python scripts/post_extract_merge_audit.py \
      --extract output/reactions_from_downloaded_pdfs.csv \
      --ssot output/provenance/PCYPCatDB_provenance_v3.csv \
      --out-dir output/post_extract_dryrun
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

_RE_PMID = re.compile(r"(?:PMID[:\s]*)?(\d{5,9})", re.I)
_RE_CYP = re.compile(r"CYP\d{1,3}[A-Z]?\d*", re.I)


def _norm_text(s: str) -> str:
    s = (s or "").strip().lower()
    s = re.sub(r"\s+", " ", s)
    s = s.replace("−", "-").replace("–", "-")
    return s


def _norm_enzyme(s: str) -> str:
    s = (s or "").strip()
    m = _RE_CYP.search(s)
    if m:
        return m.group(0).upper()
    return _norm_text(s).upper()


def _pmid_from_row(row: dict[str, str], *, extract: bool = False) -> str:
    if extract:
        lit = row.get("文献ID") or ""
        m = _RE_PMID.search(lit)
        if m:
            return m.group(1)
        sf = row.get("source_file") or ""
        m = _RE_PMID.search(sf)
        return m.group(1) if m else ""
    return (row.get("PubMed_ID") or "").strip()


def _event_key(pmid: str, enzyme: str, substrate: str, product: str) -> str:
    return "|".join(
        [
            pmid.strip(),
            _norm_enzyme(enzyme),
            _norm_text(substrate),
            _norm_text(product),
        ]
    )


def _evidence_fingerprint(row: dict[str, str]) -> str:
    blob = "||".join(
        [
            (row.get("evidence_span") or row.get("supporting_sentence") or "")[:400],
            row.get("paragraph_id") or "",
            row.get("sentence_id") or "",
            row.get("text_section") or "",
            row.get("source_file") or "",
        ]
    )
    return hashlib.sha1(blob.encode("utf-8", errors="replace")).hexdigest()[:16]


def _load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def _span_relocatable(row: dict[str, str], repo: Path, md_cache: dict[str, str]) -> bool:
    span = (row.get("evidence_span") or row.get("supporting_sentence") or "").strip()
    if len(span) < 20:
        return False
    keys: list[str] = []
    art = (row.get("source_artifact_path") or "").strip()
    if art:
        keys.append(f"art:{art}")
        if f"art:{art}" not in md_cache:
            p = Path(art)
            p = p if p.is_absolute() else repo / p
            try:
                md_cache[f"art:{art}"] = p.read_text(encoding="utf-8", errors="replace") if p.is_file() else ""
            except OSError:
                md_cache[f"art:{art}"] = ""
    pmid = _pmid_from_row(row, extract=True)
    if pmid:
        keys.append(f"pmid:{pmid}")
        if f"pmid:{pmid}" not in md_cache:
            p = repo / "output/literature_from_pdf" / f"{pmid}.md"
            try:
                md_cache[f"pmid:{pmid}"] = p.read_text(encoding="utf-8", errors="replace") if p.is_file() else ""
            except OSError:
                md_cache[f"pmid:{pmid}"] = ""

    needle = span[:80]
    needle_n = _norm_text(span[:60])
    for key in keys:
        text = md_cache.get(key) or ""
        if not text:
            continue
        if needle and needle in text:
            return True
        nk = "norm:" + key
        if nk not in md_cache:
            md_cache[nk] = _norm_text(text)
        if needle_n and needle_n in md_cache[nk]:
            return True
    return False


def build_ssot_index(ssot_rows: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    idx: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in ssot_rows:
        pmid = _pmid_from_row(r)
        key = _event_key(pmid, r.get("酶") or r.get("基因") or "", r.get("底物") or "", r.get("产物") or "")
        idx[key].append(r)
    return idx


def audit(
    extract_rows: list[dict[str, str]],
    ssot_rows: list[dict[str, str]],
    *,
    repo: Path,
    chem_rows: list[dict[str, str]] | None = None,
) -> tuple[dict, list[dict[str, str]]]:
    ssot_idx = build_ssot_index(ssot_rows)
    permanent_ids = {(r.get("记录ID") or "").strip() for r in ssot_rows if (r.get("记录ID") or "").strip()}
    md_cache: dict[str, str] = {}

    pmids: set[str] = set()
    papers: set[str] = set()
    candidate_keys: set[str] = set()
    key_to_evidence: dict[str, list[dict[str, str]]] = defaultdict(list)

    span_ok = 0
    span_checked = 0

    match_existing = 0
    new_candidate_events = 0
    duplicate_evidence_for_same_event = 0

    change_rows: list[dict[str, str]] = []

    for i, r in enumerate(extract_rows, start=1):
        pmid = _pmid_from_row(r, extract=True)
        enzyme = r.get("酶") or r.get("基因") or ""
        substrate = r.get("底物") or ""
        product = r.get("产物") or ""
        key = _event_key(pmid, enzyme, substrate, product)
        fp = _evidence_fingerprint(r)

        if pmid:
            pmids.add(pmid)
        lit = (r.get("文献ID") or "").strip()
        if lit:
            papers.add(lit)
        elif pmid:
            papers.add(f"PMID:{pmid}")

        candidate_keys.add(key)
        key_to_evidence[key].append(r)

        # span relocation sample: check all but cap expensive file reads via short-circuit
        span_checked += 1
        if _span_relocatable(r, repo, md_cache):
            span_ok += 1

        hits = ssot_idx.get(key, [])
        if hits:
            match_existing += 1
            event_id = (hits[0].get("记录ID") or "").strip()
            action = "match_existing_event_add_evidence_candidate"
        else:
            # first time we see this key among extract → new event candidate
            # subsequent extract rows with same key → duplicate evidence for new event
            prior = [x for x in key_to_evidence[key][:-1]]
            if prior:
                duplicate_evidence_for_same_event += 1
                action = "new_event_duplicate_evidence"
                event_id = ""
            else:
                new_candidate_events += 1
                action = "new_event_candidate"
                event_id = ""

        change_rows.append(
            {
                "extract_row": str(i),
                "pmid": pmid,
                "event_key": key,
                "matched_event_id": event_id,
                "action": action,
                "evidence_fingerprint": fp,
                "enzyme": enzyme[:80],
                "substrate": substrate[:80],
                "product": product[:80],
                "evidence_type": r.get("evidence_type") or "",
                "source_file": r.get("source_file") or "",
                "permanent_id_policy": "reuse_记录ID_as_event_id" if event_id else "assign_on_promotion_only",
            }
        )

    # within-extract: evidence multiplicity per event key
    evidence_per_key = Counter(len(v) for v in key_to_evidence.values())
    multi_evidence_events = sum(1 for v in key_to_evidence.values() if len(v) > 1)

    # chem stats from optional enriched/mass file (matched by event key if possible)
    chem_stats = {
        "chem_input_rows": 0,
        "dual_smiles_ok": 0,
        "substrate_smiles_ok": 0,
        "product_smiles_ok": 0,
        "mass_check_pass": 0,
        "mass_check_fail": 0,
        "chem_consistency_pass": 0,
        "chem_consistency_review": 0,
        "chem_consistency_conflict": 0,
        "chem_consistency_fail": 0,
        "rc_label_complete": 0,
        "note": "chem stats require enriched/mass/classify candidate file; pending if absent",
    }
    if chem_rows:
        chem_stats["chem_input_rows"] = len(chem_rows)
        chem_stats["note"] = "from provided chem candidate file"
        for r in chem_rows:
            sub = (r.get("substrate_smiles") or "").strip()
            prod = (r.get("product_smiles") or "").strip()
            if sub:
                chem_stats["substrate_smiles_ok"] += 1
            if prod:
                chem_stats["product_smiles_ok"] += 1
            if sub and prod:
                chem_stats["dual_smiles_ok"] += 1
            mc = (r.get("mass_check") or "").strip().lower()
            if mc == "pass":
                chem_stats["mass_check_pass"] += 1
            elif mc:
                chem_stats["mass_check_fail"] += 1
            st = (r.get("chem_consistency_status") or "").strip().upper()
            if st == "PASS":
                chem_stats["chem_consistency_pass"] += 1
            elif st == "REVIEW":
                chem_stats["chem_consistency_review"] += 1
            elif st == "CONFLICT":
                chem_stats["chem_consistency_conflict"] += 1
            elif st == "FAIL":
                chem_stats["chem_consistency_fail"] += 1
            if (r.get("rc_label_complete") or "").upper() == "Y":
                chem_stats["rc_label_complete"] += 1

    # projected SSOT change (events, not evidence rows)
    matched_event_ids = {
        row["matched_event_id"] for row in change_rows if row["matched_event_id"]
    }
    unique_new_event_keys = {
        row["event_key"]
        for row in change_rows
        if row["action"] in ("new_event_candidate", "new_event_duplicate_evidence")
        and not row["matched_event_id"]
    }

    report = {
        "audit": "post_extract_merge_dryrun",
        "date": date.today().isoformat(),
        "principle": "1 evidence != 1 catalytic event",
        "permanent_event_id": {
            "source_field": "记录ID",
            "policy": "Existing SSOT 记录ID are permanent event_ids; new IDs assigned only at promotion; never renumber on re-export.",
            "existing_permanent_ids": len(permanent_ids),
        },
        "input_audit": {
            "extract_rows": len(extract_rows),
            "unique_pmids": len(pmids),
            "unique_papers": len(papers),
            "unique_cyp_substrate_product_candidates": len(candidate_keys),
            "events_with_multiple_evidence_rows": multi_evidence_events,
            "evidence_per_event_distribution": {
                str(k): v for k, v in sorted(evidence_per_key.items())
            },
            "evidence_span_relocatable": span_ok,
            "evidence_span_checked": span_checked,
            "evidence_span_relocatable_rate": round(span_ok / span_checked, 4) if span_checked else 0.0,
        },
        "event_matching": {
            "extract_rows_matching_existing_event": match_existing,
            "new_event_candidates_unique": len(unique_new_event_keys),
            "extract_rows_that_are_duplicate_evidence_for_new_event": duplicate_evidence_for_same_event,
            "distinct_existing_events_hit": len(matched_event_ids),
            "note": "Matching key = PMID|enzyme|substrate|product (normalized). Same key → same event_id; multiple extract rows → multiple evidence.",
        },
        "chemical_standardization": chem_stats,
        "projected_ssot_delta": {
            "ssot_rows_current": len(ssot_rows),
            "ssot_events_current_approx": len(ssot_idx),
            "events_updated_with_new_evidence_candidates": len(matched_event_ids),
            "new_events_if_promoted": len(unique_new_event_keys),
            "ssot_rows_if_naive_append_extract": len(ssot_rows) + len(extract_rows),
            "ssot_rows_if_event_dedup_promotion": len(ssot_rows) + len(unique_new_event_keys),
            "evidence_only_additions_approx": match_existing + duplicate_evidence_for_same_event,
            "warning": "DO NOT naive-append 16518 rows into SSOT. Promote unique events only; attach evidence separately.",
        },
        "promotion_gate": {
            "ssot_overwrite": False,
            "status": "dry_run_only",
            "next_step": "Review change_candidates.tsv + report; then run promote with explicit --promote flag.",
        },
    }
    return report, change_rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Post-extract merge audit (dry-run, no SSOT write)")
    ap.add_argument("--extract", type=Path, default=ROOT / "output/reactions_from_downloaded_pdfs.csv")
    ap.add_argument("--ssot", type=Path, default=ROOT / "output/provenance/PCYPCatDB_provenance_v3.csv")
    ap.add_argument("--chem-candidate", type=Path, default=None, help="Optional enriched/mass/classify CSV")
    ap.add_argument("--out-dir", type=Path, default=ROOT / "output/post_extract_dryrun")
    args = ap.parse_args()

    extract_rows = _load_csv(args.extract)
    ssot_rows = _load_csv(args.ssot)
    chem_rows = _load_csv(args.chem_candidate) if args.chem_candidate and args.chem_candidate.exists() else None

    report, change_rows = audit(extract_rows, ssot_rows, repo=ROOT, chem_rows=chem_rows)

    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    report_path = out / "merge_audit_report.json"
    changes_path = out / "change_candidates.tsv"
    summary_path = out / "merge_audit_summary.md"

    report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    fields = list(change_rows[0].keys()) if change_rows else [
        "extract_row", "pmid", "event_key", "matched_event_id", "action"
    ]
    with changes_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(change_rows)

    ia = report["input_audit"]
    em = report["event_matching"]
    pd_ = report["projected_ssot_delta"]
    summary = f"""# Post-Extract Merge Audit (Dry-Run)

Date: {report['date']}

**SSOT was NOT modified.**

## Principle

`1 evidence ≠ 1 catalytic event`

Permanent `event_id` = existing SSOT `记录ID`. New IDs only at promotion.

## Input

| Metric | Count |
|--------|------:|
| Extract rows | {ia['extract_rows']} |
| Unique PMIDs | {ia['unique_pmids']} |
| Unique papers | {ia['unique_papers']} |
| Unique CYP–substrate–product candidates | {ia['unique_cyp_substrate_product_candidates']} |
| Events with multiple evidence rows | {ia['events_with_multiple_evidence_rows']} |
| Evidence span relocatable | {ia['evidence_span_relocatable']} / {ia['evidence_span_checked']} ({ia['evidence_span_relocatable_rate']:.1%}) |

## Event matching

| Metric | Count |
|--------|------:|
| Extract rows matching existing event | {em['extract_rows_matching_existing_event']} |
| Distinct existing events hit | {em['distinct_existing_events_hit']} |
| New unique event candidates | {em['new_event_candidates_unique']} |
| Duplicate evidence for new events | {em['extract_rows_that_are_duplicate_evidence_for_new_event']} |

## Projected SSOT delta (if promoted correctly)

| Metric | Count |
|--------|------:|
| SSOT rows now | {pd_['ssot_rows_current']} |
| New events if promoted | {pd_['new_events_if_promoted']} |
| Events updated with extra evidence | {pd_['events_updated_with_new_evidence_candidates']} |
| Naive append (WRONG) | {pd_['ssot_rows_if_naive_append_extract']} |
| Event-dedup promotion (CORRECT) | {pd_['ssot_rows_if_event_dedup_promotion']} |

## Outputs

- `{report_path}`
- `{changes_path}`
"""
    summary_path.write_text(summary, encoding="utf-8")

    print(summary)
    print(f"Report → {report_path}")


if __name__ == "__main__":
    main()
