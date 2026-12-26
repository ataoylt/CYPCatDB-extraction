#!/usr/bin/env python3
"""
Regenerate literature_from_pdf/*.md from PDFs (improved OCR section breaks),
re-attach evidence spans for affected SSOT rows, and run section relocator.

Typical use after improving literature_text._pages_to_llm_body:

  python scripts/regenerate_md_and_relocate.py --queue output/provenance/queues/queue_a_section_fix.csv --apply
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path


def _pmid_from_row(row: dict[str, str]) -> str:
    pmid = (row.get("PubMed_ID") or "").strip()
    if pmid:
        return pmid
    sf = (row.get("source_file") or "").strip()
    if sf:
        return Path(sf).stem.replace(".pdf", "")
    return ""


def main() -> None:
    parser = argparse.ArgumentParser(description="Regenerate PDF→MD and re-run section relocator")
    parser.add_argument("--csv", type=Path, default=None, help="SSOT CSV")
    parser.add_argument("--queue", type=Path, default=None, help="Queue CSV (default: queue_a_section_fix)")
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--apply", action="store_true", help="Write SSOT after span+section refresh")
    parser.add_argument("--skip-md", action="store_true", help="Skip PDF→MD regen (only re-attach + relocate)")
    parser.add_argument("--json-out", type=Path, default=None)
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from evidence_infrastructure import attach_infrastructure_fields
    from literature_text import pdf_to_markdown
    from provenance_ssot import republish_ssot, resolve_production_csv
    from section_relocator import relocate_section_for_row
    from span_resolver import attach_evidence_span, clear_document_index_cache, gold_span_gate

    ssot_path = resolve_production_csv(repo, args.csv)
    with ssot_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
        fieldnames = list(rows[0].keys()) if rows else []
    by_id = {r.get("记录ID", ""): r for r in rows}

    queue_path = args.queue or (repo / "output" / "provenance" / "queues" / "queue_a_section_fix.csv")
    with queue_path.open(encoding="utf-8-sig", newline="") as f:
        queue = list(csv.DictReader(f))

    target_ids = {(r.get("记录ID") or "").strip() for r in queue}
    pmids = sorted({_pmid_from_row(r) for r in queue if _pmid_from_row(r)})

    pdf_dir = repo / "output" / "pdfs"
    md_dir = repo / "output" / "literature_from_pdf"
    md_regen: list[dict[str, str]] = []
    md_errors: list[dict[str, str]] = []

    if not args.skip_md:
        for pmid in pmids:
            pdf_path = pdf_dir / f"{pmid}.pdf"
            md_path = md_dir / f"{pmid}.md"
            if not pdf_path.is_file():
                md_errors.append({"pmid": pmid, "error": "missing_pdf"})
                continue
            try:
                pdf_to_markdown(pdf_path, md_path, repo_root=repo)
                md_regen.append({"pmid": pmid, "md": str(md_path)})
            except Exception as exc:
                md_errors.append({"pmid": pmid, "error": str(exc)[:200]})

    clear_document_index_cache()

    gold_before = sum(
        1
        for r in rows
        if (r.get("gold_tier") or r.get("data_tier") or "").strip().lower() == "gold"
        and gold_span_gate(r)[0]
    )

    changed_ids: set[str] = set()
    relocate_stats = Counter()
    for qrow in queue:
        rid = (qrow.get("记录ID") or "").strip()
        row = by_id.get(rid)
        if not row:
            continue
        original_section = row.get("section_name")
        attach_evidence_span(row, repo_root=repo)
        res = relocate_section_for_row(row, repo_root=repo)
        if res.changed:
            row["section_name"] = res.new_section
            row["text_section"] = res.new_section
            relocate_stats[res.method] += 1
        attach_infrastructure_fields(row)
        if (
            row.get("section_name") != original_section
            or row.get("evidence_span") != qrow.get("evidence_span")
            or gold_span_gate(row)[0] != gold_span_gate(qrow)[0]
        ):
            changed_ids.add(rid)

    gold_after = sum(
        1
        for r in rows
        if (r.get("gold_tier") or r.get("data_tier") or "").strip().lower() == "gold"
        and gold_span_gate(r)[0]
    )

    report = {
        "queue": str(queue_path),
        "target_rows": len(target_ids),
        "pmids": len(pmids),
        "md_regenerated": len(md_regen),
        "md_errors": md_errors,
        "relocate_methods": dict(relocate_stats),
        "changed_rows": len(changed_ids),
        "gold_gate_before": gold_before,
        "gold_gate_after": gold_after,
        "gold_gate_delta": gold_after - gold_before,
        "mode": "apply" if args.apply else "dry_run",
    }

    out = args.json_out or (repo / "output" / "provenance" / "regenerate_md_relocate.report.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"PMIDs: {len(pmids)} | MD regenerated: {len(md_regen)} | errors: {len(md_errors)}")
    print(f"Rows changed: {len(changed_ids)} | relocate: {dict(relocate_stats)}")
    print(f"Gold gate: {gold_before} → {gold_after} (+{gold_after - gold_before})")
    print(f"Report → {out}")

    if args.apply and changed_ids:
        dest, manifest, validation = republish_ssot(
            repo,
            rows,
            fieldnames,
            csv_path=ssot_path,
            changed_ids=changed_ids,
            validate=True,
            refresh_spans=False,
        )
        print(f"SSOT → {dest}")
        print(f"Manifest → {manifest}")
        print(f"Validation errors: {validation.get('error_count', 0)}")


if __name__ == "__main__":
    main()
