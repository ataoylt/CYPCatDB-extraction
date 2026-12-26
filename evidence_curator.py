"""
Curator edits on provenance SSOT with immutable audit trail.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from evidence_infrastructure import attach_infrastructure_fields, span_hash
from span_resolver import normalize_section_name


def _row_key(row: dict[str, str]) -> str:
    return "|".join(
        [
            (row.get("记录ID") or "").strip(),
            (row.get("酶") or row.get("enzyme") or "").strip(),
            (row.get("底物") or row.get("substrate") or "").strip(),
            (row.get("产物") or row.get("product") or "").strip(),
        ]
    )


def load_ssot_rows(csv_path: Path) -> list[dict[str, str]]:
    with csv_path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save_ssot_rows(csv_path: Path, rows: list[dict[str, str]]) -> None:
    if not rows:
        return
    fieldnames: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for k in row.keys():
            if k not in seen:
                seen.add(k)
                fieldnames.append(k)
    with csv_path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def find_ssot_row(
    rows: list[dict[str, str]],
    *,
    record_id: str = "",
    enzyme: str = "",
    substrate: str = "",
    product: str = "",
) -> tuple[int, dict[str, str]] | None:
    rid = record_id.strip()
    if rid:
        for i, row in enumerate(rows):
            if (row.get("记录ID") or "").strip() == rid:
                return i, row
    enz = enzyme.strip()
    sub = substrate.strip()
    prod = product.strip()
    for i, row in enumerate(rows):
        if (
            (row.get("酶") or "").strip() == enz
            and (row.get("底物") or "").strip() == sub
            and (row.get("产物") or "").strip() == prod
        ):
            return i, row
    return None


def apply_human_curated_span(
    row: dict[str, Any],
    *,
    evidence_span: str,
    evidence_start: int | None = None,
    evidence_end: int | None = None,
    section_name: str = "",
    source_artifact_path: str = "",
    operator: str = "curator",
    reason: str = "",
) -> dict[str, Any]:
    """Apply human-curated evidence span to a pipeline row."""
    span = evidence_span.strip()
    if not span:
        raise ValueError("evidence_span is required for human curation")

    if evidence_start is not None and evidence_end is not None and source_artifact_path:
        path = Path(source_artifact_path)
        if path.is_file():
            text = path.read_text(encoding="utf-8")
            if text[evidence_start:evidence_end] != span:
                raise ValueError("evidence_span does not match md[start:end] slice")

    row["evidence_span"] = span
    row["evidence_start"] = "" if evidence_start is None else str(evidence_start)
    row["evidence_end"] = "" if evidence_end is None else str(evidence_end)
    if section_name:
        row["section_name"] = normalize_section_name(section_name)
        row["text_section"] = row["section_name"]
    if source_artifact_path:
        row["source_artifact_path"] = source_artifact_path
    row["span_match_method"] = "human_curated"
    row["evidence_status"] = "human_curated"
    row["supporting_sentence"] = span
    row["evidence_span_hash"] = span_hash(span)
    row["curator_note"] = ";".join(
        x for x in [(row.get("curator_note") or "").strip(), f"curator:{operator}", reason] if x
    )[:500]
    attach_infrastructure_fields(row)
    row["publication_status"] = "publication_ready" if float(row.get("evidence_score") or 0) >= 0.75 else "validated"
    return row


def write_audit_log_db(
    *,
    old_row: dict[str, Any],
    new_row: dict[str, Any],
    operator: str,
    reason: str,
    event_id: str = "",
) -> int | None:
    """Persist EvidenceAuditLog when Django v2 DB is available."""
    try:
        from core.models_schema_v2 import CatalyticEventRecord, EvidenceAuditLog, EvidenceRecord
    except ImportError:
        return None

    evidence = None
    if event_id:
        try:
            event = CatalyticEventRecord.objects.select_related("evidence").get(event_id=event_id)
            evidence = event.evidence
        except CatalyticEventRecord.DoesNotExist:
            evidence = None

    if evidence is None:
        # Best-effort match by span hash / text on Gold tier
        old_hash = (old_row.get("evidence_span_hash") or span_hash(old_row.get("evidence_span") or "")).strip()
        qs = EvidenceRecord.objects.filter(evidence_tier="Gold")
        if old_hash:
            hit = qs.filter(evidence_span_hash=old_hash).first()
            if hit:
                evidence = hit
        if evidence is None:
            claim = (old_row.get("ai_notes") or "")[:200]
            if claim:
                evidence = qs.filter(evidence_text__icontains=claim[:80]).first()

    if evidence is None:
        return None

    event_obj = None
    if event_id:
        event_obj = CatalyticEventRecord.objects.filter(event_id=event_id).first()

    log = EvidenceAuditLog.objects.create(
        evidence=evidence,
        event=event_obj,
        old_span=(old_row.get("evidence_span") or "")[:8000],
        new_span=(new_row.get("evidence_span") or "")[:8000],
        old_span_hash=(old_row.get("evidence_span_hash") or span_hash(old_row.get("evidence_span") or ""))[:64],
        new_span_hash=(new_row.get("evidence_span_hash") or "")[:64],
        old_status=(old_row.get("evidence_status") or "")[:24],
        new_status=(new_row.get("evidence_status") or "human_curated")[:24],
        operator=operator[:64],
        reason=reason,
    )

    evidence.evidence_span = (new_row.get("evidence_span") or "")[:8000]
    if new_row.get("evidence_start") not in (None, ""):
        evidence.evidence_start = int(new_row["evidence_start"])
    if new_row.get("evidence_end") not in (None, ""):
        evidence.evidence_end = int(new_row["evidence_end"])
    evidence.evidence_span_hash = (new_row.get("evidence_span_hash") or "")[:64]
    evidence.evidence_status = EvidenceRecord.EvidenceStatus.HUMAN_CURATED
    evidence.span_match_method = EvidenceRecord.SpanMatchMethod.HUMAN
    evidence.section_name = (new_row.get("section_name") or evidence.section_name)[:32]
    evidence.publication_status = (new_row.get("publication_status") or "validated")[:24]
    if new_row.get("evidence_score") not in (None, ""):
        from decimal import Decimal

        evidence.evidence_score = Decimal(str(new_row["evidence_score"]))
    evidence.curator_note = (new_row.get("curator_note") or evidence.curator_note)[:4000]
    evidence.save()
    return int(log.audit_id)


def apply_curator_edit(
    csv_path: Path,
    *,
    record_id: str = "",
    enzyme: str = "",
    substrate: str = "",
    product: str = "",
    evidence_span: str,
    evidence_start: int | None = None,
    evidence_end: int | None = None,
    section_name: str = "",
    source_artifact_path: str = "",
    operator: str = "curator",
    reason: str = "",
    event_id: str = "",
    republish: bool = True,
    repo_root: Path | None = None,
) -> dict[str, Any]:
    rows = load_ssot_rows(csv_path)
    found = find_ssot_row(rows, record_id=record_id, enzyme=enzyme, substrate=substrate, product=product)
    if found is None:
        raise LookupError(f"No SSOT row for record_id={record_id!r} enzyme={enzyme!r}")
    idx, row = found
    old_snapshot = dict(row)

    new_row = apply_human_curated_span(
        dict(row),
        evidence_span=evidence_span,
        evidence_start=evidence_start,
        evidence_end=evidence_end,
        section_name=section_name,
        source_artifact_path=source_artifact_path or (row.get("source_artifact_path") or ""),
        operator=operator,
        reason=reason,
    )
    rows[idx] = new_row
    save_ssot_rows(csv_path, rows)

    audit_id = write_audit_log_db(
        old_row=old_snapshot,
        new_row=new_row,
        operator=operator,
        reason=reason,
        event_id=event_id,
    )

    manifest_path = None
    if republish and repo_root is not None:
        from provenance_ssot import publish_provenance_csv

        dest, manifest_path = publish_provenance_csv(csv_path, repo_root, inject_version_columns=False)

    return {
        "record_id": new_row.get("记录ID"),
        "evidence_status": new_row.get("evidence_status"),
        "evidence_span_hash": new_row.get("evidence_span_hash"),
        "audit_id": audit_id,
        "manifest": str(manifest_path) if manifest_path else None,
    }
