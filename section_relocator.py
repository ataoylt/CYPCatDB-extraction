"""
Section relocator — infer primary section for records that already have evidence_span.

Targets Queue A: Gold records with resolved span but section_name = Unknown / Introduction / Discussion.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from span_resolver import (
    DocumentIndex,
    get_document_index,
    normalize_section_name,
    resolve_md_path,
    validate_span_slice,
    _detect_section_at_offset,
    _infer_section_from_paragraph,
    _RESULTS_KEYWORDS,
    _METHODS_KEYWORDS,
)

PRIMARY_SECTIONS = frozenset(
    {"Results", "Materials and Methods", "Abstract", "Data Availability"}
)
BAD_SECTIONS = frozenset({"Unknown", "Introduction", "Discussion"})

_GLUED_SECTION_RE = re.compile(
    r"(?i)\b(abstract|introduction|results(?:\s+and\s+discussion)?|discussion|"
    r"materials\s+and\s+methods|methods|experimental\s+procedures|data\s+availability)\b"
)


def _section_from_document_scan(doc: DocumentIndex, offset: int) -> str:
    """
    Infer section from glued PDF-OCR headers anywhere in the document
    (e.g. 'RESULTS Thehighertheabsolutevalue...' without line breaks).
    """
    current = "Unknown"
    for match in _GLUED_SECTION_RE.finditer(doc.text):
        if match.start() > offset:
            break
        current = normalize_section_name(match.group(1))
    return current


_EXTENDED_HEADER_RE = re.compile(
    r"(?i)^(?:#+\s*)?"
    r"(abstract|introduction|results(?:\s+and\s+discussion)?|discussion|"
    r"materials\s+and\s+methods|methods|experimental(?:\s+procedures)?|"
    r"biochemical\s+characterization|enzyme\s+assay|data\s+availability)\b"
)


@dataclass
class SectionRelocateResult:
    record_id: str
    old_section: str
    new_section: str
    method: str
    changed: bool
    gate_would_pass: bool
    reason: str = ""


def _section_from_extended_headers(text: str, offset: int) -> str:
    head = text[: max(0, offset)]
    current = "Unknown"
    for line in head.splitlines():
        stripped = line.strip()
        m = _EXTENDED_HEADER_RE.match(stripped)
        if m:
            raw = m.group(1)
            if re.search(r"(?i)biochemical|enzyme\s+assay", raw):
                current = "Results"
            elif re.search(r"(?i)experimental", raw):
                current = "Materials and Methods"
            else:
                current = normalize_section_name(raw)
    return current


def _paragraph_at_offset(doc: DocumentIndex, offset: int):
    for para in doc.paragraphs:
        if para.start <= offset < para.end:
            return para
    return None


def _backward_primary_section(doc: DocumentIndex, offset: int) -> str:
    """Walk backward to the nearest paragraph with a known primary section."""
    hit_idx = None
    for i, para in enumerate(doc.paragraphs):
        if para.start <= offset < para.end:
            hit_idx = i
            break
    if hit_idx is None:
        return "Unknown"

    for i in range(hit_idx, -1, -1):
        para = doc.paragraphs[i]
        sec = normalize_section_name(para.section_name)
        if sec in PRIMARY_SECTIONS:
            return sec
        inferred = _infer_section_from_paragraph(para.text, fallback="Unknown")
        if inferred in PRIMARY_SECTIONS:
            return inferred

    return _section_from_extended_headers(doc.text, offset) or _detect_section_at_offset(
        doc.text, offset
    )


def _keyword_section(paragraph_text: str) -> str:
    if _RESULTS_KEYWORDS.search(paragraph_text):
        return "Results"
    if _METHODS_KEYWORDS.search(paragraph_text):
        return "Materials and Methods"
    return "Unknown"


def relocate_section_for_row(
    row: dict[str, Any],
    *,
    repo_root: Path,
    doc: DocumentIndex | None = None,
) -> SectionRelocateResult:
    """
    Infer section_name from existing evidence_span + start/end offsets.
    Does not modify span text or offsets.
    """
    rid = (row.get("记录ID") or row.get("record_id") or "").strip()
    old = normalize_section_name(str(row.get("section_name") or row.get("text_section") or ""))

    start_raw = row.get("evidence_start")
    end_raw = row.get("evidence_end")
    span = (row.get("evidence_span") or "").strip()

    if not span or start_raw in (None, "") or end_raw in (None, ""):
        return SectionRelocateResult(
            record_id=rid,
            old_section=old,
            new_section=old,
            method="skip_no_span",
            changed=False,
            gate_would_pass=False,
            reason="missing_span_or_offsets",
        )

    try:
        start = int(start_raw)
        end = int(end_raw)
    except (TypeError, ValueError):
        return SectionRelocateResult(
            record_id=rid,
            old_section=old,
            new_section=old,
            method="skip_bad_offsets",
            changed=False,
            gate_would_pass=False,
            reason="invalid_offsets",
        )

    if old not in BAD_SECTIONS:
        return SectionRelocateResult(
            record_id=rid,
            old_section=old,
            new_section=old,
            method="skip_already_primary",
            changed=False,
            gate_would_pass=old in PRIMARY_SECTIONS,
            reason="section_ok",
        )

    source_file = str(row.get("source_file") or "").strip()
    pmid = str(row.get("PubMed_ID") or row.get("pubmed_id") or "").strip()
    if doc is None:
        md_path = resolve_md_path(repo_root, source_file, pmid)
        if md_path is None or not md_path.is_file():
            return SectionRelocateResult(
                record_id=rid,
                old_section=old,
                new_section=old,
                method="skip_no_md",
                changed=False,
                gate_would_pass=False,
                reason="missing_md",
            )
        doc = get_document_index(md_path)

    if not validate_span_slice({**row, "source_artifact_path": str(doc.path)}):
        # try locate span text in doc
        pos = doc.text.find(span)
        if pos >= 0:
            start, end = pos, pos + len(span)
        else:
            return SectionRelocateResult(
                record_id=rid,
                old_section=old,
                new_section=old,
                method="skip_slice_mismatch",
                changed=False,
                gate_would_pass=False,
                reason="span_slice_mismatch",
            )

    new_section = "Unknown"
    method = "unresolved"

    para = _paragraph_at_offset(doc, start)
    if para is not None:
        para_sec = normalize_section_name(para.section_name)
        if para_sec in PRIMARY_SECTIONS:
            new_section, method = para_sec, "paragraph_section"
        else:
            kw = _keyword_section(para.text)
            if kw in PRIMARY_SECTIONS:
                new_section, method = kw, "paragraph_keywords"
            else:
                inferred = _infer_section_from_paragraph(para.text, fallback=para_sec)
                if inferred in PRIMARY_SECTIONS:
                    new_section, method = inferred, "paragraph_infer"

    if new_section in BAD_SECTIONS:
        back = _backward_primary_section(doc, start)
        if back in PRIMARY_SECTIONS:
            new_section, method = back, "backward_scan"

    if new_section in BAD_SECTIONS:
        scanned = _section_from_document_scan(doc, start)
        if scanned in PRIMARY_SECTIONS:
            new_section, method = scanned, "document_scan"
        elif scanned == "Introduction":
            span_text = span
            if para is not None:
                span_text = f"{span_text} {para.text}"
            if _RESULTS_KEYWORDS.search(span_text):
                new_section, method = "Results", "intro_results_keywords"

    if new_section in BAD_SECTIONS:
        ext = _section_from_extended_headers(doc.text, start)
        if ext in PRIMARY_SECTIONS:
            new_section, method = ext, "extended_headers"

    if new_section in BAD_SECTIONS:
        det = _detect_section_at_offset(doc.text, start)
        if det in PRIMARY_SECTIONS:
            new_section, method = det, "offset_detect"

    ev = (row.get("evidence_type") or "").strip()
    gate_ok = new_section in PRIMARY_SECTIONS
    if ev in ("In vitro", "In vivo") and new_section in ("Introduction", "Discussion", "Unknown"):
        gate_ok = False

    changed = new_section != old and new_section in PRIMARY_SECTIONS
    return SectionRelocateResult(
        record_id=rid,
        old_section=old,
        new_section=new_section,
        method=method,
        changed=changed,
        gate_would_pass=gate_ok,
        reason="ok" if changed else f"still_{new_section}",
    )


def pmid_singleton_section_map(
    rows: list[dict[str, Any]],
    *,
    repo_root: Path,
) -> dict[str, str]:
    """
    If a PMID's MD has exactly one primary section block, map all Unknown spans to it.
    Returns {pmid: section_name}.
    """
    from collections import defaultdict

    by_pmid: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        pmid = str(row.get("PubMed_ID") or "").strip()
        if pmid:
            by_pmid[pmid].append(row)

    mapping: dict[str, str] = {}
    for pmid, group in by_pmid.items():
        md_path = resolve_md_path(repo_root, group[0].get("source_file") or "", pmid)
        if md_path is None:
            continue
        doc = get_document_index(md_path)
        sections = {
            normalize_section_name(p.section_name)
            for p in doc.paragraphs
            if normalize_section_name(p.section_name) in PRIMARY_SECTIONS
        }
        if len(sections) == 1:
            mapping[pmid] = next(iter(sections))
    return mapping


def apply_pmid_singleton_rule(
    row: dict[str, Any],
    pmid_map: dict[str, str],
) -> SectionRelocateResult | None:
    rid = (row.get("记录ID") or "").strip()
    old = normalize_section_name(str(row.get("section_name") or ""))
    if old not in BAD_SECTIONS:
        return None
    pmid = str(row.get("PubMed_ID") or "").strip()
    new = pmid_map.get(pmid)
    if not new:
        return None
    return SectionRelocateResult(
        record_id=rid,
        old_section=old,
        new_section=new,
        method="pmid_singleton_section",
        changed=True,
        gate_would_pass=True,
        reason="single_primary_section_in_pmid",
    )
