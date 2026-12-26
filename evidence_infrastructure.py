"""
PCYPCatDB Evidence Infrastructure — versions, status machine, scoring, span hashing.

Single source of truth for evidence-layer constants used by span_resolver, DB, and exports.
"""

from __future__ import annotations

import hashlib
import json
from typing import Any

DATASET_VERSION = "v3.0"
PROVENANCE_VERSION = "1.0"

EVIDENCE_STATUS_VALUES = (
    # Evidence Audit v2.1 canonical statuses.
    "verified_span",
    "retrieved_span",
    "pathway_inferred",
    "no_direct_evidence",
    "unresolved",
    # Legacy extraction-lifecycle statuses retained for compatibility.
    "pending",
    "auto_resolved",
    "human_curated",
    "rejected",
    "missing_source",
    "conflict",
)

# Curator-facing lifecycle — distinct from evidence_status (span resolution machine).
PROVENANCE_STATUS_VALUES = (
    "verified",  # Gold gate pass
    "span_pending",  # recoverable; manual / targeted curation only
    "source_mismatch",  # PMID/reaction mismatch — do not run LLM span recovery
    "review_pending_primary",  # review summary — rebind to primary literature
    "quote_rejected",  # LLM quote failed local verifier
    "pdf_missing",
    "curator_hold",
)

PROVENANCE_FAILURE_REASON_VALUES = (
    "ok",
    "span_unresolved",
    "source_mismatch",
    "expression_regulation_only",
    "review_without_quote",
    "quote_not_in_fulltext",
    "pdf_missing",
    "ocr_failure",
    "entity_not_found",
    "ambiguous_span",
    "section_not_primary",
    "span_slice_mismatch",
)

PUBLICATION_STATUS_VALUES = (
    "candidate",
    "validated",
    "publication_ready",
    "excluded",
)

# Legacy master CSV filenames — blocked from production ingest unless ALLOW_LEGACY_PROVENANCE=1
LEGACY_MASTER_CSV_NAMES = frozenset(
    {
        "PlantCYP_服务器与周六合并主表.csv",
        "reactions_mass_validated.csv",
        "reactions_gold_standard.csv",
        "reactions_enriched_latest.csv",
    }
)

CANONICAL_PROVENANCE_REL = "output/provenance/PCYPCatDB_provenance_v3.csv"
CANONICAL_MANIFEST_REL = "output/provenance/manifest.json"

INFRASTRUCTURE_COLS = (
    "original_evidence_type",
    "curated_evidence_type",
    "evidence_status_detail",
    "evidence_status",
    "retrieved_span",
    "span_confidence",
    "gold_evidence_class",
    "ml_benchmark_eligible",
    "evidence_span_hash",
    "evidence_score",
    "evidence_claim",
    "quote_hint",
    "supporting_sentence",
    "extraction_confidence",
    "entity_aliases",
    "publication_status",
    "cohort_id",
    "evidence_attribution",
    "provenance_status",
    "provenance_failure_reason",
    "dataset_version",
    "provenance_version",
)

SECTION_SCORE = {
    "Results": 1.0,
    "Materials and Methods": 0.85,
    "Abstract": 0.7,
    "Data Availability": 0.5,
    "Introduction": 0.35,
    "Discussion": 0.35,
    "Unknown": 0.2,
}

SPAN_METHOD_SCORE = {
    "exact": 1.0,
    "llm_quote": 0.95,
    "human_curated": 1.0,
    "fuzzy": 0.75,
    "api_inference": 0.4,
    "unresolved": 0.0,
}

EVIDENCE_TYPE_EXPERIMENTAL_SCORE = {
    "In vitro": 1.0,
    "In vivo": 0.9,
    "Pathway_inference": 0.45,
    "Review_summary": 0.35,
    "Homology_prediction": 0.3,
    "Unknown": 0.2,
}


def span_hash(evidence_span: str) -> str:
    """Stable identity for verbatim evidence text (independent of PDF offset drift)."""
    text = (evidence_span or "").strip()
    if not text:
        return ""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def infer_evidence_status(
    *,
    span_match_method: str,
    evidence_span: str,
    has_source_artifact: bool,
    explicit_status: str = "",
    conflict: bool = False,
) -> str:
    if explicit_status in EVIDENCE_STATUS_VALUES:
        return explicit_status
    if conflict:
        return "conflict"
    if not has_source_artifact:
        return "missing_source"
    method = (span_match_method or "unresolved").strip()
    if method == "human_curated" and evidence_span:
        return "human_curated"
    if method in ("exact", "llm_quote", "fuzzy") and evidence_span:
        return "auto_resolved"
    if method == "unresolved" or not evidence_span:
        return "pending"
    return "pending"


def entity_match_score(row: dict[str, Any]) -> float:
    """0–1 score from alias-aware resolution metadata on the row."""
    raw = row.get("entity_match_score")
    if raw not in (None, ""):
        try:
            return max(0.0, min(1.0, float(raw)))
        except (TypeError, ValueError):
            pass
    method = (row.get("span_match_method") or "").strip()
    if method in ("exact", "human_curated", "llm_quote"):
        return 1.0
    if method == "fuzzy":
        return 0.72
    return 0.0


def compute_evidence_score(row: dict[str, Any]) -> float:
    """
    Continuous evidence quality score in [0, 1].

    Score = 0.3*section + 0.3*span + 0.2*experimental + 0.2*entity_match
    """
    section = SECTION_SCORE.get((row.get("section_name") or "Unknown").strip(), 0.2)
    span = SPAN_METHOD_SCORE.get((row.get("span_match_method") or "unresolved").strip(), 0.0)
    ev = (row.get("evidence_type") or row.get("证据") or "Unknown").strip()
    experimental = EVIDENCE_TYPE_EXPERIMENTAL_SCORE.get(ev, 0.2)
    entity = entity_match_score(row)
    score = 0.3 * section + 0.3 * span + 0.2 * experimental + 0.2 * entity
    return round(max(0.0, min(1.0, score)), 4)


def infer_publication_status(row: dict[str, Any]) -> str:
    explicit = (row.get("publication_status") or "").strip()
    if explicit in PUBLICATION_STATUS_VALUES:
        return explicit

    tier = (row.get("gold_tier") or row.get("data_tier") or "").strip().lower()
    mass = (row.get("mass_check") or "").strip().lower()
    status = (row.get("evidence_status") or "").strip()
    ev_score = row.get("evidence_score")
    try:
        score = float(ev_score) if ev_score not in (None, "") else compute_evidence_score(row)
    except (TypeError, ValueError):
        score = compute_evidence_score(row)

    if tier == "quarantine" or status == "rejected":
        return "excluded"
    if (
        tier == "gold"
        and mass == "pass"
        and status in ("verified_span", "auto_resolved", "human_curated")
        and score >= 0.75
    ):
        return "publication_ready"
    if status in ("verified_span", "auto_resolved", "human_curated") and score >= 0.6:
        return "validated"
    return "candidate"


def infer_provenance_fields(
    row: dict[str, Any],
    *,
    gate_ok: bool | None = None,
    gate_reason: str = "",
) -> tuple[str, str]:
    """
    Infer provenance_status + provenance_failure_reason.

    Explicit row values win. gate_ok/gate_reason from gold_span_gate when provided.
    """
    explicit_status = (row.get("provenance_status") or "").strip()
    explicit_reason = (row.get("provenance_failure_reason") or "").strip()
    if explicit_status in PROVENANCE_STATUS_VALUES and explicit_reason in PROVENANCE_FAILURE_REASON_VALUES:
        return explicit_status, explicit_reason

    if gate_ok is None:
        try:
            from span_resolver import gold_span_gate

            gate_ok, gate_reason = gold_span_gate(row)
        except Exception:
            gate_ok, gate_reason = False, ""

    if gate_ok:
        return "verified", "ok"

    reason = (gate_reason or "").strip()
    if reason == "span_unresolved" or reason.startswith("evidence_status:pending"):
        return "span_pending", "span_unresolved"
    if reason.startswith("evidence_status:rejected"):
        return "quote_rejected", "quote_not_in_fulltext"
    if reason.startswith("evidence_status:missing_source"):
        return "pdf_missing", "pdf_missing"
    if reason == "span_slice_mismatch":
        return "curator_hold", "span_slice_mismatch"
    if reason.startswith("section_not_primary"):
        return "curator_hold", "section_not_primary"
    if explicit_status in PROVENANCE_STATUS_VALUES:
        return explicit_status, explicit_reason or "ambiguous_span"
    return "span_pending", explicit_reason or reason or "span_unresolved"


def attach_infrastructure_fields(row: dict[str, Any]) -> dict[str, Any]:
    """Populate evidence infrastructure columns on a pipeline row (mutates in place)."""
    span = (row.get("evidence_span") or "").strip()
    row["evidence_span_hash"] = span_hash(span)
    row["entity_match_score"] = str(entity_match_score(row))

    has_artifact = bool((row.get("source_artifact_path") or "").strip()) or bool(
        (row.get("source_file") or "").strip()
    )
    row["evidence_status"] = infer_evidence_status(
        span_match_method=str(row.get("span_match_method") or ""),
        evidence_span=span,
        has_source_artifact=has_artifact,
        explicit_status=str(row.get("evidence_status") or ""),
        conflict=str(row.get("evidence_status") or "") == "conflict",
    )
    row["evidence_score"] = str(compute_evidence_score(row))
    row["publication_status"] = infer_publication_status(row)
    if not (row.get("provenance_status") or "").strip() or not (row.get("provenance_failure_reason") or "").strip():
        status, failure = infer_provenance_fields(row)
        row.setdefault("provenance_status", status)
        row.setdefault("provenance_failure_reason", failure)
    row["dataset_version"] = row.get("dataset_version") or DATASET_VERSION
    row["provenance_version"] = row.get("provenance_version") or PROVENANCE_VERSION
    return row


def empty_infrastructure_fields() -> dict[str, str]:
    return {k: "" for k in INFRASTRUCTURE_COLS}
