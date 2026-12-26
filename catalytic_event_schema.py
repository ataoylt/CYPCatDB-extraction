"""
Pydantic contracts for PCYPCatDB schema v2 pipeline I/O.
"""

from __future__ import annotations

from decimal import Decimal
from typing import Literal

from pydantic import BaseModel, Field, field_validator

EventStatus = Literal["curated", "mapped", "modeled", "candidate", "quarantine"]
EvidenceTier = Literal["Gold", "Silver", "Bronze"]
Directness = Literal["direct", "indirect"]
Esm2Status = Literal["pending", "computed", "failed"]
GraphStatus = Literal["pending", "computed", "failed"]


class CompoundDraft(BaseModel):
    display_name: str = ""
    canonical_smiles: str
    inchi_key: str = ""
    scaffold_class: str = "Unknown"
    exact_mass: Decimal | float


class ProteinDraft(BaseModel):
    cyp_name: str
    sequence: str = ""
    family: str = ""
    clan: str = ""
    organism: str = ""
    uniprot_id: str = ""
    genbank_id: str = ""


class ReactionCenterDraft(BaseModel):
    sub_atom_idx: list[int] = Field(default_factory=list)
    prod_atom_idx: list[int] = Field(default_factory=list)
    changed_bonds: list[dict] | None = None
    mapping_method: str = "pending"
    is_conflict: bool = False


class EvidenceDraft(BaseModel):
    evidence_tier: EvidenceTier = "Bronze"
    assay_type: str = "unknown"
    directness: Directness = "indirect"
    evidence_text: str = ""
    ai_inferred: bool = True
    curator_note: str = ""
    # v3 provenance
    evidence_span: str = ""
    evidence_start: int | None = None
    evidence_end: int | None = None
    section_name: str = "Unknown"
    paragraph_id: int | None = None
    sentence_id: int | None = None
    source_sha256: str = ""
    source_artifact_path: str = ""
    span_match_method: str = "unresolved"
    segmentation_version: str = ""
    # evidence infrastructure
    evidence_status: str = "pending"
    evidence_span_hash: str = ""
    evidence_score: float = 0.0
    evidence_claim: str = ""
    quote_hint: str = ""
    supporting_sentence: str = ""
    extraction_confidence: float | None = None
    entity_aliases: dict = Field(default_factory=dict)
    publication_status: str = "candidate"
    dataset_version: str = ""
    provenance_version: str = ""


class LiteratureDraft(BaseModel):
    literature_id: str = ""
    title: str = ""
    pubmed_id: str = ""
    doi: str = ""
    source_pdf: str = ""


class CatalyticEventDraft(BaseModel):
    """Semi-structured JSON between agent extraction and DB import."""

    protein: ProteinDraft
    substrate: CompoundDraft
    product: CompoundDraft
    reaction_type: str = "Unknown"
    reaction_center: ReactionCenterDraft | None = None
    evidence: EvidenceDraft
    literature: LiteratureDraft | None = None
    event_status: EventStatus = "candidate"
    confidence: float = Field(default=0.5, ge=0.0, le=1.0)
    version: str = "v2026.06"

    @field_validator("confidence", mode="before")
    @classmethod
    def _normalize_confidence(cls, v: object) -> float:
        if v in ("High", "high"):
            return 0.9
        if v in ("Medium", "medium"):
            return 0.7
        if v in ("Low", "low"):
            return 0.4
        if v in ("Needs_review", ""):
            return 0.3
        try:
            return float(v)  # type: ignore[arg-type]
        except (TypeError, ValueError):
            return 0.5
