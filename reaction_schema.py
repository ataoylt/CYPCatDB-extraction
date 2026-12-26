"""
植物 CYP450 反应表 — Pydantic 约束（批量抽取与清洗共用）。
"""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, Field, field_validator, model_validator

ReactionType = Literal[
    "Hydroxylation",
    "Oxidation",
    "Reduction",
    "Epoxidation",
    "Demethylation",
    "Dealkylation",
    "Hydrolysis",
    "Isomerization",
    "Cyclization",
    "Glycosylation",
    "Other",
    "Unknown",
]

EvidenceType = Literal[
    "In vitro",
    "In vivo",
    "Pathway_inference",
    "Review_summary",
    "Homology_prediction",
    "Unknown",
]

Confidence = Literal["High", "Medium", "Low", "Needs_review"]
CatalyticPolarity = Literal["Positive", "Negative"]

REACTION_TYPE_VALUES = list(ReactionType.__args__)  # type: ignore[attr-defined]
EVIDENCE_TYPE_VALUES = list(EvidenceType.__args__)  # type: ignore[attr-defined]
CONFIDENCE_VALUES = list(Confidence.__args__)  # type: ignore[attr-defined]


class ReactionRecord(BaseModel):
    """单条催化反应（核心字段保持纯净，备注进 ai_notes）。"""

    gene: str = ""
    enzyme: str = ""
    substrate: str = ""
    product: str = ""
    reaction_type: ReactionType = "Unknown"
    evidence_type: EvidenceType = "Unknown"
    confidence: Confidence = "Needs_review"
    ai_notes: str = ""
    cofactor: str = ""
    catalytic_polarity: CatalyticPolarity = "Positive"
    review_flag: str = ""
    genbank_id: str = ""
    uniprot_accession: str = ""
    reasoning: str = Field(default="", description="CoT; merged into ai_notes after validation")
    text_section: str = Field(default="", description="Abstract|Results|Introduction|…")
    quote_hint: str = Field(default="", description="Verbatim quote from source for span resolver")
    evidence_claim: str = Field(default="", description="Structured catalytic claim from LLM")
    supporting_sentence: str = Field(default="", description="Full supporting sentence from literature")
    extraction_confidence: float | None = Field(default=None, description="LLM confidence 0-1")
    mutant_id: str = Field(
        default="",
        description="CYP102A1/BM3 variant code such as F87V/A74G or WT",
    )

    @field_validator("enzyme", mode="after")
    @classmethod
    def _enzyme_must_be_specific(cls, v: str) -> str:
        from enzyme_validate import is_vague_enzyme_name, is_specific_enzyme_name

        if not v:
            raise ValueError("enzyme_empty")
        if is_vague_enzyme_name(v) or not is_specific_enzyme_name(v):
            raise ValueError("vague_enzyme")
        return v

    @field_validator("reasoning", "text_section", "quote_hint", "evidence_claim", "supporting_sentence", mode="before")
    @classmethod
    def _optional_meta_strings(cls, v: object) -> str:
        if v is None:
            return ""
        return str(v).strip()

    @field_validator("substrate", "product", mode="after")
    @classmethod
    def _compound_names_specific(cls, v: str, info) -> str:
        from chem_validate import compound_name_ok

        role = "product" if info.field_name == "product" else "substrate"
        if v and not compound_name_ok(v, role=role):
            raise ValueError(f"vague_{role}")
        return v

    @field_validator("gene", "enzyme", "substrate", "product", "ai_notes", mode="before")
    @classmethod
    def _empty_placeholder(cls, v: object) -> str:
        if v is None:
            return ""
        s = str(v).strip()
        if s in ("-", "—", "NA", "N/A", "null", "None"):
            return ""
        for ph in ("文中未报告", "未在缓存标注", "见正文上下文"):
            if s == ph or s.startswith(ph):
                return ""
        return s


class PdfExtractionResult(BaseModel):
    """单篇 PDF 的抽取结果；无相关反应时 reactions 为空列表。"""

    source_organism: str = Field(
        default="",
        description="植物拉丁学名；不合格则 reactions 须为空",
    )
    reactions: list[ReactionRecord] = Field(default_factory=list)

    @field_validator("source_organism", mode="before")
    @classmethod
    def _clean_organism(cls, v: object) -> str:
        from organism_validate import (
            ORGANISM_NEEDS_SALVAGE,
            is_needs_salvage_organism,
            normalize_latin_organism,
        )

        if v is None:
            return ""
        s = str(v).strip()
        if is_needs_salvage_organism(s):
            return ORGANISM_NEEDS_SALVAGE
        if s in ("-", "—", "unknown", "Unknown", "Unknown Plant", "plant", "Plant"):
            return ""
        return normalize_latin_organism(s)

    @model_validator(mode="after")
    def _paper_level_organism_gate(self) -> "PdfExtractionResult":
        from organism_validate import is_acceptable_extraction_organism

        if self.reactions and not is_acceptable_extraction_organism(self.source_organism):
            return self.model_copy(update={"reactions": [], "source_organism": ""})
        return self
