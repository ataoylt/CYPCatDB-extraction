"""
LLM 抽取后的 Python 硬规则拦截网（Hard-coded Sanity Checks）。

在 row_to_standard / assign_data_tier 之前运行，将假阳性打入 Quarantine 或降级 evidence。
"""

from __future__ import annotations

import re
from typing import Any

# ── 方法一：酶名 / 物种 / 引用句 ─────────────────────────────────────────────

_CYP_TOKEN = re.compile(r"CYP\d", re.I)
_PATHWAY_DIAGRAM_ABBREV = re.compile(
    r"^(DC|KO|OC|OG|KD|CP|FP|DH|SH|PP|IP|BP|TP|MT|GT|ST)$",
    re.I,
)

ORGANISM_INSTITUTION_BLACKLIST = (
    "et al",
    "university",
    "institute",
    "department",
    "laboratory",
    "school",
    "college",
    "hospital",
    "center",
    "centre",
    "academy",
    "foundation",
)

_CITATION_BRACKET_END = re.compile(r"\[\d{1,3}\]\s*[\.\)]?\s*$")
_CITATION_ETAL_END = re.compile(
    r"\([A-Z][a-z]+(?:\s+et\s+al\.?)?,?\s*\d{4}[a-z]?\)\s*[\.\)]?\s*$",
    re.I,
)

# ── 方法三：反应方向句法 ─────────────────────────────────────────────────────

_DIRECTIONAL_VERB = re.compile(
    r"\b("
    r"convert(?:ed|s|ing)?|oxid(?:iz|at)(?:ed|es|ing)?|catalyz(?:ed|es|ing)?|"
    r"hydroxylat(?:ed|es|ing)?|form(?:ed|s|ing)?|yield(?:ed|s|ing)?|"
    r"transform(?:ed|s|ing)?|metaboliz(?:ed|es|ing)?|"
    r"is\s+converted\s+to|oxidation\s+of|reduction\s+of"
    r")\b",
    re.I,
)
_INVALID_COOCCURRENCE = re.compile(
    r"\b(production|accumulation|synthesis|formation)\s+of\s+.+?\s+and\s+.+?\b",
    re.I,
)
_SUBSTRATE_PRODUCT_AND_ONLY = re.compile(
    r"^(?:.+)\s+and\s+(?:.+)$",
    re.I,
)

# Introduction / Discussion 中的 In vitro 不得直接进 Gold
_LOW_TRUST_SECTIONS = frozenset({"introduction", "discussion", "background"})
_HIGH_TRUST_SECTIONS = frozenset({"abstract", "results", "materials and methods", "materials & methods"})


_CYP_STANDARD_NAME = re.compile(r"^[A-Za-z]*CYP\d+[A-Za-z]+\d+$", re.I)

def fails_enzyme_hard_rule(name: str | None) -> tuple[bool, str]:
    """
    酶名硬拦截：通路图缩写（DC/KO/OC）、过短且无 CYP/legacy 合法名。
    返回 (should_block, reason)。
    """
    from enzyme_validate import (
        _cyp_token_from_name,
        is_cytochrome_p450_catalyst,
        is_specific_enzyme_name,
        is_vague_enzyme_name,
    )

    s = (name or "").strip()
    if not s:
        return True, "enzyme_empty"
    if _PATHWAY_DIAGRAM_ABBREV.match(s):
        return True, f"pathway_diagram_abbrev:{s}"
    if is_cytochrome_p450_catalyst(s) or _cyp_token_from_name(s):
        return False, ""
    if len(s) < 4:
        return True, f"enzyme_too_short:{s}"
    if not is_specific_enzyme_name(s) or is_vague_enzyme_name(s):
        if "CYP" not in s.upper():
            return True, f"missing_cyp_token:{s}"
        return True, f"invalid_enzyme:{s}"
    return False, ""


def fails_organism_institution(organism: str | None) -> tuple[bool, str]:
    """物种字段含机构/作者黑名单 → 拦截。"""
    s = (organism or "").strip()
    if not s:
        return False, ""
    low = s.lower()
    for term in ORGANISM_INSTITUTION_BLACKLIST:
        if term in low:
            return True, f"institution_blacklist:{term}"
    return False, ""


def evidence_sentence_is_citation_background(text: str | None) -> bool:
    """证据句末尾为 [14] 或 (Han et al., 2018) 等引用格式。"""
    s = (text or "").strip()
    if not s:
        return False
    return bool(_CITATION_BRACKET_END.search(s) or _CITATION_ETAL_END.search(s))


def apply_citation_evidence_downgrade(
    evidence_type: str,
    *,
    ai_notes: str = "",
    evidence_raw: str = "",
) -> tuple[str, str, str]:
    """
    引用背景句 → 强制降级 evidence_type，禁止 Gold。
    返回 (evidence_type, confidence, review_flag_suffix)。
    """
    blob = f"{ai_notes} {evidence_raw}".strip()
    if not evidence_sentence_is_citation_background(blob):
        return evidence_type, "", ""
    if evidence_type in ("In vitro", "In vivo"):
        return "Pathway_inference", "Needs_review", "Citation_Background"
    return evidence_type, "Needs_review", "Citation_Background"


def reaction_direction_is_ambiguous(
    *,
    ai_notes: str = "",
    substrate: str = "",
    product: str = "",
    evidence_raw: str = "",
) -> tuple[bool, str]:
    """production of A and B / 无方向动词 → 方向不明。"""
    blob = f"{ai_notes} {evidence_raw}".strip()
    if _INVALID_COOCCURRENCE.search(blob):
        return True, "co_occurrence_without_direction_verb"
    if substrate and product:
        pair = f"{substrate} and {product}"
        rev = f"{product} and {substrate}"
        if pair.lower() in blob.lower() or rev.lower() in blob.lower():
            if not _DIRECTIONAL_VERB.search(blob):
                return True, "substrate_product_and_without_verb"
    return False, ""


def section_trust_level(text_section: str | None) -> str:
    """章节可信度：high / low / unknown。"""
    s = (text_section or "").strip().lower()
    if not s:
        return "unknown"
    for key in _HIGH_TRUST_SECTIONS:
        if key in s:
            return "high"
    for key in _LOW_TRUST_SECTIONS:
        if key in s:
            return "low"
    return "unknown"


def apply_section_evidence_gate(
    evidence_type: str,
    *,
    text_section: str = "",
) -> tuple[str, str, str]:
    """
    方法四：Introduction/Discussion 中的 In vitro/In vivo 不得作为本文主实验证据。
    低可信章节 → 降级为 Pathway_inference，禁止 Gold。
    返回 (evidence_type, confidence, review_flag_suffix)。
    """
    trust = section_trust_level(text_section)
    if trust == "low" and evidence_type in ("In vitro", "In vivo"):
        return "Pathway_inference", "Needs_review", "Low_Trust_Section"
    if trust == "unknown" and evidence_type == "In vitro":
        return evidence_type, "Needs_review", "Low_Trust_Section"
    return evidence_type, "", ""


def apply_hard_sanity_checks(row: dict[str, Any]) -> dict[str, Any] | None:
    """
    统一硬规则网关。严重违规返回 None（丢弃行）；可复核项写入 review_flag / confidence。
    """
    enzyme = str(row.get("酶") or row.get("enzyme") or "").strip()
    organism = str(row.get("source_organism") or "").strip()
    ev = str(row.get("evidence_type") or row.get("证据") or "").strip()
    conf = str(row.get("confidence") or "").strip() or "Needs_review"
    review = str(row.get("review_flag") or "").strip()
    ai_notes = str(row.get("ai_notes") or "").strip()
    text_section = str(row.get("text_section") or "").strip()
    evidence_raw = str(row.get("证据") or "").strip()

    flags: list[str] = []
    notes: list[str] = []

    blocked, enz_reason = fails_enzyme_hard_rule(enzyme)
    if blocked:
        row["review_flag"] = "Hard_Sanity_Enzyme"
        row["confidence"] = "Needs_review"
        row["data_tier_hint"] = "Quarantine"
        row["ai_notes"] = (ai_notes + f"; hard_rule_enzyme:{enz_reason}")[:500]
        return row

    org_blocked, org_reason = fails_organism_institution(organism)
    if org_blocked:
        row["review_flag"] = "Hard_Sanity_Organism"
        row["confidence"] = "Needs_review"
        row["source_organism"] = ""
        row["ai_notes"] = (ai_notes + f"; hard_rule_organism:{org_reason}")[:500]
        return row

    ev, cit_conf, cit_flag = apply_citation_evidence_downgrade(
        ev, ai_notes=ai_notes, evidence_raw=evidence_raw
    )
    if cit_flag:
        flags.append(cit_flag)
        conf = cit_conf or conf
        notes.append("citation_background_downgrade")

    ev, sec_conf, sec_flag = apply_section_evidence_gate(ev, text_section=text_section)
    if sec_flag:
        flags.append(sec_flag)
        conf = sec_conf or conf
        notes.append(f"section={text_section or 'unknown'}")

    dir_ambig, dir_reason = reaction_direction_is_ambiguous(
        ai_notes=ai_notes,
        substrate=str(row.get("底物") or row.get("substrate") or ""),
        product=str(row.get("产物") or row.get("product") or ""),
        evidence_raw=evidence_raw,
    )
    if dir_ambig:
        flags.append("Direction_Ambiguous")
        conf = "Needs_review"
        notes.append(dir_reason)

    if flags:
        merged_flag = review
        for f in flags:
            if f not in merged_flag:
                merged_flag = f"{merged_flag}|{f}" if merged_flag else f
        row["review_flag"] = merged_flag
        row["confidence"] = conf
        row["evidence_type"] = ev
        extra = "; ".join(notes)
        if extra:
            row["ai_notes"] = (ai_notes + "; " + extra)[:500]

    return row
