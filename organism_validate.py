"""植物来源物种（拉丁学名）校验。"""

from __future__ import annotations

import re

# 抽取阶段：有反应但文中未立刻定位拉丁学名时使用；由 --species-salvage 回填
ORGANISM_NEEDS_SALVAGE = "NEEDS_SALVAGE"

_FORBIDDEN_ORG = frozenset(
    {
        "plant",
        "plants",
        "unknown",
        "unknown plant",
        "viridiplantae",
        "plantae",
        "not specified",
        "n/a",
    }
)

_NON_PLANT_ORGANISM = re.compile(
    r"\b("
    r"homo\s+sapiens|mus\s+musculus|rattus|bos\s+taurus|sus\s+scrofa|"
    r"danio\s+rerio|daphnia\s+magna|canis\s+familiaris|"
    r"escherichia|bacillus|pseudomonas|streptomyces|"
    r"aspergillus|calonectria|tribolium\s+castaneum|apis\s+mellifera|"
    r"histia\s+rhodope|rhynchophorus|anastatus|halyomorpha"
    r")\b",
    re.I,
)

_BINOMIAL = re.compile(
    r"^[A-Z][a-z]{2,}(?:\s+(?:x\s+)?[a-z][a-z-]+)+"
    r"(?:\s+(?:var\.|subsp\.|cv\.)\s+[a-z][a-z-]+)?$",
)

# LLM 误把英文短语当拉丁双名（第二词为常见英文词）
_FAKE_SPECIES_SECOND = frozenset(
    {
        "involved",
        "novo",
        "divergence",
        "with",
        "pathway",
        "expression",
        "species",
        "studies",
        "biosynthesis",
        "synthases",
        "hydroxylases",
        "transferases",
        "reductases",
        "proteins",
        "analysis",
        "function",
        "cerevisiae",
        "coli",
    }
)

_FAKE_ORGANISM_PHRASE = re.compile(
    r"^(?:hydroxylases|functional|integrated|heterologous|transient|synthesis|de)\b",
    re.I,
)

_FAKE_ORGANISM_GENUS = frozenset(
    {
        "de",
        "functional",
        "heterologous",
        "integrated",
        "transient",
        "synthesis",
        "hydroxylases",
        "floral",
    }
)

# 功能描述误当物种（综述常见）
_FUNCTIONAL_ORGANISM_PHRASES = frozenset(
    {
        "floral volatile",
        "floral volatiles",
        "volatile",
        "volatiles",
        "floral scent",
        "plant volatile",
        "secondary metabolite",
        "secondary metabolites",
        "phenylpropanoid",
        "phenylpropanoids",
    }
)


def normalize_latin_organism(organism: str | None) -> str:
    s = (organism or "").strip()
    if not s:
        return ""
    s = re.sub(r"\s*\([^)]*\)\s*$", "", s).strip()
    s = re.sub(r"\s+(C\.A\.\s+Meyer|L\.|Mill\.).*$", "", s, flags=re.I).strip()
    # 杂交符号 × / x → 标准 "Genus x species"（如 Petunia × hybrida）
    s = re.sub(r"\s*[×✕]\s*", " x ", s)
    s = re.sub(r"\s+x\s+", " x ", s, flags=re.I)
    return s.strip()


def is_forbidden_organism_placeholder(organism: str | None) -> bool:
    s = normalize_latin_organism(organism).lower()
    return not s or s in _FORBIDDEN_ORG


def is_non_plant_organism(organism: str | None) -> bool:
    s = normalize_latin_organism(organism)
    if not s:
        return False
    return bool(_NON_PLANT_ORGANISM.search(s))


def is_needs_salvage_organism(organism: str | None) -> bool:
    s = (organism or "").strip().upper().replace(" ", "_")
    return s == ORGANISM_NEEDS_SALVAGE


def is_functional_organism_descriptor(organism: str | None) -> bool:
    """功能/通路描述被误标为物种，如 Floral volatile。"""
    s = (organism or "").strip().lower()
    if not s:
        return False
    if s in _FUNCTIONAL_ORGANISM_PHRASES:
        return True
    if "volatile" in s and not _BINOMIAL.match(normalize_latin_organism(organism)):
        return True
    return False


def salvage_organism_from_context(
    organism: str | None,
    *,
    ai_notes: str = "",
    literature_title: str = "",
) -> str:
    """从 ai_notes / 标题中打捞拉丁双名（如 Plumeria rubra）。"""
    if is_valid_plant_source_organism(organism) and not is_functional_organism_descriptor(organism):
        return normalize_latin_organism(organism)
    blob = f"{ai_notes} {literature_title}"
    m = re.search(
        r"\b([A-Z][a-z]{2,})\s+(?:x\s+)?([a-z][a-z\-]+)\b",
        blob,
    )
    if m:
        candidate = f"{m.group(1)} {m.group(2)}"
        if is_valid_plant_source_organism(candidate) and not is_fake_garbage_organism(candidate):
            return normalize_latin_organism(candidate)
    if is_functional_organism_descriptor(organism) or is_fake_garbage_organism(organism):
        return ORGANISM_NEEDS_SALVAGE
    return normalize_latin_organism(organism)


def is_fake_garbage_organism(organism: str | None) -> bool:
    """抽取垃圾：Hydroxylases involved、De novo、Synthesis with、机构名误标等。"""
    s = normalize_latin_organism(organism)
    if not s:
        return False
    from extraction_sanity import fails_organism_institution

    blocked, _ = fails_organism_institution(s)
    if blocked:
        return True
    if is_functional_organism_descriptor(s):
        return True
    if _FAKE_ORGANISM_PHRASE.match(s):
        return True
    parts = s.split()
    if parts and parts[0].lower() in _FAKE_ORGANISM_GENUS:
        return True
    if len(parts) >= 2:
        sp = parts[1].lower()
        if sp in _FAKE_SPECIES_SECOND:
            return True
        if not re.match(r"^[a-z][a-z\-]+$", sp):
            return True
    return False


def classify_organism_status(organism: str | None) -> tuple[str, str]:
    """
    物种标注状态。
    返回 (species_status, species_status_note)。
    species_status: valid_plant | missing | fake_garbage | non_plant | needs_salvage | suspicious
    """
    raw = (organism or "").strip()
    if is_needs_salvage_organism(raw):
        return "needs_salvage", "待从全文推断植物拉丁学名"
    if not raw:
        return "missing", "source_organism 为空"
    s = normalize_latin_organism(raw)
    if is_fake_garbage_organism(s):
        return "fake_garbage", f"非物种字符串（抽取幻觉）: {s}"
    if is_non_plant_organism(s):
        return "non_plant", f"非植物来源: {s}"
    if is_forbidden_organism_placeholder(s):
        return "suspicious", f"泛指/占位符: {s}"
    if is_valid_plant_source_organism(s) and not is_fake_garbage_organism(s):
        return "valid_plant", ""
    return "suspicious", f"未验证拉丁双名: {s}"


def needs_species_reinfer(organism: str | None) -> bool:
    """是否应触发全文物种重推断（缺物种或假物种）。"""
    status, _ = classify_organism_status(organism)
    return status in ("missing", "fake_garbage", "needs_salvage")


def is_valid_plant_source_organism(organism: str | None) -> bool:
    """摘要/材料与方法中的植物拉丁学名（双名法）。"""
    if is_needs_salvage_organism(organism):
        return False
    s = normalize_latin_organism(organism)
    if is_fake_garbage_organism(s):
        return False
    if is_forbidden_organism_placeholder(s):
        return False
    if is_non_plant_organism(s):
        return False
    return bool(_BINOMIAL.match(s))


def is_acceptable_source_organism(organism: str | None) -> bool:
    """落库物种：植物双名，或微生物面板；P450_ORGANISM_SCOPE=all 时接受非垃圾拉丁名。"""
    if is_needs_salvage_organism(organism):
        return True
    from biosynth_microbe_panel import is_biosynth_microbe_organism, organism_scope

    scope = organism_scope()
    if scope in ("all", "any", "unrestricted"):
        s = normalize_latin_organism(organism)
        return bool(s) and not is_fake_garbage_organism(s)
    if scope in ("biosynth_microbe", "both") and is_biosynth_microbe_organism(organism):
        s = normalize_latin_organism(organism)
        return bool(s) and not is_fake_garbage_organism(s)
    if scope == "biosynth_microbe":
        return False
    return is_valid_plant_source_organism(organism)


def is_acceptable_extraction_organism(organism: str | None) -> bool:
    """抽取落库：合格来源物种，或待打捞占位符。"""
    return is_acceptable_source_organism(organism) or is_needs_salvage_organism(organism)
