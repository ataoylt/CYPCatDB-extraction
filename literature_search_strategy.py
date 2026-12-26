"""
植物 CYP450 功能验证导向的 Europe PMC 检索式与标题/摘要黑名单过滤。
"""

from __future__ import annotations

import re
from typing import Any

# --- 必须包含（检索式 AND 组合）---
_BASE = '("Cytochrome P450" OR CYP450)'
_PLANT = (
    '(plant OR biosynthesis OR "secondary metabolism" OR Arabidopsis OR "medicinal plant")'
)
_FUNCTIONAL = (
    '("heterologous expression" OR "catalytic activity" OR "substrate specificity" OR '
    '"biochemical characterization" OR "Saccharomyces cerevisiae" OR "Nicotiana benthamiana")'
)

# --- 绝对黑名单（检索式 NOT + 本地二次过滤）---
_EXCLUDE_QUERY = (
    "(human OR clinical OR patient OR cancer OR \"drug metabolism\" OR "
    "CYP3A4 OR CYP2D6 OR CYP1A2 OR CYP2C9 OR "
    "\"Bacillus megaterium\" OR \"P450 BM3\" OR \"directed evolution\")"
)

_BLACKLIST_PATTERNS: list[re.Pattern[str]] = [
    re.compile(p, re.I)
    for p in [
        r"\bCYP3A4\b",
        r"\bCYP2D6\b",
        r"\bCYP1A2\b",
        r"\bCYP2C9\b",
        r"\bCYP2C19\b",
        r"\bCYP2E1\b",
        r"Bacillus\s+megaterium",
        r"\bP450\s+BM3\b",
        r"\bBM3\b.*directed\s+evolution",
        r"directed\s+evolution.*\bBM3\b",
    ]
]

# 仅标题命中才排除（摘要中 “human health” 等不应误杀植物 CYP 催化文）
_BLACKLIST_TITLE_ONLY: list[re.Pattern[str]] = [
    re.compile(p, re.I)
    for p in [
        r"\bhuman\b",
        r"\bclinical\b",
        r"\bpatient(s)?\b",
        r"\bcancer\b",
        r"drug\s+metabolism",
    ]
]

_GENOME_WATER = re.compile(
    r"genome[-\s]?wide|transcriptome[-\s]?wide|genome[-\s]?wide\s+identification|"
    r"genome-wide\s+analysis|widely\s+identified\s+without|"
    r"expression\s+pattern|differential\s+expression|RNA[-\s]?seq|transcriptomic\s+profiling",
    re.I,
)
_FUNCTIONAL_IN_TEXT = re.compile(
    r"heterologous\s+expression|catalytic\s+activity|substrate\s+specific|"
    r"biochemical\s+character|Saccharomyces\s+cerevisiae|Nicotiana\s+benthamiana|"
    r"Escherichia\s+coli|\bin\s+vitro\b|enzyme\s+activity|recombinant\s+protein|"
    r"yeast\s+expression|tobacco\s+expression|functional\s+assay|"
    r"biochemical\s+assay|kinetic\s+parameter|"
    r"\bcataly[sz](e|es|ed|ing)\b|hydroxylation|oxidation|conversion",
    re.I,
)


def build_pubmed_terpenoid_gold_query() -> str:
    """
    PubMed 萜类/生物碱等植物 CYP 催化验证检索式（Entrez 语法）。
    比 Europe PMC 版略宽，便于 Entrez 一次拉取数百候选。
    """
    p450 = (
        '("Cytochrome P450"[Title/Abstract] OR CYP450[Title/Abstract] OR '
        '"CYP71*"[Title/Abstract] OR "CYP72*"[Title/Abstract] OR '
        '"CYP80*"[Title/Abstract] OR "CYP88*"[Title/Abstract] OR '
        '"CYP716*"[Title/Abstract] OR "CYP701*"[Title/Abstract])'
    )
    plant = '("plant"[Title/Abstract] OR "plants"[Title/Abstract] OR Arabidopsis[Title/Abstract])'
    metabolite = (
        '("terpenoid"[Title/Abstract] OR "triterpene"[Title/Abstract] OR '
        '"ginsenoside"[Title/Abstract] OR "artemisinin"[Title/Abstract] OR '
        '"paclitaxel"[Title/Abstract] OR "saponin"[Title/Abstract] OR '
        '"alkaloid"[Title/Abstract] OR "flavonoid"[Title/Abstract] OR '
        '"diterpenoid"[Title/Abstract] OR "monoterpene"[Title/Abstract])'
    )
    catalysis = (
        '(cataly*[Title/Abstract] OR hydroxylation[Title/Abstract] OR '
        'oxidation[Title/Abstract] OR "in vitro"[Title/Abstract] OR '
        'heterologous[Title/Abstract] OR "biochemical characterization"[Title/Abstract])'
    )
    exclude = (
        '(NOT (CYP3A4[Title/Abstract] OR CYP2D6[Title/Abstract] OR '
        '"Bacillus megaterium"[Title/Abstract]))'
    )
    return f"{p450} AND {plant} AND {metabolite} AND {catalysis} {exclude}"


def build_pubmed_strategy1_query() -> str:
    """PubMed 版策略一：实验验证锚定的植物 CYP 单步催化。"""
    p450 = (
        '("Cytochrome P450"[Title/Abstract] OR "CYP7*"[Title/Abstract] OR '
        '"CYP8*"[Title/Abstract] OR "CYP9*"[Title/Abstract] OR CYP450[Title/Abstract])'
    )
    plant = '("plant"[Title/Abstract] OR "plants"[Title/Abstract])'
    catalysis = (
        '(cataly*[Title/Abstract] OR hydroxylation[Title/Abstract] OR '
        'oxidation[Title/Abstract] OR conversion[Title/Abstract])'
    )
    assay = (
        '("in vitro"[Title/Abstract] OR "heterologous expression"[Title/Abstract] OR '
        '"Saccharomyces cerevisiae"[Title/Abstract] OR "Escherichia coli"[Title/Abstract] OR '
        '"Nicotiana benthamiana"[Title/Abstract] OR microsome[Title/Abstract] OR '
        '"catalytic activity"[Title/Abstract])'
    )
    exclude = (
        '(NOT (human[Title/Abstract] OR clinical[Title/Abstract] OR CYP3A4[Title/Abstract] '
        'OR CYP2D6[Title/Abstract] OR "Bacillus megaterium"[Title/Abstract]))'
    )
    return f"{p450} AND {plant} AND {catalysis} AND {assay} {exclude}"


def build_strategy1_experimental_query(*, open_access: bool = False) -> str:
    """
    策略一：精准锚定实验验证的单步催化反应（Europe PMC 语法）。
    """
    p450 = (
        '("Cytochrome P450" OR "CYP7*" OR "CYP8*" OR "CYP9*" OR CYP450 OR CYP71* OR CYP72* OR '
        'CYP80* OR CYP88* OR CYP90* OR CYP701* OR CYP716*)'
    )
    plant = "(plant OR plants)"
    catalysis = "(cataly* OR hydroxylation OR oxidation OR conversion)"
    assay = (
        '("in vitro" OR "heterologous expression" OR "Saccharomyces cerevisiae" OR '
        '"Escherichia coli" OR "Nicotiana benthamiana" OR microsome OR "catalytic activity")'
    )
    q = f"{p450} AND {plant} AND {catalysis} AND {assay} NOT {_EXCLUDE_QUERY}"
    if open_access:
        q += " AND OPEN_ACCESS:Y"
    return q


def build_epmc_query(*, open_access: bool = False) -> str:
    """组装 Europe PMC 检索式。"""
    q = f"{_BASE} AND {_PLANT} AND {_FUNCTIONAL} NOT {_EXCLUDE_QUERY}"
    if open_access:
        q += " AND OPEN_ACCESS:Y"
    return q


def hit_text_blob(hit: dict[str, Any]) -> str:
    title = str(hit.get("title") or "")
    abstract = str(hit.get("abstractText") or "")
    return f"{title}\n{abstract}"


def is_blacklisted_hit(hit: dict[str, Any]) -> bool:
    """标题/摘要命中黑名单则丢弃（human/clinical 等仅查标题，避免误杀）。"""
    title = str(hit.get("title") or "")
    full = hit_text_blob(hit)
    if any(p.search(full) for p in _BLACKLIST_PATTERNS):
        return True
    return any(p.search(title) for p in _BLACKLIST_TITLE_ONLY)


def is_genome_only_water(hit: dict[str, Any]) -> bool:
    """纯基因组/转录组鉴定且无功能验证表述。"""
    text = hit_text_blob(hit)
    if not _GENOME_WATER.search(text):
        return False
    return _FUNCTIONAL_IN_TEXT.search(text) is None


def passes_strict_literature_filter(hit: dict[str, Any]) -> bool:
    if is_blacklisted_hit(hit):
        return False
    if is_genome_only_water(hit):
        return False
    return True


def filter_hits_strict(
    hits: list[dict[str, Any]], *, target: int
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """保留通过严格过滤的条目，最多 target 条。"""
    stats = {"fetched": len(hits), "blacklist": 0, "genome_water": 0, "kept": 0}
    kept: list[dict[str, Any]] = []
    for h in hits:
        if is_blacklisted_hit(h):
            stats["blacklist"] += 1
            continue
        if is_genome_only_water(h):
            stats["genome_water"] += 1
            continue
        kept.append(h)
        if len(kept) >= target:
            break
    stats["kept"] = len(kept)
    return kept, stats
