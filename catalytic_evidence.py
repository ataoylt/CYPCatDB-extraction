"""
催化证据极性：正面活性 vs 否定/无检测（Negative Evidence）及非 P450 复核标签。
"""

from __future__ import annotations

import re

CATALYTIC_POLARITY_VALUES = ("Positive", "Negative")

_NEGATIVE_PATTERNS: tuple[re.Pattern[str], ...] = (
    re.compile(r"\bnot\s+involved\b", re.I),
    re.compile(r"\bnot\s+responsible\b", re.I),
    re.compile(r"\bdoes\s+not\s+(produce|catalyze|convert|hydroxylate|oxidize)\b", re.I),
    re.compile(r"\bdo\s+not\s+(produce|catalyze|convert)\b", re.I),
    re.compile(r"\bno\s+detection\b", re.I),
    re.compile(r"\bnot\s+detected\b", re.I),
    re.compile(r"\bno\s+\w[\w-]{0,20}\s+detected\b", re.I),
    re.compile(r"\bwas\s+not\s+detected\b", re.I),
    re.compile(r"\bfail(?:ed|ure|s)?\s+to\s+(produce|convert|catalyze|detect)\b", re.I),
    re.compile(r"\bunable\s+to\s+(produce|convert|catalyze)\b", re.I),
    re.compile(r"\bis\s+not\s+produced\b", re.I),
    re.compile(r"\bnot\s+produce[ds]?\b", re.I),
    re.compile(r"\bwithout\s+(activity|detectable)\b", re.I),
    re.compile(r"\bno\s+activity\b", re.I),
    re.compile(r"\black(?:s|ing|ed)?\s+(?:of\s+)?catalytic\s+activity\b", re.I),
)

_NON_P450_ENZYME_CLASSES = frozenset({"sulfotransferase", "non_p450_modifying"})


def _evidence_blob(row: dict[str, str]) -> str:
    parts = (
        row.get("ai_notes") or "",
        row.get("证据") or "",
        row.get("catalytic_polarity") or "",
        row.get("review_flag") or "",
    )
    return " ".join(p for p in parts if p).strip()


def infer_catalytic_polarity(row: dict[str, str]) -> str:
    """从显式字段或 ai_notes/证据文本推断 Positive / Negative。"""
    explicit = (row.get("catalytic_polarity") or "").strip()
    if explicit in CATALYTIC_POLARITY_VALUES:
        return explicit
    blob = _evidence_blob(row)
    if not blob:
        return "Positive"
    for pat in _NEGATIVE_PATTERNS:
        if pat.search(blob):
            return "Negative"
    return "Positive"


def assign_review_flag(row: dict[str, str]) -> str:
    """复核标签：否定催化 / 非 P450 通路伙伴。"""
    existing = (row.get("review_flag") or "").strip()
    if existing:
        return existing
    polarity = (row.get("catalytic_polarity") or "").strip()
    if polarity == "Negative":
        return "Negative_Result"
    enz_class = (row.get("enzyme_class") or "").strip()
    if enz_class in _NON_P450_ENZYME_CLASSES:
        return "Non_P450_Pathway_Partner"
    return ""


def annotate_catalytic_evidence(row: dict[str, str]) -> dict[str, str]:
    """就地写入 catalytic_polarity 与 review_flag。"""
    row = dict(row)
    row["catalytic_polarity"] = infer_catalytic_polarity(row)
    row["review_flag"] = assign_review_flag(row)
    return row
