"""
非典型 P450 硬编码路由（如 CYP74 氢过氧化物裂解）：豁免 ΔMass，独立机制标签。
"""

from __future__ import annotations

import re

ATYPICAL_CYP_FAMILIES: tuple[str, ...] = ("CYP74",)

_ATYPICAL_RE = re.compile(
    r"\b(" + "|".join(re.escape(f) for f in ATYPICAL_CYP_FAMILIES) + r")\w*\b",
    re.I,
)


def is_atypical_p450_enzyme(enzyme: str | None, gene: str | None = None) -> bool:
    blob = f"{enzyme or ''} {gene or ''}"
    return bool(_ATYPICAL_RE.search(blob))


def apply_atypical_p450_routing(row: dict[str, str]) -> dict[str, str]:
    """CYP74 等：Atypical_Cleavage + mass Exempt + 机制标签。"""
    row = dict(row)
    enz = (row.get("酶") or row.get("enzyme") or "").strip()
    gene = (row.get("基因") or row.get("gene") or "").strip()
    if not is_atypical_p450_enzyme(enz, gene):
        return row
    row["enzyme_class"] = "atypical_cleavage"
    row["non_cyp_warning"] = "Atypical P450 (hydroperoxide lyase; no NADPH/O2)"
    row["mass_check"] = "Exempt"
    row["mass_rule"] = "atypical_cleavage_exempt"
    row["mass_check_note"] = "CYP74 非典型断裂：ΔMass 豁免（底物氢过氧化物→短链 GLV 混合物）"
    row["catalytic_mechanism"] = "Atypical_Cleavage (Hydroperoxide lyase)"
    return row
