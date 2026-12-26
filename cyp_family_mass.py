"""
CYP 家族特异性 ΔMass 规则（超越通用羟基化 +15.99 Da）。
"""

from __future__ import annotations

import re

_CYP79_RE = re.compile(r"\bCYP79\w*\b", re.I)


def is_cyp79_enzyme(enzyme: str | None, gene: str | None = None) -> bool:
    return bool(_CYP79_RE.search(f"{enzyme or ''} {gene or ''}"))


def cyp79_oximation_match(delta: float, *, tolerance: float = 0.5) -> tuple[bool, str, float]:
    """苯丙氨酸 → 苯乙醛肟：脱羧 + 肟化，Δ ≈ -30.01 Da。"""
    expected = -30.0106
    if abs(delta - expected) <= tolerance:
        return True, f"cyp79_oximation({expected:+.4f})", expected
    return False, "", 0.0
