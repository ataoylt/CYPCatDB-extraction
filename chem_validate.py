"""底物/产物化学名称精准性校验。"""

from __future__ import annotations

import re

_AUX_BYPRODUCTS = frozenset(
    {
        "formaldehyde",
        "formic acid",
        "methanol",
        "acetaldehyde",
        "co2",
        "carbon dioxide",
        "water",
        "ammonia",
        "formate",
    }
)

_VAGUE_COMPOUND = re.compile(
    r"\b("
    r"metabolites?|various\s+\w+|several\s+\w+|multiple\s+\w+|"
    r"terpenoids?|saponins?|flavonoids?|alkaloids?|"
    r"secondary\s+metabolites?|intermediates?|derivatives?|"
    r"compounds?|products?|metabolite\s+mixture|unknown\s+product"
    r")\b",
    re.I,
)

_PROCESS_DESC = re.compile(
    r"参与.+生物合成|合成相关|生物合成$|通路|推测",
    re.I,
)


def is_auxiliary_byproduct(name: str | None) -> bool:
    s = (name or "").strip().lower()
    if not s:
        return False
    if s in _AUX_BYPRODUCTS:
        return True
    return s in ("甲醛", "甲酸", "二氧化碳", "水")


def is_vague_compound_name(name: str | None) -> bool:
    s = (name or "").strip()
    if not s or len(s) < 2:
        return True
    if s.lower() in ("substrate", "product", "底物", "产物", "脂肪酸", "皂苷", "前体"):
        return True
    if _VAGUE_COMPOUND.search(s):
        return True
    if _PROCESS_DESC.search(s) and len(s) < 50:
        return True
    return False


def compound_name_ok(name: str | None, *, role: str = "") -> bool:
    if is_vague_compound_name(name):
        return False
    if role == "product" and is_auxiliary_byproduct(name):
        return False
    try:
        from smiles_cascade import expand_pathway_abbrev, is_blocked_bare_abbrev

        if is_blocked_bare_abbrev(name) and not expand_pathway_abbrev(name):
            return False
    except ImportError:
        pass
    return True
