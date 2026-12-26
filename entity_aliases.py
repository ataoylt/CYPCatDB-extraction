"""
Chemical entity alias expansion for evidence span matching.
"""

from __future__ import annotations

import json
import re
from typing import Any

# Common shorthand in plant CYP literature (extend over time / curator queue).
_BUILTIN_ALIASES: dict[str, list[str]] = {
    "kaempferol": ["kae", "kaempferol aglycone"],
    "quercetin": ["que"],
    "naringenin": ["nar"],
    "apigenin": ["api"],
    "luteolin": ["lut"],
    "eriodictyol": ["eri"],
    "isoliquiritigenin": ["isoliquiritigenin chalcone", "2',4',4-trihydroxychalcone"],
    "butein": ["2',4',4,3-tetrahydroxychalcone"],
    "cinnamic acid": ["trans-cinnamic acid", "cinnamate"],
    "p-coumaric acid": ["p-coumarate", "4-coumaric acid", "4-hydroxycinnamic acid"],
    "4-coumaric acid": ["p-coumaric acid", "p-coumarate", "4-coumarate"],
    "4-coumaroyl-coa": ["p-coumaroyl-coa", "4-coumaroyl coa", "p-coumaroyl coa"],
    "4-coumaraldehyde": ["p-coumaraldehyde", "4-hydroxycinnamaldehyde"],
    "indolin-2-one": ["indolinone", "2-indolinone", "oxindole"],
    "indole": ["1h-indole"],
    "miltiradiene": ["miltiradiene", "abieta-8,12-diene"],
    "ferruginol": ["ferruginol"],
    "11-hydroxyferruginol": ["11-hydroxy ferruginol", "11-oh-ferruginol"],
    "beta-sitosterol": ["β-sitosterol", "b-sitosterol", "sitosterol"],
    "stigmasterol": ["stigmasterol"],
    "cholesterol": ["cholest-5-en-3beta-ol", "cholest-5-en-3β-ol"],
    "diosgenin": ["diosgenine"],
    "midazolam": ["mdz"],
    "1-hydroxymidazolam": ["1'-hydroxymidazolam", "1-oh-midazolam", "1′-hydroxymidazolam"],
    "4-hydroxyphenyllactic acid": ["4-hydroxyphenyllactate", "p-hydroxyphenyllactic acid", "4-hpla"],
    "4-hydroxyphenylpyruvic acid": ["4-hydroxyphenylpyruvate", "p-hydroxyphenylpyruvic acid", "4-hppa"],
    "progesterone": ["pregn-4-ene-3,20-dione"],
    "androstenedione": ["androst-4-ene-3,17-dione", "4-androstenedione"],
}

_GREEK_MAP = {
    "α": "alpha",
    "β": "beta",
    "γ": "gamma",
    "δ": "delta",
    "ε": "epsilon",
    "ω": "omega",
    "α-": "alpha-",
    "β-": "beta-",
    "γ-": "gamma-",
    "δ-": "delta-",
    "ω-": "omega-",
}


def _norm_token(s: str) -> str:
    return re.sub(r"\s+", " ", (s or "").strip().lower())


def generate_name_variants(name: str) -> list[str]:
    """Systematic orthographic / Greek / hyphen variants for OCR matching."""
    raw = (name or "").strip()
    if not raw:
        return []
    out: list[str] = [raw]
    # strip parenthetical nicknames -> also keep inside
    m = re.match(r"^(.*?)\s*\(([^)]+)\)\s*$", raw)
    if m:
        out.append(m.group(1).strip())
        out.append(m.group(2).strip())
    # Greek <-> ascii
    ascii_name = raw
    for g, a in _GREEK_MAP.items():
        ascii_name = ascii_name.replace(g, a)
    out.append(ascii_name)
    # reverse: alpha -> α etc for common prefixes
    greekish = raw
    for g, a in (("α", "alpha"), ("β", "beta"), ("γ", "gamma"), ("δ", "delta"), ("ω", "omega")):
        greekish = re.sub(rf"\b{a}\b", g, greekish, flags=re.I)
        greekish = re.sub(rf"\b{a}-", f"{g}-", greekish, flags=re.I)
    out.append(greekish)
    # hyphen / space / no-space
    for base in list(out):
        out.append(base.replace("-", " "))
        out.append(base.replace("-", ""))
        out.append(base.replace(" ", "-"))
        out.append(base.replace(" ", ""))
        out.append(base.replace("–", "-").replace("—", "-"))
    # drop trailing acid/ol synonyms lightly
    for base in list(out):
        if base.lower().endswith(" acid"):
            out.append(base[: -len(" acid")] + "ate")
        if base.lower().endswith("ate") and not base.lower().endswith("acetate"):
            out.append(base[: -len("ate")] + "ic acid")
    # de-dup preserve order
    seen: set[str] = set()
    clean: list[str] = []
    for a in out:
        a = a.strip()
        if len(a) < 3:
            continue
        key = _norm_token(a)
        if key in seen:
            continue
        seen.add(key)
        clean.append(a)
    return clean


def build_entity_aliases(row: dict[str, Any]) -> dict[str, Any]:
    """Build canonical + alias lists for substrate and product."""
    out: dict[str, Any] = {}
    for role in ("substrate", "product"):
        canonical = (row.get("底物" if role == "substrate" else "产物") or row.get(role) or "").strip()
        aliases: list[str] = []
        if canonical:
            aliases.extend(generate_name_variants(canonical))
            key = _norm_token(canonical)
            for built, syns in _BUILTIN_ALIASES.items():
                if key == built or built in key or key in built:
                    for syn in syns:
                        aliases.extend(generate_name_variants(syn))
        smiles = (row.get(f"{role}_smiles") or "").strip()
        if smiles and smiles.lower() != "nan":
            aliases.append(smiles)
        # de-dup
        seen: set[str] = set()
        clean: list[str] = []
        for a in aliases:
            a = a.strip()
            if not a or a in seen:
                continue
            seen.add(a)
            clean.append(a)
        out[role] = {"canonical": canonical, "aliases": clean}
    return out


def sentence_mentions_any(sentence: str, aliases: list[str]) -> bool:
    s = _norm_token(sentence)
    if not s:
        return False
    s_compact = re.sub(r"\s+", "", s)
    for alias in aliases:
        a = _norm_token(alias)
        if len(a) < 3:
            continue
        if a in s:
            return True
        a_compact = re.sub(r"\s+", "", a)
        if len(a_compact) >= 4 and a_compact in s_compact:
            return True
        # token overlap for multi-word names
        tokens = [t for t in a.split() if len(t) >= 4]
        if tokens and sum(1 for t in tokens if t in s) >= max(1, len(tokens) - 1):
            return True
    return False


def aliases_to_json(row: dict[str, Any], *, force_rebuild: bool = False) -> str:
    existing = (row.get("entity_aliases") or "").strip()
    if existing and not force_rebuild:
        return existing
    return json.dumps(build_entity_aliases(row), ensure_ascii=False)


def score_entity_match_in_sentence(sentence: str, entity_aliases: dict[str, Any]) -> float:
    sub = entity_aliases.get("substrate") or {}
    prod = entity_aliases.get("product") or {}
    sub_aliases = sub.get("aliases") or []
    prod_aliases = prod.get("aliases") or []
    if not sub_aliases or not prod_aliases:
        return 0.0
    sub_hit = sentence_mentions_any(sentence, sub_aliases)
    prod_hit = sentence_mentions_any(sentence, prod_aliases)
    if sub_hit and prod_hit:
        return 1.0
    if sub_hit or prod_hit:
        return 0.45
    return 0.0
