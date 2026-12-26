"""酶名有效性：拒绝泛泛而谈的 CYP450 / P450 泛指。"""

from __future__ import annotations

import re

_CYP_SPECIFIC = re.compile(r"\bCYP[0-9A-Z]{2,}[0-9A-Z\-]*\b", re.I)
# 物种/属前缀 + CYP（如 AtCYP714A1、OsCYP71A1）；\b 在 At 与 CYP 之间不成立，需单独匹配
_CYP_PREFIXED = re.compile(r"(?:[A-Z][a-z]{0,2})?CYP[0-9A-Z]{2,}[0-9A-Z\-]*", re.I)
_VAGUE_ENZYME = re.compile(
    r"^(CYP450|P450|cytochrome\s*p?450|ZjCYP|CYP\s*450|"
    r"细胞色素\s*P?450|P450s?|CYP450s?|CYP450_unspecified)$",
    re.I,
)
# 无 CYP 编号、但文献中确认是 P450 单加氧酶的基因符号（勿把任意缩写当成 P450）
_P450_LEGACY_ALIASES = re.compile(
    r"^(C4H|C3H|F3'?H|F3'?5'?H|F5H|MAX1[A-Z0-9]*|"
    r"EpoK|EryF|EryK|FilC|FilD|PteC|PteD|CrtS|"
    r"Eme[EOR]|LigK|RosC|PikC|VenC|LrgC[12]|Ruf[MS]|Pyr[39]|"
    r"OrdA|Ord1|AvnA|VerA|CypA|CloA|Afl[GNQU]|Ppb[34]|TRI[0-9]+|LovA|Oxa[LB]|LtmK|OhmL|"
    r"T16H[12]?|G10H|T19H|T3O)$",
    re.I,
)

# 通路辅助酶（非 P450）：抽取时常被 LLM 一并写入
# 允许 0–3 字母物种前缀：HmFLS1、AtTPS065、OBH 等
_AUXILIARY_CORE = (
    "FLS",
    "TPS",
    "FPS",
    "OSC",
    "CPS",
    "KSL",
    "KAO",
    "UGT",
    "OBH",
    "PAL",
    "CHS",
    "CHI",
    "OMT",
    "ODMT",
    "DXS",
    "HMGR",
    "GGPPS",
    "LTM",
    "HMGS",
    "KS",
    "BS",
    "HYC",
    "DRT",
    "MT",
    "CYC",
)
_AUXILIARY_RE = re.compile(
    r"^[A-Za-z]{0,3}(?:"
    + "|".join(_AUXILIARY_CORE)
    + r")[A-Z0-9]*$",
    re.I,
)
_SULFOTRANSFERASE_RE = re.compile(
    r"sulfotransferase|sulphotransferase|\bSULT\d|\bSULT\b|\bST\d|\bLGS\d",
    re.I,
)
_NON_P450_MODIFIER_RE = re.compile(
    r"\b(methyltransferase|acetyltransferase|glycosyltransferase|"
    r"phosphotransferase|kinase|reductase|dehydrogenase|decarboxylase)\b",
    re.I,
)
# 物种缩写前缀 + CYP：VVCYP76F14 → CYP76F14
_SPECIES_PREFIX_CYP = re.compile(
    r"^[A-Za-z]{1,3}(CYP\d+[A-Z][A-Z0-9\-]*)",
    re.I,
)


def is_vague_enzyme_name(name: str | None) -> bool:
    s = (name or "").strip()
    if not s:
        return True
    if _VAGUE_ENZYME.match(s):
        return True
    if re.search(r"CYP450|P450\s*\(|（推测）|未指定", s, re.I) and not _CYP_SPECIFIC.search(s):
        return True
    return False


def _cyp_token_from_name(s: str) -> str | None:
    for pat in (_CYP_SPECIFIC, _CYP_PREFIXED):
        m = pat.search(s)
        if m:
            tok = m.group(0)
            if len(tok) >= 5:
                return tok
    return None


def is_specific_enzyme_name(name: str | None) -> bool:
    s = (name or "").strip()
    if not s or is_vague_enzyme_name(s):
        return False
    if _cyp_token_from_name(s):
        return True
    if _P450_LEGACY_ALIASES.match(s):
        return True
    return False


def strip_species_prefix_cyp(name: str | None) -> str:
    """
    剥离 1–3 字母物种前缀，保留标准 CYP 核名。
    VVCYP76F14 → CYP76F14；AtCYP714A1 → CYP714A1
    """
    s = (name or "").strip()
    if not s:
        return ""
    m = _SPECIES_PREFIX_CYP.match(s)
    if m:
        return m.group(1).upper()
    tok = _cyp_token_from_name(s)
    if tok:
        m2 = re.search(r"(CYP\d+[A-Z][A-Z0-9\-]*)", tok, re.I)
        if m2:
            return m2.group(1).upper()
    return s.upper()


def is_sulfotransferase_enzyme(name: str | None) -> bool:
    s = (name or "").strip()
    if not s:
        return False
    if _SULFOTRANSFERASE_RE.search(s):
        return True
    su = s.upper().replace(" ", "")
    return bool(re.match(r"^LGS\d+$", su))


def is_non_p450_modifying_enzyme(name: str | None) -> bool:
    """通路串联修饰酶（非 CYP、非典型萜合成酶）。"""
    s = (name or "").strip()
    if not s or _cyp_token_from_name(s):
        return False
    if is_sulfotransferase_enzyme(s):
        return True
    return bool(_NON_P450_MODIFIER_RE.search(s))


def is_auxiliary_non_cyp_enzyme(name: str | None) -> bool:
    """萜类合成酶、FLS、UGT 等通路辅助酶（不含 CYP 编号）。"""
    s = (name or "").strip()
    if not s or _cyp_token_from_name(s):
        return False
    su = s.upper().replace(" ", "")
    if _AUXILIARY_RE.match(su):
        return True
    if re.search(r"SYNTHASE|SYNTHETASE|REDUCTASE|DEHYDROGENASE|TRANSFERASE", su) and "CYP" not in su:
        return True
    return False


def classify_enzyme_role(name: str | None, *, gene: str | None = None) -> tuple[str, str]:
    """
    返回 (enzyme_class, non_cyp_warning)。
    enzyme_class: p450_cyp | atypical_cleavage | p450_legacy_alias | sulfotransferase
                  | non_p450_modifying | auxiliary_non_cyp | other
    """
    s = (name or "").strip()
    if not s:
        return "other", ""
    if is_vague_enzyme_name(s):
        return "other", "vague_enzyme"
    from atypical_p450 import is_atypical_p450_enzyme

    if is_atypical_p450_enzyme(s, gene):
        return "atypical_cleavage", "Atypical P450 (hydroperoxide lyase; no NADPH/O2)"
    if _cyp_token_from_name(s):
        return "p450_cyp", ""
    if _P450_LEGACY_ALIASES.match(s):
        return "p450_legacy_alias", ""
    if is_sulfotransferase_enzyme(s):
        return "sulfotransferase", "sulfotransferase (pathway partner, not cytochrome P450)"
    if is_non_p450_modifying_enzyme(s):
        return "non_p450_modifying", "non-P450 modifying enzyme (pathway partner)"
    if is_auxiliary_non_cyp_enzyme(s):
        return "auxiliary_non_cyp", "non-CYP auxiliary enzyme (pathway partner, not cytochrome P450)"
    return "other", ""


def is_cytochrome_p450_catalyst(name: str | None, *, gene: str | None = None) -> bool:
    """True only for cytochrome P450 / CYP (including documented aliases like C4H, FilC)."""
    cls, _ = classify_enzyme_role(name, gene=gene)
    return cls in ("p450_cyp", "atypical_cleavage", "p450_legacy_alias")


def normalize_enzyme_for_table(name: str | None) -> str | None:
    """返回可用于数据库的单酶名；模糊名返回 None。"""
    s = (name or "").strip()
    if is_vague_enzyme_name(s):
        return None
    tok = _cyp_token_from_name(s)
    if tok:
        core = strip_species_prefix_cyp(tok)
        return core if core.startswith("CYP") else tok.upper()
    if _P450_LEGACY_ALIASES.match(s):
        return s
    return None
