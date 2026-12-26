"""Sentence-level Claim extraction for enzyme–substrate–product events.

Do not stitch character windows across paragraphs, figure legends, or
reference blocks. A Claim must be a contiguous natural sentence (optionally
plus the immediately previous sentence when the hit is pronoun-heavy).
"""

from __future__ import annotations

import re
from dataclasses import dataclass

# Catalytic verbs whose subject/object we treat as a reaction mention.
_CATALYTIC_VERB = re.compile(
    r"(?i)\b("
    r"cataly[sz]e[ds]?|convert(?:ed|s|ing)?|metaboliz(?:e|ed|es|ing)|"
    r"oxidiz(?:e|ed|es|ing)|hydroxylat(?:e|ed|es|ion)|"
    r"transform(?:ed|s|ing)?|produc(?:e|ed|es|ing)|yield(?:ed|s)|"
    r"form(?:ed|s|ing)|epoxid(?:ize|ized|ation)"
    r")\b"
)

_NEGATION_CUE = re.compile(
    r"(?i)\b("
    r"not|no|never|neither|nor|without|lack(?:s|ed|ing)?|"
    r"fail(?:s|ed|ing)?(?:\s+to)?|unable\s+to|could\s+not|cannot|can't|"
    r"did\s+not|does\s+not|was\s+not|were\s+not|"
    r"absent|inactive|unsuccessful|no\s+conversion|not\s+studied|"
    r"exception\s+of|except(?:ing)?|apart\s+from|other\s+than|"
    r"unlike|in\s+contrast\s+to"
    r")\b"
)

_EXCEPTION_OF = re.compile(
    r"(?i)(?:with\s+the\s+)?exception\s+of\s+([^,;]+?)(?:,|\s+are\b|\s+is\b|\s+was\b)"
)
_EXCEPT = re.compile(r"(?i)\bexcept(?:ing)?\s+([^,;]+?)(?:,|\s+are\b|\s+is\b)")

_PRONOUN_HEAVY = re.compile(
    r"(?i)^(it|this|these|they|the\s+enzyme|this\s+enzyme|the\s+protein)\b"
)

_HEADER_LINE = re.compile(
    r"(?i)^(www\.|https?://|scientific\s+reports|plos\s*one\s*\| |"
    r"downloaded from|copyright|creative\s+commons|all rights reserved|"
    r"correspondence|this article was submitted)"
)
_FIGURE_LINE = re.compile(r"(?i)^(figure|fig\.|table|scheme)\s*\d")
_REF_HEADING = re.compile(r"(?i)^(?:#+\s*)?(references|bibliography|literature cited)\s*$")
_PAGE_MARK = re.compile(r"(?i)^##\s*第\s*\d+\s*页")
_HYPHEN_BREAK = re.compile(r"([A-Za-z]{2,})-\s*\n\s*([a-z]{2,})")

_METHODS_PROBE = re.compile(
    r"(?i)tested with respect to (its|their) ability|were tested for (the )?ability"
)


def join_hyphen_linebreaks(text: str) -> str:
    """Restore correspond-\\ning → corresponding before sentence splitting."""
    return _HYPHEN_BREAK.sub(r"\1\2", text or "")


def collapse_ws(text: str) -> str:
    s = join_hyphen_linebreaks(text or "")
    s = s.replace("\u00ad", "")
    s = re.sub(r"[ \t]+", " ", s)
    s = re.sub(r"\n{3,}", "\n\n", s)
    return s


def isolate_body_regions(text: str) -> str:
    """Drop page headers, figure legends, and the References block."""
    raw = collapse_ws(text)
    lines = raw.splitlines()
    kept: list[str] = []
    in_refs = False
    in_legend = False
    for line in lines:
        stripped = line.strip()
        if _REF_HEADING.match(stripped):
            in_refs = True
            continue
        if in_refs:
            continue
        if _PAGE_MARK.match(stripped) or stripped.startswith("> _page_section_hint"):
            in_legend = False
            continue
        if _HEADER_LINE.match(stripped):
            continue
        if _FIGURE_LINE.match(stripped):
            in_legend = True
            continue
        if in_legend:
            # legend continues until a blank line or a new heading
            if not stripped:
                in_legend = False
            continue
        kept.append(line)
    return "\n".join(kept)


def split_natural_sentences(text: str) -> list[str]:
    """Lightweight SBD. Prefers spaCy/NLTK when installed; else regex."""
    body = isolate_body_regions(text)
    body = re.sub(r"\n+", " ", body)
    body = re.sub(r" {2,}", " ", body).strip()
    try:
        import spacy  # type: ignore

        nlp = spacy.blank("en")
        if "sentencizer" not in nlp.pipe_names:
            nlp.add_pipe("sentencizer")
        return [s.text.strip() for s in nlp(body).sents if s.text.strip()]
    except Exception:
        pass
    try:
        import nltk  # type: ignore

        return [s.strip() for s in nltk.sent_tokenize(body) if s.strip()]
    except Exception:
        pass
    parts = re.split(r"(?<=[.!?])\s+(?=[A-Z])", body)
    return [p.strip() for p in parts if len(p.strip()) >= 20]


def _mentions(hay: str, needle: str) -> bool:
    n = (needle or "").strip()
    if len(n) < 2:
        return False
    return bool(re.search(rf"(?i)(?<![A-Za-z0-9]){re.escape(n)}(?![A-Za-z0-9])", hay or ""))


def exception_names(sentence: str) -> list[str]:
    names: list[str] = []
    for rx in (_EXCEPTION_OF, _EXCEPT):
        for m in rx.finditer(sentence or ""):
            chunk = m.group(1)
            names.extend(re.findall(r"CYP[\w\d\-]+|[A-Z][A-Za-z]{2,}\d+[A-Za-z0-9\-]*", chunk))
    return names


def enzyme_is_negated(sentence: str, enzyme: str) -> bool:
    """True if the sentence denies catalysis by this enzyme."""
    s = sentence or ""
    enz = (enzyme or "").strip()
    if not enz:
        return False
    for name in exception_names(s):
        if name.lower() == enz.lower() or enz.lower() in name.lower() or name.lower() in enz.lower():
            return True
    # "no conversion of X ... CYP267A1" / "CYP267A1 ... not studied"
    window = s
    if not _mentions(window, enz):
        return False
    # local window around the enzyme mention
    m = re.search(rf"(?i){re.escape(enz)}", window)
    if not m:
        return False
    local = window[max(0, m.start() - 100) : m.end() + 160]
    no_conv = re.compile(r"(?i)no\s+conversions?")
    if no_conv.search(window) and _mentions(window, enz):
        return True
    if re.search(
        rf"(?i){re.escape(enz)}.{{0,80}}(not studied|unsuccessful|inactive|no conversions?)",
        window,
    ):
        return True
    if re.search(
        rf"(?i)(not studied|unsuccessful|no conversions?).{{0,80}}{re.escape(enz)}",
        window,
    ):
        return True
    if re.search(rf"(?i)(could not|cannot|failed to|unable to).{{0,30}}{re.escape(enz)}", window):
        return True
    if re.search(rf"(?i){re.escape(enz)}.{{0,30}}(could not|cannot|failed to|unable to)", window):
        return True
    if _NEGATION_CUE.search(local) and _CATALYTIC_VERB.search(window):
        # exception-of already handled; leftover "not convert" near enzyme
        if re.search(rf"(?i){re.escape(enz)}.{{0,40}}(not|never|fail)", local):
            return True
    return False


def looks_like_layout_stitch(sentence: str) -> bool:
    """Catch two-column / header-footer splices that are not a natural sentence."""
    s = sentence or ""
    if re.search(r"##\s", s):
        return True
    if re.search(r"(?i)metaboliz\w+.+\btarget cells\)", s):
        return True
    if re.search(r"(?i)\b(doi:|www\.plosone|scientific reports\s+\|)", s):
        return True
    # methods debris glued onto a results clause
    if _CATALYTIC_VERB.search(s) and re.search(
        r"(?i)\b(km|vmax|incubation|meCN|formic acid|calibration curve)\b", s
    ):
        if "convert" in s.lower() or "metaboliz" in s.lower():
            return True
    return False


def contiguous_in_source(source: str, claim: str) -> bool:
    """Claim must occur as a contiguous substring in cleaned source text."""
    if not source or not claim:
        return False
    if claim in source:
        return True
    compact_src = re.sub(r"\s+", " ", join_hyphen_linebreaks(source))
    compact_claim = re.sub(r"\s+", " ", join_hyphen_linebreaks(claim)).strip()
    if compact_claim and compact_claim in compact_src:
        return True
    # last resort: all whitespace removed
    bare_src = re.sub(r"\s+", "", join_hyphen_linebreaks(source)).lower()
    bare_claim = re.sub(r"\s+", "", join_hyphen_linebreaks(claim)).lower()
    return bool(bare_claim) and bare_claim in bare_src


CLAIM_LLM_SYSTEM = """你是一个严谨的生物信息学数据提取专家。请从以下文本中提取【酶】、【底物】和【产物】的催化关系。
Rules for Claim Extraction:
1. 必须原文引用（Exact Quote）：提取的 Claim 句子必须是文本中连续的、未经任何修改的原文。绝对禁止将不相邻的句子拼接，禁止自行改写。
2. 逻辑核查：如果原文明确表示某酶不能转化某底物（with the exception of, could not, fail to, no conversion 等），则该条目作废，不要提取该酶的催化信息。
3. 完整性：提供包含这些实体的完整句子（从大写字母开头到句号结束）。代词句须连带上一句，且两句必须在原文中相邻。
4. 只输出 JSON，不要总结。"""


@dataclass
class ClaimHit:
    text: str
    section_hint: str
    negated: bool
    stitched: bool
    method: str
    verbatim: bool


def extract_claim_sentence(
    source_text: str,
    enzyme: str,
    substrate: str,
    product: str = "",
    *,
    require_product: bool = False,
) -> ClaimHit | None:
    """Return one contiguous natural-sentence Claim, or None."""
    body = isolate_body_regions(source_text)
    sentences = split_natural_sentences(body)
    best: ClaimHit | None = None
    for i, sent in enumerate(sentences):
        if not _mentions(sent, enzyme):
            continue
        if not _mentions(sent, substrate):
            continue
        if require_product and product and not _mentions(sent, product):
            continue
        if enzyme_is_negated(sent, enzyme):
            continue
        if _METHODS_PROBE.search(sent) and not re.search(
            r"(?i)\b(are able to|was able to|converted|metabolized)\b", sent
        ):
            continue
        if looks_like_layout_stitch(sent):
            continue
        claim = sent
        method = "natural_sentence"
        if _PRONOUN_HEAVY.match(sent) and i > 0:
            prev = sentences[i - 1]
            glued = f"{prev} {sent}"
            # only keep if the two sentences are adjacent in the body
            if contiguous_in_source(body, glued) or contiguous_in_source(source_text, glued):
                claim = glued
                method = "natural_sentence_plus_prev"
        if looks_like_layout_stitch(claim):
            continue
        verbatim = contiguous_in_source(source_text, claim) or contiguous_in_source(body, claim)
        if not verbatim:
            continue
        if not _CATALYTIC_VERB.search(claim) and best is not None:
            continue
        hit = ClaimHit(
            text=claim,
            section_hint="",
            negated=False,
            stitched=False,
            method=method,
            verbatim=True,
        )
        if _CATALYTIC_VERB.search(claim):
            return hit
        best = hit
    return best
