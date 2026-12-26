"""
Evidence span resolver (v3) — anchor every extracted record to verbatim source text.

Resolves LLM summaries / quote hints against literature_from_pdf/*.md artifacts.
Applies to all tiers (Gold, Silver, Bronze, quarantine); tier gates are separate.
"""

from __future__ import annotations

import hashlib
import re
import unicodedata
from collections import Counter
from dataclasses import asdict, dataclass, field
from difflib import SequenceMatcher
from pathlib import Path
from typing import Any

from entity_aliases import aliases_to_json, build_entity_aliases, score_entity_match_in_sentence
from evidence_infrastructure import attach_infrastructure_fields

SEGMENTATION_VERSION = "seg_v1.0"

SECTION_NAMES = (
    "Abstract",
    "Introduction",
    "Results",
    "Discussion",
    "Materials and Methods",
    "Data Availability",
    "Unknown",
)

SPAN_MATCH_METHODS = (
    "exact",
    "fuzzy",
    "llm_quote",
    "human_curated",
    "api_inference",
    "unresolved",
)

PROVENANCE_COLS = (
    "evidence_span",
    "evidence_start",
    "evidence_end",
    "section_name",
    "paragraph_id",
    "sentence_id",
    "source_sha256",
    "source_artifact_path",
    "span_match_method",
    "segmentation_version",
)

_RESULTS_KEYWORDS = re.compile(
    r"(?i)\b(biochemical characterization|activity assay|kinetic|enzyme assay|"
    r"in vitro|heterologous expression|microsomal|recombinant .{0,40} converted)\b"
)
_METHODS_KEYWORDS = re.compile(
    r"(?i)\b(materials and methods|experimental procedures|plasmid construction|"
    r"cloning and sequence|heterologous expression in)\b"
)


def _infer_section_from_paragraph(paragraph_text: str, fallback: str = "Unknown") -> str:
    if _METHODS_KEYWORDS.search(paragraph_text):
        return "Materials and Methods"
    if _RESULTS_KEYWORDS.search(paragraph_text):
        return "Results"
    head = paragraph_text[:400]
    m = _SECTION_LINE_RE.match(paragraph_text.strip().splitlines()[0].strip())
    if m:
        return normalize_section_name(m.group(1))
    if _RESULTS_KEYWORDS.search(head) or _METHODS_KEYWORDS.search(head):
        return "Results" if _RESULTS_KEYWORDS.search(head) else "Materials and Methods"
    return fallback


_SECTION_LINE_RE = re.compile(
    r"(?i)^(?:#+\s*)?(abstract|introduction|results(?:\s+and\s+discussion)?|discussion|"
    r"materials\s+and\s+methods|experimental\s+procedures|data\s+availability)\b"
)
_CONVERTED_RE = re.compile(
    r"(?i)(?:recombinant\s+)?[\w\d]+.*?\bconverted\b.+?\bto\b.+?(?:[.;]|$)"
)
_REASONING_RE = re.compile(r"reasoning\s*:\s*[^;]+", re.I)
_JUNK_PREFIX_RE = re.compile(r"^(?:ation|ization|ion|ysis|other)\s*;\s*", re.I)

GREEK = {
    "α": "alpha",
    "β": "beta",
    "γ": "gamma",
    "δ": "delta",
    "ε": "epsilon",
    "ζ": "zeta",
    "η": "eta",
    "θ": "theta",
    "κ": "kappa",
    "λ": "lambda",
    "μ": "mu",
    "ν": "nu",
    "ξ": "xi",
    "π": "pi",
    "ρ": "rho",
    "σ": "sigma",
    "τ": "tau",
    "φ": "phi",
    "χ": "chi",
    "ω": "omega",
}


@dataclass
class SentenceSpan:
    sentence_id: int
    text: str
    start: int
    end: int


@dataclass
class ParagraphSpan:
    paragraph_id: int
    text: str
    start: int
    end: int
    section_name: str
    sentences: list[SentenceSpan] = field(default_factory=list)


@dataclass
class DocumentIndex:
    path: Path
    text: str
    sha256: str
    paragraphs: list[ParagraphSpan]
    segmentation_version: str = SEGMENTATION_VERSION


@dataclass
class EvidenceSpanResult:
    evidence_span: str = ""
    evidence_start: int | None = None
    evidence_end: int | None = None
    section_name: str = "Unknown"
    paragraph_id: int | None = None
    sentence_id: int | None = None
    source_sha256: str = ""
    source_artifact_path: str = ""
    span_match_method: str = "unresolved"
    segmentation_version: str = SEGMENTATION_VERSION

    def as_row_fields(self) -> dict[str, str]:
        out: dict[str, str] = {
            "evidence_span": self.evidence_span,
            "evidence_start": "" if self.evidence_start is None else str(self.evidence_start),
            "evidence_end": "" if self.evidence_end is None else str(self.evidence_end),
            "section_name": self.section_name,
            "paragraph_id": "" if self.paragraph_id is None else str(self.paragraph_id),
            "sentence_id": "" if self.sentence_id is None else str(self.sentence_id),
            "source_sha256": self.source_sha256,
            "source_artifact_path": self.source_artifact_path,
            "span_match_method": self.span_match_method,
            "segmentation_version": self.segmentation_version,
        }
        return out

    def validate_slice(self) -> bool:
        if not self.evidence_span or self.evidence_start is None or self.evidence_end is None:
            return False
        if not self.source_artifact_path:
            return False
        try:
            text = Path(self.source_artifact_path).read_text(encoding="utf-8")
        except OSError:
            return False
        return text[self.evidence_start : self.evidence_end] == self.evidence_span


def normalize_section_name(raw: str) -> str:
    s = (raw or "").strip()
    if not s:
        return "Unknown"
    key = re.sub(r"\s+", " ", s).strip().lower()
    aliases = {
        "abstract": "Abstract",
        "introduction": "Introduction",
        "results": "Results",
        "results and discussion": "Results",
        "discussion": "Discussion",
        "materials and methods": "Materials and Methods",
        "methods": "Materials and Methods",
        "experimental procedures": "Materials and Methods",
        "data availability": "Data Availability",
        "unknown": "Unknown",
    }
    return aliases.get(key, "Unknown")


def normalize_for_match(text: str) -> str:
    s = unicodedata.normalize("NFKC", text or "")
    s = s.lower()
    for k, v in GREEK.items():
        s = s.replace(k, f" {v} ")
    s = s.replace("–", "-").replace("—", "-").replace("−", "-")
    s = re.sub(r"['`´′]", "", s)
    s = re.sub(r"[^a-z0-9]+", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def default_md_dir(repo_root: Path) -> Path:
    return repo_root / "output" / "literature_from_pdf"


def _norm_path_str(raw: str) -> str:
    return (raw or "").strip().strip('"').replace("\\", "/")


def _doi_stem(raw: str) -> str:
    s = (raw or "").strip()
    if not s:
        return ""
    if "DOI:" in s.upper():
        s = re.split(r"(?i)DOI:\s*", s, maxsplit=1)[-1]
        s = s.split(";")[0].strip()
    s = s.replace("https://doi.org/", "").replace("http://doi.org/", "")
    s = s.replace("doi.org/", "")
    return s.replace("/", "_")


def resolve_md_path(
    repo_root: Path,
    source_file: str = "",
    pubmed_id: str = "",
    row: dict[str, Any] | None = None,
) -> Path | None:
    """Locate literature_from_pdf/*.md from a CSV row or filename.

    Accepts ``source_file``, ``PDF文件名``, DOI-style stems (slash or underscore),
    and explicit ``对应Markdown路径`` / ``source_artifact_path``.
    """
    md_dir = default_md_dir(repo_root)
    row = row or {}

    for key in (
        "对应Markdown路径",
        "source_artifact_path",
        "markdown_path",
        "md_path",
    ):
        raw = _norm_path_str(str(row.get(key) or ""))
        if not raw.lower().endswith(".md"):
            continue
        p = Path(raw).expanduser()
        if not p.is_absolute():
            p = (repo_root / p).resolve()
        if p.is_file():
            return p

    stems: list[str] = []
    fields = [
        source_file,
        pubmed_id,
        str(row.get("source_file") or ""),
        str(row.get("PDF文件名") or ""),
        str(row.get("pdf") or ""),
        str(row.get("PubMed_ID") or ""),
        str(row.get("文献ID") or ""),
    ]
    for raw in fields:
        raw = _norm_path_str(raw)
        if not raw:
            continue
        name = Path(raw).name
        if name.lower().endswith(".pdf") or name.lower().endswith(".md"):
            stems.append(Path(name).stem)
        else:
            stems.append(name)
        doi = _doi_stem(raw)
        if doi:
            stems.append(doi)
            stems.append(doi.replace("_", "-"))

    seen: set[str] = set()
    for stem in stems:
        stem = stem.replace(" ", "_")[:180]
        if not stem or stem in seen:
            continue
        seen.add(stem)
        path = md_dir / f"{stem}.md"
        if path.is_file():
            return path
    return None


def _split_sentences(paragraph: str, base_offset: int) -> list[SentenceSpan]:
    parts = re.split(r"(?<=[.!?])\s+", paragraph.strip())
    sentences: list[SentenceSpan] = []
    cursor = base_offset
    for idx, part in enumerate(parts):
        part = part.strip()
        if not part:
            continue
        start = paragraph.find(part, cursor - base_offset) + base_offset
        if start < base_offset:
            start = cursor
        end = start + len(part)
        sentences.append(SentenceSpan(sentence_id=idx, text=part, start=start, end=end))
        cursor = end + 1
    if not sentences and paragraph.strip():
        start = base_offset
        end = start + len(paragraph.strip())
        sentences.append(SentenceSpan(sentence_id=0, text=paragraph.strip(), start=start, end=end))
    return sentences


def _detect_section_at_offset(text: str, offset: int) -> str:
    head = text[: max(0, offset)]
    current = "Unknown"
    for line in head.splitlines():
        m = _SECTION_LINE_RE.match(line.strip())
        if m:
            current = normalize_section_name(m.group(1))
    return current


def build_document_index(md_path: Path) -> DocumentIndex:
    text = md_path.read_text(encoding="utf-8")
    paragraphs: list[ParagraphSpan] = []
    cursor = 0
    section = "Unknown"
    for para_id, block in enumerate(re.split(r"\n\s*\n", text)):
        if not block.strip():
            cursor += len(block) + 2
            continue
        start = text.find(block, cursor)
        if start < 0:
            start = cursor
        end = start + len(block)
        first_line = block.strip().splitlines()[0].strip()
        m = _SECTION_LINE_RE.match(first_line)
        if m:
            section = normalize_section_name(m.group(1))
        else:
            section = _infer_section_from_paragraph(block, fallback=section)
        sentences = _split_sentences(block, start)
        paragraphs.append(
            ParagraphSpan(
                paragraph_id=para_id,
                text=block,
                start=start,
                end=end,
                section_name=section,
                sentences=sentences,
            )
        )
        cursor = end + 2
    return DocumentIndex(
        path=md_path,
        text=text,
        sha256=sha256_text(text),
        paragraphs=paragraphs,
    )


_INDEX_CACHE: dict[str, DocumentIndex] = {}


def get_document_index(md_path: Path) -> DocumentIndex:
    key = str(md_path.resolve())
    cached = _INDEX_CACHE.get(key)
    if cached is not None:
        return cached
    idx = build_document_index(md_path)
    _INDEX_CACHE[key] = idx
    return idx


def clear_document_index_cache() -> None:
    """Clear MD index cache after literature_from_pdf/*.md regeneration."""
    _INDEX_CACHE.clear()


def _clean_ai_notes(ai_notes: str) -> str:
    s = (ai_notes or "").strip()
    while _JUNK_PREFIX_RE.search(s):
        s = _JUNK_PREFIX_RE.sub("", s, count=1).strip()
    s = _REASONING_RE.sub("", s).strip(" ;")
    return s


def build_quote_hints(row: dict[str, Any]) -> list[str]:
    hints: list[str] = []
    for key in ("supporting_sentence", "quote_hint", "evidence_claim"):
        val = (row.get(key) or "").strip()
        if val:
            hints.append(val)

    quote_hint = (row.get("quote_hint") or "").strip()
    if quote_hint and quote_hint not in hints:
        hints.append(quote_hint)

    ai = _clean_ai_notes(str(row.get("ai_notes") or ""))
    for m in _CONVERTED_RE.finditer(ai):
        hints.append(m.group(0).strip(" ;."))

    enzyme = str(row.get("酶") or row.get("enzyme") or "").strip()
    substrate = str(row.get("底物") or row.get("substrate") or "").strip()
    product = str(row.get("产物") or row.get("product") or "").strip()
    if enzyme and substrate and product:
        hints.append(f"{enzyme} converted {substrate} to {product}")
        hints.append(f"converted {substrate} to {product}")

    # de-dup preserving order
    seen: set[str] = set()
    out: list[str] = []
    for h in hints:
        h = h.strip()
        if not h or h in seen:
            continue
        seen.add(h)
        out.append(h)
    return out


def _score_hint_against_sentence(hint: str, sentence: str) -> float:
    h = normalize_for_match(hint)
    s = normalize_for_match(sentence)
    if not h or not s:
        return 0.0
    if h in s:
        return 1.0
    return SequenceMatcher(None, h, s).ratio()


def _sentence_mentions_compound(sentence: str, name: str) -> bool:
    if not name:
        return False
    s = normalize_for_match(sentence)
    n = normalize_for_match(name)
    if not n:
        return False
    if n in s:
        return True
    # allow truncated chemical names in noisy PDF text
    tokens = [t for t in n.split() if len(t) >= 5]
    return sum(1 for t in tokens if t in s) >= max(1, len(tokens) - 1)


_CATALYTIC_CLAIM_RE = re.compile(
    r"(?i)\b("
    r"convert(?:ed|s|ing)?|"
    r"oxidiz(?:e|ed|es|ation)|"
    r"hydroxylat(?:e|ed|es|ion)|"
    r"cataly(?:ze|sed|zes|sis|tic\s+activity)|"
    r"form(?:ed|ation)\b|"
    r"transform(?:ed|s|ation)?|"
    r"metaboliz(?:e|ed|es)|"
    r"yield(?:ed|s)\b|"
    r"biosynthesiz(?:e|ed|es)"
    r")\b"
)
_INTRO_REVIEW_JUNK_RE = re.compile(
    r"(?i)\b(previously\s+reported|it\s+has\s+been\s+shown|for\s+example|"
    r"in\s+(?:arabidopsis|glycine|vitis|solanum|epimedium)\b|"
    r"data\s+sources|materials\s+and\s+methods|specialty\s+section|"
    r"\*correspondence|edited\s+by|reviewed\s+by)\b"
)


def _reaction_sentence_score(sentence: str, row: dict[str, Any]) -> float:
    """Score candidate claim sentence. Hard gate: enzyme + substrate + product + catalytic verb."""
    import json

    enzyme = str(row.get("酶") or row.get("enzyme") or "").strip()
    substrate = str(row.get("底物") or row.get("substrate") or "").strip()
    product = str(row.get("产物") or row.get("product") or "").strip()
    if not substrate or not product or not enzyme:
        return 0.0

    # Enzyme must appear (reject figure-legend / methods co-occurrence without enzyme).
    if not _sentence_mentions_compound(sentence, enzyme):
        return 0.0
    if not (
        _sentence_mentions_compound(sentence, substrate)
        and _sentence_mentions_compound(sentence, product)
    ):
        return 0.0
    if not _CATALYTIC_CLAIM_RE.search(sentence):
        return 0.0
    if _INTRO_REVIEW_JUNK_RE.search(sentence) and len(sentence) < 280:
        return 0.0

    raw_aliases = (row.get("entity_aliases") or "").strip()
    if raw_aliases:
        try:
            entity_aliases = json.loads(raw_aliases)
        except json.JSONDecodeError:
            entity_aliases = build_entity_aliases(row)
    else:
        entity_aliases = build_entity_aliases(row)

    alias_score = score_entity_match_in_sentence(sentence, entity_aliases)
    base = 0.7 if alias_score >= 1.0 else 0.62
    score = base + 0.18  # catalytic verb already required
    if len(sentence) > 700:
        score -= 0.08
    return min(score, 0.98)


def _pick_reaction_cooccurrence_sentence(
    doc: DocumentIndex,
    row: dict[str, Any],
    preferred_section: str,
) -> tuple[SentenceSpan, ParagraphSpan, float] | None:
    pref = normalize_section_name(preferred_section)
    best: tuple[SentenceSpan, ParagraphSpan, float] | None = None
    for para in doc.paragraphs:
        section = para.section_name or "Unknown"
        # Prefer Results / Methods; ban Introduction/Abstract for functional claims
        # unless the paper itself is a review.
        ev = str(row.get("evidence_type") or row.get("证据类型") or "").strip()
        if section in ("Introduction", "Abstract") and ev not in ("Review_summary",):
            continue
        section_bonus = 0.0
        if section == "Results":
            section_bonus = 0.12
        elif pref != "Unknown" and section == pref:
            section_bonus = 0.08
        elif section == "Materials and Methods":
            section_bonus = 0.02
        elif section == "Discussion":
            section_bonus = -0.05
        for sent in para.sentences:
            score = _reaction_sentence_score(sent.text, row) + section_bonus
            if score < 0.75:
                continue
            if best is None or score > best[2]:
                best = (sent, para, score)
    return best


def _pick_best_sentence(
    doc: DocumentIndex,
    hints: list[str],
    preferred_section: str,
) -> tuple[SentenceSpan, ParagraphSpan, float, str] | None:
    best: tuple[SentenceSpan, ParagraphSpan, float, str] | None = None
    pref = normalize_section_name(preferred_section)
    for para in doc.paragraphs:
        section_bonus = 0.05 if pref != "Unknown" and para.section_name == pref else 0.0
        for sent in para.sentences:
            for hint in hints:
                score = _score_hint_against_sentence(hint, sent.text) + section_bonus
                method = "exact" if score >= 0.99 else "fuzzy"
                if best is None or score > best[2]:
                    best = (sent, para, score, method)
    if best and best[2] >= 0.72:
        return best
    return None


def _refine_section_for_span(doc: DocumentIndex, result: EvidenceSpanResult) -> None:
    if result.evidence_start is None:
        return
    start = result.evidence_start
    for para in doc.paragraphs:
        if para.start <= start < para.end:
            result.section_name = _infer_section_from_paragraph(para.text, fallback=para.section_name)
            result.paragraph_id = para.paragraph_id
            for sent in para.sentences:
                if sent.start <= start < sent.end:
                    result.sentence_id = sent.sentence_id
                    break
            return
    result.section_name = _detect_section_at_offset(doc.text, start)


def _find_exact_span(doc: DocumentIndex, hint: str) -> tuple[int, int, str] | None:
    raw = hint.strip()
    if not raw:
        return None
    pos = doc.text.find(raw)
    if pos >= 0:
        return pos, pos + len(raw), raw
    norm_hint = normalize_for_match(raw)
    if not norm_hint:
        return None
    # sliding window over sentences only (keeps spans sentence-aligned)
    for para in doc.paragraphs:
        for sent in para.sentences:
            if normalize_for_match(sent.text) == norm_hint or norm_hint in normalize_for_match(sent.text):
                return sent.start, sent.end, doc.text[sent.start : sent.end]
    return None


def resolve_evidence_span(
    row: dict[str, Any],
    *,
    repo_root: Path,
    md_path: Path | None = None,
) -> EvidenceSpanResult:
    """Resolve provenance for one pipeline row (any tier)."""
    result = EvidenceSpanResult()
    row["entity_aliases"] = aliases_to_json(row)
    result.section_name = normalize_section_name(
        str(row.get("section_name") or row.get("text_section") or "")
    )

    source_file = str(row.get("source_file") or "").strip()
    pubmed_id = str(row.get("PubMed_ID") or row.get("pubmed_id") or row.get("source_pmid") or "").strip()
    if md_path is None:
        md_path = resolve_md_path(repo_root, source_file, pubmed_id, row=row)
    if md_path is None or not md_path.is_file():
        result.span_match_method = "unresolved"
        return result

    doc = get_document_index(md_path)
    result.source_sha256 = doc.sha256
    result.source_artifact_path = str(md_path.resolve())

    if (row.get("span_match_method") or "").strip() == "human_curated":
        span = str(row.get("evidence_span") or "").strip()
        start = row.get("evidence_start")
        end = row.get("evidence_end")
        if span and start not in (None, "") and end not in (None, ""):
            result.evidence_span = span
            result.evidence_start = int(start)
            result.evidence_end = int(end)
            result.span_match_method = "human_curated"
            result.paragraph_id = int(row["paragraph_id"]) if row.get("paragraph_id") else None
            result.sentence_id = int(row["sentence_id"]) if row.get("sentence_id") else None
            return result

    hints = build_quote_hints(row)
    preferred_section = result.section_name

    for hint in hints:
        exact = _find_exact_span(doc, hint)
        if exact:
            start, end, span_text = exact
            result.evidence_span = span_text
            result.evidence_start = start
            result.evidence_end = end
            result.span_match_method = "llm_quote" if row.get("quote_hint") else "exact"
            result.section_name = _detect_section_at_offset(doc.text, start)
            for para in doc.paragraphs:
                if para.start <= start < para.end:
                    result.paragraph_id = para.paragraph_id
                    for sent in para.sentences:
                        if sent.start <= start < sent.end:
                            result.sentence_id = sent.sentence_id
                            break
                    break
            _refine_section_for_span(doc, result)
            return result

    # Fuzzy quote matching alone is not enough for aligned provenance.
    # Prefer reaction claim co-occurrence (enzyme + substrate + product + catalytic verb).
    cooccur = _pick_reaction_cooccurrence_sentence(doc, row, preferred_section)
    if cooccur:
        sent, para, _score = cooccur
        result.evidence_span = doc.text[sent.start : sent.end]
        result.evidence_start = sent.start
        result.evidence_end = sent.end
        result.section_name = para.section_name or _detect_section_at_offset(doc.text, sent.start)
        result.paragraph_id = para.paragraph_id
        result.sentence_id = sent.sentence_id
        result.span_match_method = "compound_sentence"
        _refine_section_for_span(doc, result)
        return result

    picked = _pick_best_sentence(doc, hints, preferred_section)
    if picked:
        sent, para, score, method = picked
        # Only accept fuzzy/exact hint hits if they also pass the hard claim gate.
        if _reaction_sentence_score(sent.text, row) >= 0.75:
            result.evidence_span = doc.text[sent.start : sent.end]
            result.evidence_start = sent.start
            result.evidence_end = sent.end
            result.section_name = para.section_name or _detect_section_at_offset(doc.text, sent.start)
            result.paragraph_id = para.paragraph_id
            result.sentence_id = sent.sentence_id
            result.span_match_method = method
            _refine_section_for_span(doc, result)
            return result

    result.span_match_method = "unresolved"
    return result


def attach_evidence_span(row: dict[str, Any], *, repo_root: Path) -> dict[str, Any]:
    """Mutate row in place with v3 provenance + infrastructure columns; returns row."""
    resolved = resolve_evidence_span(row, repo_root=repo_root)
    row.update(resolved.as_row_fields())
    if resolved.section_name != "Unknown":
        row["section_name"] = resolved.section_name
        row["text_section"] = resolved.section_name
    attach_infrastructure_fields(row)
    return row


def empty_provenance_fields() -> dict[str, str]:
    return EvidenceSpanResult().as_row_fields()


def result_to_dict(result: EvidenceSpanResult) -> dict[str, Any]:
    return asdict(result)


def is_span_resolved(row: dict[str, Any]) -> bool:
    method = (row.get("span_match_method") or "unresolved").strip()
    span = (row.get("evidence_span") or "").strip()
    return bool(span) and method != "unresolved"


def validate_span_slice(row: dict[str, Any]) -> bool:
    span = (row.get("evidence_span") or "").strip()
    start_raw = row.get("evidence_start")
    end_raw = row.get("evidence_end")
    path = (row.get("source_artifact_path") or "").strip()
    if not span or not path or start_raw in (None, "") or end_raw in (None, ""):
        return False
    try:
        start = int(start_raw)
        end = int(end_raw)
    except (TypeError, ValueError):
        return False
    try:
        text = Path(path).read_text(encoding="utf-8")
    except OSError:
        return False
    return text[start:end] == span


def gold_span_gate(
    row: dict[str, Any],
    *,
    require_direct_evidence_section: bool = True,
) -> tuple[bool, str]:
    """
    Gold-tier span validation.

    Uses evidence_status when present; falls back to span field checks.
    """
    status = (row.get("evidence_status") or "").strip()
    if status in (
        "rejected",
        "missing_source",
        "conflict",
        "pathway_inferred",
        "no_direct_evidence",
        "unresolved",
    ):
        return False, f"evidence_status:{status}"
    if status in ("pending", "retrieved_span"):
        return False, "evidence_status:pending"

    if not is_span_resolved(row):
        return False, "span_unresolved"
    if not validate_span_slice(row):
        return False, "span_slice_mismatch"
    if not (row.get("evidence_span_hash") or "").strip():
        return False, "missing_span_hash"

    ev = (row.get("evidence_type") or row.get("证据") or "").strip()
    section = normalize_section_name(str(row.get("section_name") or row.get("text_section") or ""))
    attribution = (row.get("evidence_attribution") or "").strip().lower()

    # Review-cited verbatim spans: allow Discussion/Introduction if span is grounded.
    if ev == "Review_summary" or attribution == "review_cited":
        return True, "ok"

    if ev in ("In vitro", "In vivo") and require_direct_evidence_section:
        if section in ("Unknown", "Introduction", "Discussion"):
            return False, f"section_not_primary:{section}"
    return True, "ok"


def stratified_span_report(rows: list[dict[str, Any]]) -> dict[str, object]:
    """Build tier / evidence_type stratified resolution stats."""

    def _tier(r: dict[str, Any]) -> str:
        return (r.get("gold_tier") or r.get("data_tier") or "unknown").strip() or "unknown"

    def _evidence(r: dict[str, Any]) -> str:
        return (r.get("evidence_type") or r.get("证据") or "unknown").strip() or "unknown"

    def _bucket_stats(subset: list[dict[str, Any]]) -> dict[str, object]:
        total = len(subset)
        resolved = sum(1 for r in subset if is_span_resolved(r))
        gold_ok = sum(1 for r in subset if gold_span_gate(r)[0])
        methods: Counter[str] = Counter((r.get("span_match_method") or "unresolved") for r in subset)
        return {
            "total": total,
            "resolved": resolved,
            "resolved_rate": round(resolved / total, 4) if total else 0.0,
            "gold_span_pass": gold_ok,
            "gold_span_pass_rate": round(gold_ok / total, 4) if total else 0.0,
            "span_match_method": dict(methods),
        }

    tiers = sorted({_tier(r) for r in rows})
    evidences = sorted({_evidence(r) for r in rows})

    by_tier = {tier: _bucket_stats([r for r in rows if _tier(r) == tier]) for tier in tiers}
    by_evidence_type = {
        ev: _bucket_stats([r for r in rows if _evidence(r) == ev]) for ev in evidences
    }

    cross: dict[str, dict[str, dict[str, object]]] = {}
    for tier in tiers:
        cross[tier] = {}
        for ev in evidences:
            subset = [r for r in rows if _tier(r) == tier and _evidence(r) == ev]
            if subset:
                cross[tier][ev] = _bucket_stats(subset)

    gold_failures: list[dict[str, str]] = []
    for r in rows:
        tier = _tier(r).lower()
        if tier != "gold":
            continue
        ok, reason = gold_span_gate(r)
        if not ok:
            gold_failures.append(
                {
                    "记录ID": (r.get("记录ID") or "")[:32],
                    "酶": (r.get("酶") or "")[:64],
                    "底物": (r.get("底物") or "")[:64],
                    "产物": (r.get("产物") or "")[:64],
                    "evidence_type": _evidence(r),
                    "section_name": (r.get("section_name") or "")[:32],
                    "span_match_method": (r.get("span_match_method") or "")[:24],
                    "reason": reason,
                }
            )

    return {
        "by_tier": by_tier,
        "by_evidence_type": by_evidence_type,
        "cross_tier_evidence_type": cross,
        "gold_span_failures": gold_failures[:200],
        "gold_span_failure_count": len(gold_failures),
    }
