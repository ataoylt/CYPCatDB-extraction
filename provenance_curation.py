"""
Provenance curation taxonomy — D1/D2/D3/R queues and failure-reason classification.

Focus: dataset truthfulness over span coverage. Rows in D1/D2/D3 should not
receive automated LLM span recovery.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

_CATALYTIC_RE = re.compile(
    r"(?i)\b(cataly[sz](?:e|es|ed|sis)|convert(?:ed|s)?|hydroxylat(?:e|es|ed|ion)|"
    r"oxid(?:ize|izes|ized|ation)|epoxidat|demethylat|carboxylat|"
    r"enzyme activity|in vitro|heterologous expression|microsomal|recombinant .{0,60} produc)"
)
_EXPRESSION_RE = re.compile(
    r"(?i)\b(transcript(?:ion)?|qpcr|qrt-pcr|rt-pcr|expression level|"
    r"upregulat|downregulat|fold change|transgenic line|promoter|"
    r"rna-seq|differentially expressed|deg\b|co-expression|transcription factor)"
)
_REVIEW_RE = re.compile(r"(?i)\b(review|综述|meta-analysis)\b")
_DEEPSEEK_EXPRESSION_HINT = re.compile(
    r"(?i)(仅提及|基因表达|表达量|转录|upregulated|transcript|expression level|"
    r"未描述.*催化|未涉及.*催化|未提供.*催化|无具体催化|pathway|biosynthetic gene)"
)

# Terminal provenance states — exclude from automated span recovery (Queue B).
NO_LLM_RECOVERY_STATUSES = frozenset(
    {
        "source_mismatch",
        "review_pending_primary",
        "quote_rejected",
        "pdf_missing",
    }
)

QUEUE_D1 = "D1"  # source_mismatch
QUEUE_D2 = "D2"  # review_only (alias of R for actionable downgrade)
QUEUE_D3 = "D3"  # hallucinated_quote
QUEUE_R = "R"  # review-derived → primary literature rebind
QUEUE_B = "B"  # recoverable span_pending


def load_deepseek_reports(provenance_dir: Path) -> dict[str, dict[str, Any]]:
    merged: dict[str, dict[str, Any]] = {}
    for path in sorted(provenance_dir.glob("span_recovery_deepseek*.json")):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        for row in data.get("rows") or []:
            rid = str(row.get("record_id") or "").strip()
            if rid:
                merged[rid] = {
                    "ok": bool(row.get("ok")),
                    "reason": str(row.get("reason") or ""),
                    "proposal": row.get("proposal") or {},
                    "source_report": path.name,
                }
    return merged


def enzyme_terms(row: dict[str, str]) -> list[str]:
    terms: list[str] = []
    for key in ("酶", "基因", "enzyme", "gene"):
        val = (row.get(key) or "").strip()
        if val and val not in terms:
            terms.append(val)
    fam = (row.get("cyp_family") or "").strip()
    if fam and fam != "Unknown" and fam not in terms:
        terms.append(fam)
    extra: list[str] = []
    for t in terms:
        m = re.search(r"(CYP\d+[A-Z]*\d*)", t, re.I)
        if m:
            core = m.group(1).upper()
            if core not in terms and core not in extra:
                extra.append(core)
    return [t for t in terms + extra if len(t) >= 3]


def compound_terms(row: dict[str, str]) -> tuple[list[str], list[str]]:
    from entity_aliases import build_entity_aliases

    aliases = build_entity_aliases(row)
    sub = [a for a in aliases.get("substrate", {}).get("aliases", []) if len(a) >= 3]
    prod = [a for a in aliases.get("product", {}).get("aliases", []) if len(a) >= 3]
    return sub, prod


def text_has_any(text: str, terms: list[str]) -> bool:
    from span_resolver import normalize_for_match

    if not text or not terms:
        return False
    norm = normalize_for_match(text)
    raw_lower = text.lower()
    for term in terms:
        t = term.strip()
        if not t:
            continue
        if t in text or t.lower() in raw_lower:
            return True
        nt = normalize_for_match(t)
        if len(nt) >= 3 and nt in norm:
            return True
    return False


def catalytic_near_enzyme(text: str, enzymes: list[str], window: int = 400) -> bool:
    from span_resolver import normalize_for_match

    norm = normalize_for_match(text)
    for term in enzymes:
        nt = normalize_for_match(term)
        if len(nt) < 3:
            continue
        pos = 0
        while True:
            idx = norm.find(nt, pos)
            if idx < 0:
                break
            snippet = norm[max(0, idx - window) : idx + len(nt) + window]
            if _CATALYTIC_RE.search(snippet):
                return True
            pos = idx + max(1, len(nt))
    return False


def expression_near_enzyme(text: str, enzymes: list[str], window: int = 350) -> bool:
    from span_resolver import normalize_for_match

    norm = normalize_for_match(text)
    for term in enzymes:
        nt = normalize_for_match(term)
        if len(nt) < 3:
            continue
        pos = 0
        while True:
            idx = norm.find(nt, pos)
            if idx < 0:
                break
            snippet = norm[max(0, idx - window) : idx + len(nt) + window]
            if _EXPRESSION_RE.search(snippet) and not _CATALYTIC_RE.search(snippet):
                return True
            pos = idx + max(1, len(nt))
    return False


def bucket_deepseek_reason(reason: str) -> str:
    r = (reason or "").strip()
    if r.startswith("not_recovered:"):
        r = r[len("not_recovered:") :]
    if r == "quote_not_in_fulltext":
        return "quote_not_in_fulltext"
    if r == "local_resolver_unresolved":
        return "local_resolver_unresolved"
    if r.startswith("section_not_primary"):
        return "section_not_primary"
    if r in ("not_found", "weak_or_empty_quote"):
        return r
    if _DEEPSEEK_EXPRESSION_HINT.search(r):
        return "deepseek_expression_or_gap"
    if "综述" in r or "review" in r.lower():
        return "deepseek_review_gap"
    if "未找到" in r or "未提及" in r or "not contain" in r.lower():
        return "deepseek_no_evidence"
    return "deepseek_other"


def is_review_row(row: dict[str, str], title: str) -> bool:
    ev = (row.get("evidence_type") or "").strip()
    if ev == "Review_summary":
        return True
    return bool(_REVIEW_RE.search(title))


def screen_row(
    row: dict[str, str],
    md_text: str,
    ds: dict[str, Any] | None,
    *,
    gate_ok: bool | None = None,
) -> dict[str, str]:
    """
    Classify a Gold gate-fail row into curation queue + provenance labels.

    Returns keys: curation_queue, provenance_status, provenance_failure_reason,
    recommended_action, queue_priority, plus diagnostic flags.
    """
    if gate_ok is None:
        from span_resolver import gold_span_gate

        gate_ok, gate_reason = gold_span_gate(row)
    else:
        gate_reason = ""

    if gate_ok:
        return {
            "curation_queue": "",
            "provenance_status": "verified",
            "provenance_failure_reason": "ok",
            "recommended_action": "none",
            "queue_priority": "0.0000",
            "screen_confidence": "high",
        }

    enzymes = enzyme_terms(row)
    subs, prods = compound_terms(row)
    title = (row.get("文献标题") or "").strip()
    enzyme_hit = _text_has_any(md_text, enzymes) if md_text else False
    sub_hit = _text_has_any(md_text, subs) if md_text else False
    prod_hit = _text_has_any(md_text, prods) if md_text else False
    catalytic_near = _catalytic_near_enzyme(md_text, enzymes) if md_text and enzyme_hit else False
    expression_near = _expression_near_enzyme(md_text, enzymes) if md_text and enzyme_hit else False
    review_row = is_review_row(row, title)

    ds_reason = (ds or {}).get("reason", "")
    ds_bucket = bucket_deepseek_reason(ds_reason) if ds else "no_deepseek_report"

    # D3 — hallucinated quote (highest priority to stop LLM retries)
    if ds_bucket == "quote_not_in_fulltext":
        return _result(
            QUEUE_D3,
            "quote_rejected",
            "quote_not_in_fulltext",
            "reject_do_not_retry_llm",
            9.5,
            enzyme_hit,
            sub_hit,
            prod_hit,
            catalytic_near,
            expression_near,
            review_row,
            ds_bucket,
            ds_reason,
            ds,
        )

    # R / D2 — review without primary quote
    if review_row or ds_bucket == "deepseek_review_gap":
        return _result(
            QUEUE_R,
            "review_pending_primary",
            "review_without_quote",
            "parse_references_bind_primary_pmid",
            8.0,
            enzyme_hit,
            sub_hit,
            prod_hit,
            catalytic_near,
            expression_near,
            review_row,
            ds_bucket,
            ds_reason,
            ds,
        )

    if not md_text:
        return _result(
            QUEUE_D1,
            "pdf_missing",
            "pdf_missing",
            "acquire_pdf_or_exclude",
            7.0,
            enzyme_hit,
            sub_hit,
            prod_hit,
            catalytic_near,
            expression_near,
            review_row,
            ds_bucket,
            ds_reason,
            ds,
        )

    if not enzyme_hit:
        return _result(
            QUEUE_D1,
            "source_mismatch",
            "source_mismatch",
            "rebind_pmid_not_quote",
            10.0,
            enzyme_hit,
            sub_hit,
            prod_hit,
            catalytic_near,
            expression_near,
            review_row,
            ds_bucket,
            ds_reason,
            ds,
        )

    if expression_near and not catalytic_near and not (sub_hit and prod_hit):
        return _result(
            QUEUE_D1,
            "source_mismatch",
            "expression_regulation_only",
            "downgrade_or_rebind_primary_lit",
            9.0,
            enzyme_hit,
            sub_hit,
            prod_hit,
            catalytic_near,
            expression_near,
            review_row,
            ds_bucket,
            ds_reason,
            ds,
        )

    if enzyme_hit and (not sub_hit or not prod_hit):
        return _result(
            QUEUE_D1,
            "source_mismatch",
            "entity_not_found",
            "rebind_pmid_or_manual",
            8.5,
            enzyme_hit,
            sub_hit,
            prod_hit,
            catalytic_near,
            expression_near,
            review_row,
            ds_bucket,
            ds_reason,
            ds,
        )

    if enzyme_hit and sub_hit and prod_hit and catalytic_near:
        return _result(
            QUEUE_B,
            "span_pending",
            "ambiguous_span",
            "pmid_cluster_manual_curation",
            3.0,
            enzyme_hit,
            sub_hit,
            prod_hit,
            catalytic_near,
            expression_near,
            review_row,
            ds_bucket,
            ds_reason,
            ds,
            confidence="medium",
        )

    if ds_bucket in ("deepseek_expression_or_gap", "deepseek_no_evidence"):
        return _result(
            QUEUE_D1,
            "source_mismatch",
            "source_mismatch",
            "rebind_pmid_not_quote",
            8.0,
            enzyme_hit,
            sub_hit,
            prod_hit,
            catalytic_near,
            expression_near,
            review_row,
            ds_bucket,
            ds_reason,
            ds,
        )

    return _result(
        QUEUE_D1,
        "source_mismatch",
        "source_mismatch",
        "rebind_pmid_or_exclude",
        6.0,
        enzyme_hit,
        sub_hit,
        prod_hit,
        catalytic_near,
        expression_near,
        review_row,
        ds_bucket,
        ds_reason,
        ds,
        confidence="low",
    )


def _text_has_any(text: str, terms: list[str]) -> bool:
    return text_has_any(text, terms)


def _catalytic_near_enzyme(text: str, enzymes: list[str], window: int = 400) -> bool:
    return catalytic_near_enzyme(text, enzymes, window)


def _expression_near_enzyme(text: str, enzymes: list[str], window: int = 350) -> bool:
    return expression_near_enzyme(text, enzymes, window)


def _result(
    queue: str,
    prov_status: str,
    failure: str,
    action: str,
    priority: float,
    enzyme_hit: bool,
    sub_hit: bool,
    prod_hit: bool,
    catalytic_near: bool,
    expression_near: bool,
    review_row: bool,
    ds_bucket: str,
    ds_reason: str,
    ds: dict[str, Any] | None,
    *,
    confidence: str = "high",
) -> dict[str, str]:
    proposal = (ds or {}).get("proposal") or {}
    return {
        "curation_queue": queue,
        "provenance_status": prov_status,
        "provenance_failure_reason": failure,
        "recommended_action": action,
        "queue_priority": f"{priority:.4f}",
        "screen_confidence": confidence,
        "enzyme_in_md": "Y" if enzyme_hit else "N",
        "substrate_in_md": "Y" if sub_hit else "N",
        "product_in_md": "Y" if prod_hit else "N",
        "catalytic_near_enzyme": "Y" if catalytic_near else "N",
        "expression_only_near_enzyme": "Y" if expression_near else "N",
        "review_title": "Y" if review_row else "N",
        "deepseek_bucket": ds_bucket,
        "deepseek_found": "Y" if proposal.get("found") else "N",
        "deepseek_reason_short": (ds_reason[:240] if ds_reason else ""),
        "deepseek_report": (ds or {}).get("source_report", ""),
    }


def load_md_text(row: dict[str, str], repo_root: Path) -> tuple[str, Path | None]:
    from span_resolver import resolve_md_path

    pmid = str(row.get("PubMed_ID") or "").strip()
    sf = str(row.get("source_file") or "").strip()
    md_path = resolve_md_path(repo_root, sf, pmid)
    if md_path is None or not md_path.is_file():
        return "", None
    return md_path.read_text(encoding="utf-8", errors="ignore"), md_path
