"""
PCYPCatDB sequence evidence layers for data freeze / Gold gating.

Confidence ladder (publication):
  SEQ_T1   — literature accession or curated DB sequence (UniProt / GenBank / local FASTA)
  SEQ_T2   — NCBI species/family reverse search, validated
  SEQ_T3   — family-level inference (supplement only; NOT Gold)
  SEQ_NONE — unresolved or non-viable sequence
"""

from __future__ import annotations

import re
from typing import Any

# Minimum AA length to count as a usable CYP-like sequence (partial OK).
MIN_SEQ_AA = 50

_SOURCE_CONFIDENCE: dict[str, str] = {
    "tier1_ncbi_accession": "SEQ_T1",
    "tier1_uniprot_accession": "SEQ_T1",
    "literature_accession_fetch": "SEQ_T1",
    "uniprot": "SEQ_T1",
    "uniprot_accession": "SEQ_T1",
    "uniprot_search": "SEQ_T1",
    "ncbi_genbank": "SEQ_T1",
    "tier2_ncbi_reverse": "SEQ_T2",
    "inferred": "SEQ_T3",
}

_SOURCE_RETRIEVAL: dict[str, str] = {
    "tier1_ncbi_accession": "pdf_accession_ncbi",
    "tier1_uniprot_accession": "pdf_accession_uniprot",
    "literature_accession_fetch": "literature_accession",
    "uniprot": "uniprot_api",
    "uniprot_accession": "uniprot_accession",
    "uniprot_search": "uniprot_search",
    "ncbi_genbank": "ncbi_genbank",
    "tier2_ncbi_reverse": "ncbi_reverse_name_organism",
    "inferred": "uniprot_family_inference",
}

_TIER_LABEL: dict[str, str] = {
    "SEQ_T1": "Tier1 / curated accession or DB",
    "SEQ_T2": "Tier2 NCBI reverse",
    "SEQ_T3": "Tier3 family inference",
    "SEQ_NONE": "unresolved",
}


def fasta_sequence(raw: str | None) -> str:
    if not raw:
        return ""
    lines: list[str] = []
    for line in str(raw).replace("\r", "").split("\n"):
        s = line.strip()
        if not s or s.startswith(">"):
            continue
        lines.append(re.sub(r"[^A-Za-z*]", "", s))
    return "".join(lines)


def normalize_sequence_source(source: str | None) -> str:
    s = (source or "").strip()
    if s.startswith("fasta:"):
        return s
    return s


def sequence_confidence_for_source(source: str | None) -> str:
    s = normalize_sequence_source(source)
    if not s:
        return "SEQ_NONE"
    if s.startswith("fasta:"):
        return "SEQ_T1"
    return _SOURCE_CONFIDENCE.get(s, "SEQ_T1" if s else "SEQ_NONE")


def retrieval_method_for_source(source: str | None) -> str:
    s = normalize_sequence_source(source)
    if not s:
        return "missing"
    if s.startswith("fasta:"):
        return "local_fasta_match"
    return _SOURCE_RETRIEVAL.get(s, s)


def pick_accession(row: dict[str, Any]) -> str:
    for key in ("uniprot_accession", "genbank_id", "local_sequence_id"):
        val = (row.get(key) or "").strip()
        if val:
            return val
    # header token from FASTA if present
    raw = (row.get("enzyme_fasta") or "").strip()
    if raw.startswith(">"):
        hdr = raw.splitlines()[0][1:].strip()
        tok = hdr.split()[0] if hdr else ""
        if tok and tok.lower() not in {"seq", "sequence", "unknown"}:
            return tok
    return ""


def annotate_sequence_provenance(row: dict[str, Any], *, min_aa: int = MIN_SEQ_AA) -> dict[str, str]:
    """
    Derive freeze fields from an SSOT / cohort row.

    Returns keys:
      sequence_available, sequence_source, sequence_confidence,
      sequence_accession, sequence_retrieval_method, gold_sequence_eligible,
      sequence_length
    """
    seq = fasta_sequence(row.get("enzyme_fasta") or "")
    source = normalize_sequence_source(row.get("sequence_source") or "")
    length = len(seq)
    viable = length >= min_aa

    if not viable:
        conf = "SEQ_NONE"
        avail = "NO"
        # keep source string for audit even if sequence discarded as non-viable
        retr = retrieval_method_for_source(source) if source else "missing"
        gold = "N"
        if not source:
            retr = "missing"
    else:
        conf = sequence_confidence_for_source(source) if source else "SEQ_T1"
        # sequence present but source blank → treat as curated legacy, T1
        if not source:
            source = "legacy_unspecified"
            retr = "legacy_unspecified"
        else:
            retr = retrieval_method_for_source(source)
        avail = "YES"
        gold = "Y" if conf in {"SEQ_T1", "SEQ_T2"} else "N"

    return {
        "sequence_available": avail,
        "sequence_source": source if viable or source else "",
        "sequence_confidence": conf,
        "sequence_accession": pick_accession(row) if viable else (pick_accession(row) if source else ""),
        "sequence_retrieval_method": retr,
        "gold_sequence_eligible": gold,
        "sequence_length": str(length),
    }


def tier_label(confidence: str) -> str:
    return _TIER_LABEL.get(confidence, confidence)


def summarize_sequence_tiers(rows: list[dict[str, Any]], *, min_aa: int = MIN_SEQ_AA) -> dict[str, Any]:
    from collections import Counter

    conf_c: Counter[str] = Counter()
    src_c: Counter[str] = Counter()
    gold_n = 0
    avail_n = 0
    nonviable = 0
    for row in rows:
        ann = annotate_sequence_provenance(row, min_aa=min_aa)
        conf_c[ann["sequence_confidence"]] += 1
        src = ann["sequence_source"] or "missing"
        src_c[src] += 1
        if ann["sequence_available"] == "YES":
            avail_n += 1
        if ann["gold_sequence_eligible"] == "Y":
            gold_n += 1
        aa = int(ann["sequence_length"] or 0)
        if 0 < aa < min_aa:
            nonviable += 1

    n = len(rows)
    return {
        "n_events": n,
        "min_aa": min_aa,
        "sequence_available": avail_n,
        "sequence_available_pct": round(100.0 * avail_n / n, 1) if n else 0.0,
        "gold_sequence_eligible": gold_n,
        "gold_sequence_eligible_pct": round(100.0 * gold_n / n, 1) if n else 0.0,
        "nonviable_short_sequence": nonviable,
        "by_confidence": dict(conf_c),
        "by_source": dict(src_c.most_common()),
        "tier_recovery_counts": {
            "Tier1_pdf_accession": src_c.get("tier1_ncbi_accession", 0)
            + src_c.get("tier1_uniprot_accession", 0)
            + src_c.get("literature_accession_fetch", 0),
            "Tier2_ncbi_reverse": src_c.get("tier2_ncbi_reverse", 0),
            "Tier3_inferred": src_c.get("inferred", 0),
        },
    }
