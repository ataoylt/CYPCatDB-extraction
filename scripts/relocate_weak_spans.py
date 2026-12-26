#!/usr/bin/env python3
"""Re-locate evidence spans for weak/failed semantic alignments.

Targets:
  - span_semantic_check in {partial_in_span, compounds_not_in_span}
  - evidence_align_status == unresolved (optional via --also-unresolved)

Strategy: require substrate+product co-occurrence in paragraph, then pick best
sentence; prefer Results; penalize Abstract/correspondence junk.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import sys
import unicodedata
from collections import Counter
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from span_resolver import (  # noqa: E402
    get_document_index,
    normalize_for_match,
    normalize_section_name,
    resolve_md_path,
    sha256_text,
)

GREEK = {
    "α": "alpha",
    "β": "beta",
    "γ": "gamma",
    "δ": "delta",
    "ω": "omega",
    "ε": "epsilon",
}
_CATALYTIC = re.compile(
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
_JUNK = re.compile(
    r"(?i)(\*correspondence|thisarticlewassubmittedto|specialtysection|"
    r"ruhruniversity|editedby|reviewedby|keywords:)"
)


def _norm(text: str) -> str:
    s = unicodedata.normalize("NFKC", text or "").lower()
    for k, v in GREEK.items():
        s = s.replace(k, f" {v} ")
    s = re.sub(r"[^a-z0-9\u4e00-\u9fff]+", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def _compact(text: str) -> str:
    return re.sub(r"\s+", "", _norm(text))


def soft_mentions(hay: str, needle: str) -> bool:
    n = (needle or "").strip()
    if not n or "见正文" in n or n == "文中未报告" or "未结构化" in n:
        return False
    hn, nn = _norm(hay), _norm(n)
    hc, nc = _compact(hay), _compact(n)
    if not nc:
        return False
    if nc in hc or nn in hn:
        return True
    toks = [t for t in nn.split() if len(t) >= 5] or [t for t in nn.split() if len(t) >= 4]
    if not toks:
        return len(nc) >= 4 and nc in hc
    return sum(1 for t in toks if t in hn) >= max(1, len(toks) - 1)


def semantic_label(span: str, sub: str, prod: str) -> str:
    ss, sp = soft_mentions(span, sub), soft_mentions(span, prod)
    if ss and sp:
        return "sub_and_prod_in_span"
    if ss or sp:
        return "partial_in_span"
    return "compounds_not_in_span"


def score_sentence(text: str, section: str, enzyme: str, sub: str, prod: str, preferred: str) -> float:
    """Hard gate: enzyme + substrate + product + catalytic verb; ban Intro/Abstract."""
    if len(text.strip()) < 25:
        return 0.0
    if _JUNK.search(text):
        return 0.0
    if section in ("Introduction", "Abstract"):
        return 0.0
    if not enzyme or not soft_mentions(text, enzyme):
        return 0.0
    ss, sp = soft_mentions(text, sub), soft_mentions(text, prod)
    if not (ss and sp):
        return 0.0
    if not _CATALYTIC.search(text):
        return 0.0
    score = 0.72
    pref = normalize_section_name(preferred)
    if section == "Results":
        score += 0.14
    elif pref != "Unknown" and section == pref:
        score += 0.1
    elif section == "Materials and Methods":
        # Methods often list enzyme names + compounds without a catalytic claim.
        if not re.search(
            r"(?i)\b(convert(?:ed|s|ing)?|hydroxylat|oxidiz|cataly(?:ze|sed|tic\s+activity))\b",
            text,
        ):
            return 0.0
        score += 0.03
    elif section == "Discussion":
        score -= 0.06
    if len(text) > 600:
        score -= 0.06
    return score


def score_paragraph(text: str, section: str, enzyme: str, sub: str, prod: str, preferred: str) -> float:
    """Paragraph fallback still requires enzyme + both compounds + catalytic verb."""
    if len(text.strip()) < 40:
        return 0.0
    if _JUNK.search(text[:400]):
        return 0.0
    if section in ("Introduction", "Abstract"):
        return 0.0
    if not enzyme or not soft_mentions(text, enzyme):
        return 0.0
    ss, sp = soft_mentions(text, sub), soft_mentions(text, prod)
    if not (ss and sp):
        return 0.0
    if not _CATALYTIC.search(text):
        return 0.0
    score = 0.62
    pref = normalize_section_name(preferred)
    if section == "Results":
        score += 0.12
    elif pref != "Unknown" and section == pref:
        score += 0.08
    elif section == "Discussion":
        score -= 0.05
    return score


def relocate_row(doc, row: dict) -> dict | None:
    enzyme = (row.get("酶") or "").strip()
    sub = (row.get("底物") or "").strip()
    prod = (row.get("产物") or "").strip()
    preferred = normalize_section_name(row.get("text_section") or row.get("section_name") or "")
    if not sub or not prod:
        return None
    # Skip placeholders
    if any(x in sub + prod for x in ("文中未报告", "见正文", "未结构化")):
        return None

    best_sent = None  # (score, sent, para)
    best_para = None  # (score, para)

    for para in doc.paragraphs:
        pscore = score_paragraph(para.text, para.section_name, enzyme, sub, prod, preferred)
        if pscore > 0 and (best_para is None or pscore > best_para[0]):
            best_para = (pscore, para)
        for sent in para.sentences:
            sscore = score_sentence(sent.text, para.section_name, enzyme, sub, prod, preferred)
            if sscore > 0 and (best_sent is None or sscore > best_sent[0]):
                best_sent = (sscore, sent, para)

    if best_sent and best_sent[0] >= 0.75:
        _sc, sent, para = best_sent
        span = doc.text[sent.start : sent.end]
        return {
            "evidence_span": span,
            "evidence_start": str(sent.start),
            "evidence_end": str(sent.end),
            "section_name": para.section_name,
            "paragraph_id": str(para.paragraph_id),
            "sentence_id": str(sent.sentence_id),
            "source_sha256": doc.sha256,
            "source_artifact_path": str(doc.path.resolve()),
            "span_match_method": "compound_sentence",
            "segmentation_version": getattr(doc, "segmentation_version", "seg_v1.0"),
            "span_literal_match": "exact",
            "span_semantic_check": semantic_label(span, sub, prod),
            "evidence_align_status": "aligned",
            "evidence_align_reason": f"relocated_sentence:{_sc:.2f}",
            "_score": _sc,
        }

    if best_para and best_para[0] >= 0.7:
        _sc, para = best_para
        # pick best sentence inside even if below threshold, else whole para truncated via first catalytic sentence
        inner = None
        for sent in para.sentences:
            sscore = score_sentence(sent.text, para.section_name, enzyme, sub, prod, preferred)
            if sscore > 0 and (inner is None or sscore > inner[0]):
                inner = (sscore, sent)
        if inner:
            sent = inner[1]
            span = doc.text[sent.start : sent.end]
            start, end, sid = sent.start, sent.end, sent.sentence_id
            method = "compound_sentence"
        else:
            # fall back to paragraph window capped
            span = para.text.strip()
            if len(span) > 1200:
                # find region containing both compounds
                nc_sub, nc_prod = _compact(sub), _compact(prod)
                hc = _compact(span)
                i = hc.find(nc_sub[: min(12, len(nc_sub))]) if nc_sub else -1
                j = hc.find(nc_prod[: min(12, len(nc_prod))]) if nc_prod else -1
                span = span[:1200]
            start, end, sid = para.start, para.start + len(span), ""
            # re-slice from doc to keep exact offsets
            start, end = para.start, min(para.end, para.start + 1200)
            span = doc.text[start:end]
            method = "compound_paragraph"
        return {
            "evidence_span": span,
            "evidence_start": str(start),
            "evidence_end": str(end),
            "section_name": para.section_name,
            "paragraph_id": str(para.paragraph_id),
            "sentence_id": str(sid) if sid != "" else "",
            "source_sha256": doc.sha256,
            "source_artifact_path": str(doc.path.resolve()),
            "span_match_method": method,
            "segmentation_version": getattr(doc, "segmentation_version", "seg_v1.0"),
            "span_literal_match": "exact",
            "span_semantic_check": semantic_label(span, sub, prod),
            "evidence_align_status": "aligned",
            "evidence_align_reason": f"relocated_paragraph:{_sc:.2f}",
            "_score": _sc,
        }
    return None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", type=Path, default=REPO / "output/reactions_from_downloaded_pdfs.csv")
    ap.add_argument("--also-unresolved", action="store_true", help="Also relocate unresolved rows")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backup = args.csv.with_name(f"{args.csv.stem}.pre_relocate_{stamp}.bak.csv")
    shutil.copy2(args.csv, backup)

    with args.csv.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fields = list(reader.fieldnames or [])
        rows = list(reader)

    for col in (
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
        "span_literal_match",
        "span_semantic_check",
        "evidence_align_status",
        "evidence_align_reason",
    ):
        if col not in fields:
            fields.append(col)

    targets_idx = []
    for i, row in enumerate(rows):
        sem = (row.get("span_semantic_check") or "").strip()
        status = (row.get("evidence_align_status") or "").strip()
        if sem in ("partial_in_span", "compounds_not_in_span"):
            targets_idx.append(i)
        elif args.also_unresolved and status == "unresolved":
            targets_idx.append(i)
    if args.limit:
        targets_idx = targets_idx[: args.limit]

    doc_cache: dict[str, object] = {}
    stats = Counter()
    improved = 0
    unchanged = 0
    failed = 0

    for n, i in enumerate(targets_idx, 1):
        row = rows[i]
        old_sem = row.get("span_semantic_check") or ""
        sf = (row.get("source_file") or "").strip()
        md_path = resolve_md_path(REPO, sf)
        if md_path is None:
            failed += 1
            stats["no_md"] += 1
            continue
        key = str(md_path)
        if key not in doc_cache:
            doc_cache[key] = get_document_index(md_path)
        doc = doc_cache[key]
        hit = relocate_row(doc, row)
        if not hit:
            # mark still unresolved/weak
            if old_sem == "compounds_not_in_span" or not (row.get("evidence_span") or "").strip():
                row["evidence_align_status"] = "unresolved"
                row["evidence_align_reason"] = "relocate_failed"
                row["span_semantic_check"] = old_sem or "compounds_not_in_span"
            stats["relocate_failed"] += 1
            failed += 1
            continue
        new_sem = hit["span_semantic_check"]
        for k, v in hit.items():
            if k.startswith("_"):
                continue
            row[k] = v
        if new_sem == "sub_and_prod_in_span" and old_sem != "sub_and_prod_in_span":
            improved += 1
            stats["improved_to_strict"] += 1
        elif new_sem == old_sem:
            unchanged += 1
            stats["same_semantic"] += 1
        else:
            stats[f"{old_sem}->{new_sem}"] += 1
            if new_sem == "sub_and_prod_in_span":
                improved += 1
        if n % 500 == 0:
            print(f"… {n}/{len(targets_idx)} processed, improved={improved}", flush=True)

    # refresh semantic labels for all aligned rows (cheap)
    for row in rows:
        if (row.get("evidence_align_status") or "") != "aligned":
            continue
        span = row.get("evidence_span") or ""
        if not span:
            continue
        row["span_literal_match"] = "exact" if span else ""
        row["span_semantic_check"] = semantic_label(span, row.get("底物") or "", row.get("产物") or "")

    with args.csv.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    # final counts
    final = Counter(r.get("span_semantic_check") or "" for r in rows if r.get("evidence_align_status") == "aligned")
    align = Counter(r.get("evidence_align_status") or "" for r in rows)
    summary = {
        "backup": str(backup),
        "targets": len(targets_idx),
        "improved_to_strict": improved,
        "failed": failed,
        "unchanged_semantic": unchanged,
        "stats": dict(stats),
        "final_aligned_semantic": dict(final),
        "final_align_status": dict(align),
        "main_rows": len(rows),
    }
    out = REPO / "output/table_clean/relocate_weak_summary.json"
    out.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
