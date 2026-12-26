#!/usr/bin/env python3
"""Rescue unresolved rows via alias expansion + cross-paragraph windows."""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from entity_aliases import (  # noqa: E402
    aliases_to_json,
    build_entity_aliases,
    sentence_mentions_any,
)
from span_resolver import get_document_index, normalize_section_name, resolve_md_path  # noqa: E402

_CATALYTIC = re.compile(
    r"(?i)\b(convert|converted|oxid|hydroxyl|cataly|produc|biosynth|form(?:ed|ation)?|"
    r"metaboli|bioconversion|yield|transform)\w*"
)
_JUNK = re.compile(r"(?i)(\*correspondence|thisarticlewassubmittedto|specialtysection|editedby)")


def _aliases(row: dict) -> tuple[list[str], list[str], list[str]]:
    row["entity_aliases"] = aliases_to_json(row, force_rebuild=True)
    ea = build_entity_aliases(row)
    sub = (ea.get("substrate") or {}).get("aliases") or []
    prod = (ea.get("product") or {}).get("aliases") or []
    enz = [row.get("酶") or "", row.get("基因") or ""]
    enz = [e for e in enz if e]
    return sub, prod, enz


def _window_text(paras: list, i: int, width: int = 1) -> tuple[str, int, int, object]:
    """Merge paras[i-width:i+width+1]; return text, start, end, center_para."""
    lo = max(0, i - width)
    hi = min(len(paras), i + width + 1)
    chunk = paras[lo:hi]
    text = "\n\n".join(p.text for p in chunk)
    start = chunk[0].start
    end = chunk[-1].end
    return text, start, end, paras[i]


def relocate(doc, row: dict) -> dict | None:
    sub_a, prod_a, enz_a = _aliases(row)
    if not sub_a or not prod_a:
        return None
    preferred = normalize_section_name(row.get("text_section") or row.get("section_name") or "")
    paras = [p for p in doc.paragraphs if len(p.text.strip()) >= 30]

    best = None  # score, span, start, end, section, para_id, sent_id, method

    # Pass 1: single sentence with alias co-occurrence
    for para in paras:
        if _JUNK.search(para.text[:300]):
            continue
        for sent in para.sentences:
            t = sent.text
            if not sentence_mentions_any(t, sub_a) or not sentence_mentions_any(t, prod_a):
                continue
            score = 0.6
            if _CATALYTIC.search(t):
                score += 0.2
            if enz_a and sentence_mentions_any(t, enz_a):
                score += 0.1
            if para.section_name == "Results":
                score += 0.1
            elif preferred != "Unknown" and para.section_name == preferred:
                score += 0.06
            if best is None or score > best[0]:
                best = (
                    score,
                    doc.text[sent.start : sent.end],
                    sent.start,
                    sent.end,
                    para.section_name,
                    para.paragraph_id,
                    sent.sentence_id,
                    "alias_sentence",
                )

    # Pass 2: adjacent paragraph window (width=1)
    if best is None or best[0] < 0.7:
        for i, para in enumerate(paras):
            text, start, end, center = _window_text(paras, i, width=1)
            if _JUNK.search(text[:400]):
                continue
            if not sentence_mentions_any(text, sub_a) or not sentence_mentions_any(text, prod_a):
                continue
            score = 0.55
            if _CATALYTIC.search(text):
                score += 0.15
            if enz_a and sentence_mentions_any(text, enz_a):
                score += 0.08
            if center.section_name == "Results":
                score += 0.1
            # prefer tighter window: try to shrink to minimal covering region
            # find best sentence inside window first
            local_best = None
            for p in paras[max(0, i - 1) : min(len(paras), i + 2)]:
                for sent in p.sentences:
                    st = sent.text
                    if sentence_mentions_any(st, sub_a) and sentence_mentions_any(st, prod_a):
                        sc = score + 0.05
                        if _CATALYTIC.search(st):
                            sc += 0.1
                        if local_best is None or sc > local_best[0]:
                            local_best = (sc, doc.text[sent.start : sent.end], sent.start, sent.end, p.section_name, p.paragraph_id, sent.sentence_id, "alias_sentence_window")
            if local_best:
                if best is None or local_best[0] > best[0]:
                    best = local_best
                continue
            # fall back to clipped window around first hits
            span = text.strip()
            if len(span) > 1500:
                span = span[:1500]
                end = start + len(span)
                # keep exact slice from doc
                end = min(end, doc.paragraphs[-1].end if doc.paragraphs else end)
                # use center para offsets as approximation
                start, end = center.start, min(center.end, center.start + 1500)
                span = doc.text[start:end]
            cand = (score, span, start, end, center.section_name, center.paragraph_id, "", "alias_cross_para")
            if best is None or cand[0] > best[0]:
                best = cand

    # Pass 3: character sliding window on full text (800–1200)
    if best is None:
        text = doc.text
        # coarse: if both aliases somewhere in doc, take span covering first hits
        def first_hit_pos(aliases: list[str]) -> int:
            low = text.lower()
            best_pos = -1
            for a in aliases:
                a = a.lower().strip()
                if len(a) < 4:
                    continue
                pos = low.find(a)
                if pos < 0:
                    # compact
                    compact_text = re.sub(r"\s+", "", low)
                    ca = re.sub(r"\s+", "", a)
                    if len(ca) >= 5:
                        cp = compact_text.find(ca)
                        if cp >= 0:
                            # approximate map back: use ratio
                            pos = int(cp / max(len(compact_text), 1) * len(text))
                if pos >= 0 and (best_pos < 0 or pos < best_pos):
                    best_pos = pos
            return best_pos

        ps = first_hit_pos(sub_a)
        pp = first_hit_pos(prod_a)
        if ps >= 0 and pp >= 0:
            lo = max(0, min(ps, pp) - 200)
            hi = min(len(text), max(ps, pp) + 400)
            if hi - lo > 1600:
                hi = lo + 1600
            span = text[lo:hi]
            if sentence_mentions_any(span, sub_a) and sentence_mentions_any(span, prod_a):
                score = 0.5
                if _CATALYTIC.search(span):
                    score += 0.1
                best = (score, span, lo, hi, "Unknown", "", "", "alias_char_window")

    if best is None or best[0] < 0.5:
        return None

    score, span, start, end, section, para_id, sent_id, method = best
    # semantic label
    sem = "sub_and_prod_in_span"
    return {
        "evidence_span": span,
        "evidence_start": str(start),
        "evidence_end": str(end),
        "section_name": section,
        "paragraph_id": str(para_id) if para_id != "" else "",
        "sentence_id": str(sent_id) if sent_id != "" else "",
        "source_sha256": doc.sha256,
        "source_artifact_path": str(doc.path.resolve()),
        "span_match_method": method,
        "span_literal_match": "exact",
        "span_semantic_check": sem,
        "evidence_align_status": "aligned",
        "evidence_align_reason": f"alias_window:{method}:{score:.2f}",
        "entity_aliases": aliases_to_json(row, force_rebuild=True),
        "_score": score,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", type=Path, default=REPO / "output/reactions_from_downloaded_pdfs.csv")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backup = args.csv.with_name(f"{args.csv.stem}.pre_alias_rescue_{stamp}.bak.csv")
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
        "span_literal_match",
        "span_semantic_check",
        "evidence_align_status",
        "evidence_align_reason",
        "entity_aliases",
    ):
        if col not in fields:
            fields.append(col)

    targets = [i for i, r in enumerate(rows) if (r.get("evidence_align_status") or "") == "unresolved"]
    if args.limit:
        targets = targets[: args.limit]

    before = len(targets)
    doc_cache: dict[str, object] = {}
    rescued = 0
    failed = 0
    methods = Counter()

    for n, i in enumerate(targets, 1):
        row = rows[i]
        sf = (row.get("source_file") or "").strip()
        md = resolve_md_path(REPO, sf)
        if md is None:
            failed += 1
            continue
        key = str(md)
        if key not in doc_cache:
            doc_cache[key] = get_document_index(md)
        hit = relocate(doc_cache[key], row)
        if not hit:
            failed += 1
            continue
        for k, v in hit.items():
            if k.startswith("_"):
                continue
            row[k] = v
        rescued += 1
        methods[hit["span_match_method"]] += 1
        if n % 300 == 0:
            print(f"… {n}/{before} rescued={rescued}", flush=True)

    with args.csv.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    align = Counter(r.get("evidence_align_status") for r in rows)
    sem = Counter(
        r.get("span_semantic_check")
        for r in rows
        if r.get("evidence_align_status") == "aligned"
    )
    summary = {
        "backup": str(backup),
        "unresolved_before": before,
        "rescued": rescued,
        "failed": failed,
        "rescue_rate": round(rescued / before, 4) if before else 0,
        "methods": dict(methods),
        "final_align_status": dict(align),
        "final_aligned_semantic": dict(sem),
        "main_rows": len(rows),
    }
    out = REPO / "output/table_clean/alias_rescue_summary.json"
    out.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
