#!/usr/bin/env python3
"""Strict re-alignment of evidence spans for a sample / main CSV.

Hard rules:
  1. Claim sentence must mention enzyme + substrate + product + catalytic verb
  2. Ban Introduction / Abstract for In vitro / In vivo rows
  3. Different reactions must not share the same span offsets (keep best only)
  4. Failures become unresolved (never fake aligned)

Supports Chinese-header exports (证据原文片段 / 来源PDF文件 / …).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import shutil
import sys
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from span_resolver import get_document_index, resolve_md_path  # noqa: E402

_spec = importlib.util.spec_from_file_location(
    "relocate_weak_spans", REPO / "scripts" / "relocate_weak_spans.py"
)
_rel = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(_rel)
relocate_row = _rel.relocate_row
semantic_label = _rel.semantic_label
soft_mentions = _rel.soft_mentions

CN2EN = {
    "来源PDF文件": "source_file",
    "证据原文片段": "evidence_span",
    "证据起始位置": "evidence_start",
    "证据结束位置": "evidence_end",
    "章节名称": "section_name",
    "文本章节": "text_section",
    "段落编号": "paragraph_id",
    "句子编号": "sentence_id",
    "来源文件SHA256": "source_sha256",
    "来源Markdown路径": "source_artifact_path",
    "片段匹配方法": "span_match_method",
    "分段版本": "segmentation_version",
    "证据状态": "evidence_status",
    "证据片段哈希": "evidence_span_hash",
    "证据得分": "evidence_score",
    "证据对齐状态": "evidence_align_status",
    "证据对齐原因": "evidence_align_reason",
    "片段字面回贴": "span_literal_match",
    "片段语义核对": "span_semantic_check",
    "实体别名JSON": "entity_aliases",
    "证据类型": "evidence_type",
    "反应类型": "reaction_type",
}
EN2CN = {v: k for k, v in CN2EN.items()}

SPAN_EN_COLS = [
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
    "evidence_span_hash",
    "evidence_score",
]


def _to_work_row(row: dict[str, str]) -> dict[str, str]:
    out = dict(row)
    for cn, en in CN2EN.items():
        if cn in row and (not out.get(en) or en == cn):
            out[en] = row.get(cn) or ""
    # Keep native Chinese entity columns used by relocate_row
    for k in ("酶", "底物", "产物", "基因"):
        if k in row:
            out[k] = row[k]
    if not out.get("source_file"):
        out["source_file"] = row.get("来源PDF文件") or ""
    return out


def _write_back(row: dict[str, str], work: dict[str, str]) -> None:
    for en in SPAN_EN_COLS:
        val = work.get(en, "")
        if en in row:
            row[en] = val
        cn = EN2CN.get(en)
        if cn and cn in row:
            row[cn] = val
        elif cn:
            row[cn] = val
        else:
            row[en] = val


def _clear_span(work: dict[str, str], reason: str) -> None:
    work["evidence_span"] = ""
    work["evidence_start"] = ""
    work["evidence_end"] = ""
    work["paragraph_id"] = ""
    work["sentence_id"] = ""
    work["span_match_method"] = "unresolved"
    work["span_literal_match"] = ""
    work["span_semantic_check"] = "compounds_not_in_span"
    work["evidence_align_status"] = "unresolved"
    work["evidence_align_reason"] = reason
    work["evidence_span_hash"] = ""
    work["evidence_score"] = ""


def _span_hash(text: str) -> str:
    return hashlib.sha256((text or "").encode("utf-8")).hexdigest()[:16]


def _validate_hard(work: dict[str, str]) -> tuple[bool, str]:
    span = (work.get("evidence_span") or "").strip()
    enzyme = (work.get("酶") or "").strip()
    sub = (work.get("底物") or "").strip()
    prod = (work.get("产物") or "").strip()
    section = (work.get("section_name") or work.get("章节名称") or "").strip()
    ev = (work.get("evidence_type") or work.get("证据类型") or "").strip()
    if not span:
        return False, "empty_span"
    if not enzyme or not soft_mentions(span, enzyme):
        return False, "enzyme_not_in_span"
    if semantic_label(span, sub, prod) != "sub_and_prod_in_span":
        return False, "compounds_incomplete"
    if section in ("Introduction", "Abstract") and ev not in ("Review_summary",):
        return False, f"banned_section:{section}"
    return True, "ok"


def demote_shared_spans(rows: list[dict[str, str]], scores: list[float]) -> int:
    """If multiple distinct reactions share the same PDF offsets, keep best score only."""
    groups: dict[tuple[str, str, str], list[int]] = defaultdict(list)
    for i, row in enumerate(rows):
        pdf = (row.get("来源PDF文件") or row.get("source_file") or "").strip()
        a = (row.get("证据起始位置") or row.get("evidence_start") or "").strip()
        b = (row.get("证据结束位置") or row.get("evidence_end") or "").strip()
        status = (row.get("证据对齐状态") or row.get("evidence_align_status") or "").strip()
        if not pdf or not a or not b or status != "aligned":
            continue
        groups[(pdf, a, b)].append(i)

    demoted = 0
    for (_pdf, _a, _b), idxs in groups.items():
        if len(idxs) <= 1:
            continue
        # Distinct reactions = different enzyme/substrate/product
        keys = {
            (
                (rows[i].get("酶") or "").strip(),
                (rows[i].get("底物") or "").strip(),
                (rows[i].get("产物") or "").strip(),
            )
            for i in idxs
        }
        if len(keys) <= 1:
            continue
        best_i = max(idxs, key=lambda j: scores[j])
        for i in idxs:
            if i == best_i:
                reason = rows[i].get("证据对齐原因") or rows[i].get("evidence_align_reason") or ""
                note = f"{reason};shared_span_kept_best"
                if "证据对齐原因" in rows[i]:
                    rows[i]["证据对齐原因"] = note
                rows[i]["evidence_align_reason"] = note
                continue
            work = _to_work_row(rows[i])
            _clear_span(work, "shared_span_demoted")
            _write_back(rows[i], work)
            demoted += 1
    return demoted


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--csv",
        type=Path,
        default=Path("/Users/yangliantao/Desktop/random_10_complete_papers_rows_中文表头.csv"),
    )
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--inplace", action="store_true")
    args = ap.parse_args()

    inp = args.csv
    if args.out:
        out = args.out
    elif args.inplace:
        out = inp
    else:
        out = inp.with_name(inp.stem + "_strict_span.csv")

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    backup = inp.with_name(f"{inp.stem}.pre_strict_{stamp}.bak.csv")
    shutil.copy2(inp, backup)

    with inp.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fields = list(reader.fieldnames or [])
        rows = list(reader)

    for cn in EN2CN.values():
        if cn not in fields:
            fields.append(cn)
    for en in SPAN_EN_COLS:
        if en not in fields and EN2CN.get(en) not in fields:
            fields.append(en)

    doc_cache: dict[str, object] = {}
    stats = Counter()
    scores = [0.0] * len(rows)
    total = len(rows)
    print(f"strict realign: {total} rows …", flush=True)

    for i, row in enumerate(rows):
        if (i + 1) % 200 == 0 or i == 0 or (i + 1) == total:
            print(
                f"  [{i+1}/{total}] aligned={stats['aligned']} failed={stats['failed']} "
                f"docs_cached={len(doc_cache)}",
                flush=True,
            )
        work = _to_work_row(row)
        sf = (work.get("source_file") or "").strip()
        md = resolve_md_path(REPO, sf)
        if md is None or not md.is_file():
            _clear_span(work, "no_md")
            _write_back(row, work)
            stats["no_md"] += 1
            continue
        key = str(md)
        if key not in doc_cache:
            doc_cache[key] = get_document_index(md)
        doc = doc_cache[key]
        hit = relocate_row(doc, work)
        if not hit:
            _clear_span(work, "strict_relocate_failed")
            _write_back(row, work)
            stats["failed"] += 1
            continue
        for k, v in hit.items():
            if k.startswith("_"):
                continue
            work[k] = str(v)
        scores[i] = float(hit.get("_score") or 0.0)
        work["evidence_score"] = f"{scores[i]:.3f}"
        work["evidence_span_hash"] = _span_hash(work.get("evidence_span") or "")
        ok, why = _validate_hard(work)
        if not ok:
            _clear_span(work, f"hard_gate:{why}")
            _write_back(row, work)
            stats[f"gate_{why}"] += 1
            stats["failed"] += 1
            continue
        work["evidence_align_status"] = "aligned"
        work["span_semantic_check"] = semantic_label(
            work.get("evidence_span") or "",
            work.get("底物") or "",
            work.get("产物") or "",
        )
        _write_back(row, work)
        stats["aligned"] += 1

    demoted = demote_shared_spans(rows, scores)
    stats["shared_demoted"] = demoted
    # recount aligned after demote
    aligned_n = sum(
        1
        for r in rows
        if (r.get("证据对齐状态") or r.get("evidence_align_status") or "") == "aligned"
    )
    stats["aligned_final"] = aligned_n

    with out.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    print(f"backup → {backup}")
    print(f"wrote  → {out}")
    print(f"rows={len(rows)} aligned={aligned_n} demoted_shared={demoted}")
    print("stats:", dict(stats))


if __name__ == "__main__":
    main()
