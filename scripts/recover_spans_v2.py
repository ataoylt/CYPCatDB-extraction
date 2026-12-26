#!/usr/bin/env python3
"""
Evidence Recovery v2 — LLM 定位 + 模糊落位（容忍 PDF→MD 文本错乱）。

流程：
  1. LLM 只从给定 MD 全文中提出逐字证据句（found / quote_hint / supporting_sentence）。
  2. 本地「模糊落位器」在 MD 中寻找与 LLM 句子最相似的**真实连续文本窗口**，
     存该窗口（MD 真实子串）为 evidence_span，保留可核验 provenance。
  3. found=False → 标注 evidence_status=no_direct_span（候选重分类），记录 LLM 理由。

状态语义：
  verified_span    exact / 归一化子串命中（强）
  retrieved_span   模糊落位命中，待人工抽检（中）
  no_direct_span   LLM 判定原文无直接催化句（弱 / 需重分类）
  llm_error        调用失败

默认 dry-run；--apply 写回 SSOT（带备份）。
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shutil
import sys
import time
from collections import Counter
from datetime import datetime
from difflib import SequenceMatcher
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"

_WORD_RE = re.compile(r"\S+")


def _norm_token(tok: str) -> str:
    from span_resolver import normalize_for_match

    return normalize_for_match(tok)


def _tokens_with_offsets(text: str) -> list[tuple[int, int, str]]:
    out: list[tuple[int, int, str]] = []
    for m in _WORD_RE.finditer(text):
        nt = _norm_token(m.group(0))
        if nt:
            out.append((m.start(), m.end(), nt))
    return out


def fuzzy_locate(md_text: str, target: str, *, min_ratio: float = 0.82) -> tuple[int, int, str, float] | None:
    """在 md_text 中找与 target 最相似的真实连续文本窗口。返回 (start,end,span,ratio)。"""
    from span_resolver import normalize_for_match

    tgt_norm = normalize_for_match(target)
    if len(tgt_norm) < 12:
        return None
    tgt_tokens = tgt_norm.split()
    n = len(tgt_tokens)
    if n < 3:
        return None

    md_tokens = _tokens_with_offsets(md_text)
    if not md_tokens:
        return None
    md_norm_list = [t[2] for t in md_tokens]

    # anchor：用 target 中较长、较独特的 token 定位候选起点，避免全表滑窗
    tgt_set = set(tgt_tokens)
    distinctive = sorted({t for t in tgt_tokens if len(t) >= 5}, key=len, reverse=True)[:6]
    anchor_positions: list[int] = []
    if distinctive:
        for i, t in enumerate(md_norm_list):
            if t in distinctive:
                anchor_positions.append(i)
    else:
        anchor_positions = list(range(len(md_tokens)))

    best: tuple[int, int, str, float] | None = None
    tgt_joined = " ".join(tgt_tokens)
    seen_starts: set[int] = set()
    for ap in anchor_positions:
        for start in range(max(0, ap - n), ap + 1):
            if start in seen_starts or start >= len(md_tokens):
                continue
            seen_starts.add(start)
            # 允许窗口长度在 ±40% 浮动，取最佳
            for win in (n, int(n * 1.2) + 1, max(3, int(n * 0.8))):
                end_tok = min(len(md_tokens), start + win)
                if end_tok <= start:
                    continue
                window_norm = " ".join(md_norm_list[start:end_tok])
                if not window_norm:
                    continue
                ratio = SequenceMatcher(None, tgt_joined, window_norm).ratio()
                if best is None or ratio > best[3]:
                    s_char = md_tokens[start][0]
                    e_char = md_tokens[end_tok - 1][1]
                    best = (s_char, e_char, md_text[s_char:e_char], ratio)
    if best and best[3] >= min_ratio:
        return best
    return None


def locate_by_recall(
    md_text: str,
    target: str,
    *,
    min_recall: float = 0.8,
    max_window_factor: float = 3.2,
) -> tuple[int, int, str, float] | None:
    """
    双栏交错文本落位：找到覆盖 target 内容词（有序、高召回）的最小真实 MD 窗口。
    返回 (start, end, span, recall)。窗口是 MD 真实子串（可能含交错杂字）。
    """
    from span_resolver import normalize_for_match

    tgt_norm = normalize_for_match(target)
    tgt_tokens = [t for t in tgt_norm.split() if len(t) >= 4]
    if len(tgt_tokens) < 4:
        return None
    tgt_seq = tgt_tokens
    tgt_distinct = set(tgt_tokens)
    max_chars = int(max(120, len(target) * max_window_factor))

    md_tokens = _tokens_with_offsets(md_text)
    if not md_tokens:
        return None
    md_norm = [t[2] for t in md_tokens]

    # 候选起点：md 中命中 target 首若干内容词的位置
    head = set(tgt_tokens[: min(4, len(tgt_tokens))])
    starts = [i for i, t in enumerate(md_norm) if t in head]
    if not starts:
        starts = [i for i, t in enumerate(md_norm) if t in tgt_distinct]
    if not starts:
        return None

    best: tuple[int, int, str, float] | None = None
    for s in starts:
        s_char = md_tokens[s][0]
        # 有序匹配 target 序列，统计有序命中数
        j = 0  # pointer in tgt_seq
        covered_ordered = 0
        covered_any: set[str] = set()
        e_tok = s
        for k in range(s, len(md_tokens)):
            if md_tokens[k][1] - s_char > max_chars:
                break
            tok = md_norm[k]
            if tok in tgt_distinct:
                covered_any.add(tok)
            if j < len(tgt_seq) and tok == tgt_seq[j]:
                covered_ordered += 1
                j += 1
            e_tok = k
        recall = len(covered_any) / len(tgt_distinct)
        ordered_recall = covered_ordered / len(tgt_seq)
        score = 0.5 * recall + 0.5 * ordered_recall
        if best is None or score > best[3]:
            e_char = md_tokens[e_tok][1]
            best = (s_char, e_char, md_text[s_char:e_char], score)
    if best and best[3] >= min_recall:
        return best
    return None


def _load(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--queue", type=Path, required=True)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--backend", default="deepseek", choices=("deepseek", "openai", "api", "cloud"))
    ap.add_argument("--model", default="")
    ap.add_argument("--delay-sec", type=float, default=0.3)
    ap.add_argument("--min-ratio", type=float, default=0.82)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    os.environ.setdefault("LLM_BACKEND", args.backend)
    if args.model:
        os.environ["DEEPSEEK_MODEL" if args.backend == "deepseek" else "OPENAI_MODEL"] = args.model

    from llm_retry import llm_call_with_retry
    from p450_data_crew import build_llm
    from recover_spans_deepseek import _article_text, _parse_json_object, _prompt
    from span_resolver import (
        attach_evidence_span,
        gold_span_gate,
        is_span_resolved,
        normalize_for_match,
    )

    rows = _load(SSOT)
    by_id = {r.get("记录ID", ""): r for r in rows}
    for r in rows:
        r.setdefault("evidence_level", "")

    queue = _load(args.queue)
    queue = queue[args.offset : (args.offset + args.limit) if args.limit > 0 else None]

    llm = build_llm()
    status: Counter[str] = Counter()
    changed_ids: set[str] = set()
    report_rows: list[dict[str, Any]] = []

    def gold_pass() -> int:
        return sum(
            1
            for r in rows
            if (r.get("gold_tier") or r.get("data_tier") or "").strip().lower() == "gold"
            and gold_span_gate(r)[0]
        )

    before_pass = gold_pass()

    for i, qrow in enumerate(queue, 1):
        rid = qrow.get("记录ID") or ""
        row = by_id.get(rid)
        if row is None:
            status["missing_row"] += 1
            continue
        text, md_path = _article_text(row, REPO)
        if not text or md_path is None:
            status["missing_md"] += 1
            report_rows.append({"record_id": rid, "status": "missing_md"})
            continue

        print(f"[{i}/{len(queue)}] {rid} PMID={row.get('PubMed_ID') or ''}", flush=True)
        original = dict(row)
        try:
            raw = llm_call_with_retry(llm, _prompt(row, text, md_path.name))
            proposal = _parse_json_object(raw)
        except Exception as exc:
            status["llm_error"] += 1
            report_rows.append({"record_id": rid, "status": "llm_error", "error": str(exc)[:300]})
            continue

        found = bool(proposal.get("found"))
        quote = str(proposal.get("quote_hint") or "").strip()
        sent = str(proposal.get("supporting_sentence") or "").strip()
        conf = proposal.get("confidence")
        ev_source = str(proposal.get("evidence_source") or "").strip().lower()
        candidate = sent if len(sent) >= len(quote) else quote

        if not found or len(candidate) < 12:
            status["no_direct_span"] += 1
            if args.apply:
                row["evidence_status"] = "no_direct_span"
                row["evidence_level"] = "llm_no_direct"
                note = f"evidence_v2:no_direct_span:{str(proposal.get('missing_reason') or '')[:180]}"
                old = (row.get("ai_notes") or "").strip()
                row["ai_notes"] = f"{old}; {note}".strip("; ") if old else note
                changed_ids.add(rid)
            report_rows.append(
                {"record_id": rid, "ok": False, "reason": "no_direct_span",
                 "missing_reason": str(proposal.get("missing_reason") or "")[:200]}
            )
            time.sleep(args.delay_sec)
            continue

        # 逐候选尝试：优先长句，再退到 quote_hint（短句更易在交错文本中落位）
        method = None
        span = None
        norm_text = normalize_for_match(text)
        cand_list = [c for c in (candidate, sent, quote) if c and len(c) >= 12]
        seen_c: set[str] = set()
        for cand in cand_list:
            if cand in seen_c:
                continue
            seen_c.add(cand)
            # 1) 严格 exact
            if cand in text:
                pos = text.find(cand)
                span = (pos, pos + len(cand), cand, 1.0)
                method = "verified_span"
                break
            # 2) 归一化子串
            if normalize_for_match(cand) in norm_text:
                loc = fuzzy_locate(text, cand, min_ratio=0.95)
                if loc:
                    span = loc
                    method = "verified_span"
                    break
            # 3) 连续窗口模糊
            loc = fuzzy_locate(text, cand, min_ratio=args.min_ratio)
            if loc:
                span = loc
                method = "retrieved_span"
                break
            # 4) 双栏交错：token 召回窗口
            loc = locate_by_recall(text, cand, min_recall=0.8)
            if loc:
                span = loc
                method = "retrieved_span"
                break

        if method is None:
            status["locate_failed"] += 1
            report_rows.append(
                {"record_id": rid, "ok": False, "reason": "locate_failed",
                 "llm_quote": candidate[:160], "confidence": conf}
            )
            time.sleep(args.delay_sec)
            continue

        s_char, e_char, span_text, ratio = span
        if args.apply:
            row["evidence_span"] = span_text
            row["evidence_start"] = str(s_char)
            row["evidence_end"] = str(e_char)
            row["quote_hint"] = quote or span_text
            row["supporting_sentence"] = sent or span_text
            if str(proposal.get("evidence_claim") or "").strip():
                row["evidence_claim"] = str(proposal.get("evidence_claim")).strip()
            row["source_artifact_path"] = str(md_path.resolve())
            row["span_match_method"] = "llm_quote" if method == "verified_span" else "llm_fuzzy_locate"
            row["evidence_status"] = method
            row["evidence_level"] = method
            if conf not in (None, ""):
                row["extraction_confidence"] = str(conf)
            sec = str(proposal.get("section_name") or "").strip()
            if sec and sec != "Unknown":
                row["section_name"] = sec
                row["text_section"] = sec
            if ev_source == "review_cited":
                row["evidence_attribution"] = "review_cited"
                row["evidence_type"] = "Review_summary"
            attach_evidence_span(row, repo_root=REPO)
            changed_ids.add(rid)

        gate_ok, gate_reason = (gold_span_gate(row) if args.apply else (None, ""))
        status[f"{method}"] += 1
        report_rows.append(
            {"record_id": rid, "ok": True, "method": method, "ratio": round(ratio, 3),
             "confidence": conf, "gate": gate_reason, "span_preview": span_text[:160]}
        )
        time.sleep(args.delay_sec)

    after_pass = gold_pass()
    report = {
        "mode": "apply" if args.apply else "dry_run",
        "queue": str(args.queue),
        "processed": len(queue),
        "changed": len(changed_ids),
        "status": dict(status),
        "gold_gate_pass_before": before_pass,
        "gold_gate_pass_after": after_pass,
        "gold_gate_delta": after_pass - before_pass,
        "rows": report_rows,
    }
    out = args.out or (REPO / "output/provenance/span_recovery_v2.report.json")
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nProcessed {len(queue)} | changed {len(changed_ids)} | status {dict(status)}")
    print(f"Gold gate: {before_pass} → {after_pass} (+{after_pass - before_pass})")
    print(f"Report → {out}")

    if args.apply and changed_ids:
        cols: list[str] = []
        seen: set[str] = set()
        for r in rows:
            for k in r:
                if k not in seen:
                    seen.add(k)
                    cols.append(k)
        bak = SSOT.with_name(f"{SSOT.stem}.bak_ev2_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv")
        shutil.copy2(SSOT, bak)
        with SSOT.open("w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        print(f"SSOT written; backup → {bak}")


if __name__ == "__main__":
    main()
