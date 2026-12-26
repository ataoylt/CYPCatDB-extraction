#!/usr/bin/env python3
"""Recover remaining empty claim spans via alias rescan, then per-paper LLM locate.

Does not run recover_claims_strict. Writes claim段原文 only when the quote is
verbatim (or fuzzy-snapped) in the local article text.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

from dotenv import load_dotenv

load_dotenv(REPO / ".env", override=False)

from claim_extract import (  # noqa: E402
    extract_claim_sentence,
    isolate_body_regions,
    split_natural_sentences,
)
from entity_aliases import generate_name_variants  # noqa: E402
from backfill_missing_spans_from_local_lit import (  # noqa: E402
    GOLD,
    KB,
    _index_literature,
    _keys_for_row,
    _load_text,
    _norm,
    _window_around,
    is_complete_esp,
)

REPORT = REPO / "output" / "np_biosynth" / "span_alias_llm_report.json"

_CAT = re.compile(
    r"(?i)\b(cataly|convert|hydroxyl|oxidiz|epoxid|metaboliz|biosynth|"
    r"in vitro|recombinant|incubated|P450|cytochrome|oxidase|monooxygenase)\b"
)
_NUMBERED = re.compile(
    r"(?i)^(compound|metabolite|product|intermediate|analogue|analog|std)\s*"
    r"[A-Z]?\d+[a-z]?$|^\(?[RS]\)?-?\d+[a-z]?$|^\d+[a-z]$|^[A-Z]?\d{1,2}[a-z]?$"
)
_MUTANT_TAIL = re.compile(r"(CYP\d+[A-Z]\d+)[A-Z]\d+[A-Z]$", re.I)
_CYP_CORE = re.compile(r"CYP\d+[A-Z]\d+", re.I)
_CYP_ANY = re.compile(r"CYP\d+[A-Z0-9\-]*", re.I)

_LEGACY_PHRASES: dict[str, list[str]] = {
    "C4H": [
        "cinnamate 4-hydroxylase",
        "cinnamic acid 4-hydroxylase",
        "trans-cinnamate 4-hydroxylase",
        "CYP73A",
    ],
    "C3H": ["p-coumarate 3-hydroxylase", "CYP98A"],
    "F3'H": [
        "flavonoid 3'-hydroxylase",
        "flavonoid 3′-hydroxylase",
        "flavonoid 3'-monooxygenase",
        "CYP75B",
    ],
    "F3H": ["flavonoid 3'-hydroxylase", "flavonoid 3′-hydroxylase"],
    "F5H": ["ferulate 5-hydroxylase", "CYP84A"],
    "MAX1": ["MORE AXILLARY GROWTH1", "MORE AXILLARY GROWTH 1", "CYP711A", "carlactone oxidase"],
    "T16H": ["tabersonine 16-hydroxylase"],
    "G10H": ["geraniol 10-hydroxylase"],
    "T19H": ["tabersonine 19-hydroxylase"],
    "SLS": ["secologanin synthase"],
}


def _uniq(items: list[str], *, min_len: int = 3) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for x in items:
        s = (x or "").strip()
        if len(s) < min_len:
            continue
        k = s.lower()
        if k not in seen:
            seen.add(k)
            out.append(s)
    return out


def enzyme_needles(enz: str, gene: str = "") -> list[str]:
    raw = [enz, gene]
    out: list[str] = []
    for e in raw:
        e = (e or "").strip()
        if not e:
            continue
        out.append(e)
        out.append(e.replace("'", "").replace("′", "").replace("’", ""))
        out.append(e.replace("'", "′"))
        m = _CYP_ANY.search(e)
        if m:
            out.append(m.group(0))
        m2 = _CYP_CORE.search(e)
        if m2:
            out.append(m2.group(0))
        m3 = _MUTANT_TAIL.match(e.replace(" ", ""))
        if m3:
            out.append(m3.group(1))
        stripped = re.sub(r"^[A-Z][a-z]{0,2}(?=CYP)", "", e)
        if stripped != e:
            out.append(stripped)
            m4 = _CYP_CORE.search(stripped)
            if m4:
                out.append(m4.group(0))
        key = e.upper().replace(" ", "").replace("′", "'")
        for alias, phrases in _LEGACY_PHRASES.items():
            ak = alias.upper().replace(" ", "")
            if key == ak or key.startswith(ak) or ak.startswith(key):
                out.extend(phrases)
                out.append(alias)
    return _uniq(out)


def compound_needles(name: str) -> list[str]:
    n = (name or "").strip()
    if len(n) < 3 or _NUMBERED.match(n):
        return []
    out = list(generate_name_variants(n))
    core = re.sub(r"^\([RS]\)-?", "", n).strip()
    if len(core) >= 4:
        out.append(core)
    return _uniq(out)


def _enzyme_in_sentence(sent: str, needle: str) -> bool:
    n = (needle or "").strip()
    if len(n) < 3:
        return False
    if re.search(rf"(?i)(?<![A-Za-z0-9]){re.escape(n)}(?![A-Za-z0-9])", sent):
        return True
    if _CYP_CORE.fullmatch(n) and re.search(rf"(?i)(?<![A-Za-z0-9]){re.escape(n)}[A-Z]\d+[A-Z]?\b", sent):
        return True
    return n.lower() in sent.lower() and len(n) >= 8


def _compound_in_sentence(sent: str, needles: list[str]) -> bool:
    sl = sent.lower()
    for n in needles:
        if len(n) >= 4 and n.lower() in sl:
            return True
        if re.search(rf"(?i)(?<![A-Za-z0-9]){re.escape(n)}(?![A-Za-z0-9])", sent):
            return True
    return False


def locate_alias(row: dict[str, str], body: str) -> tuple[str, str]:
    enz = (row.get("酶") or "").strip()
    gene = (row.get("基因") or "").strip()
    sub = (row.get("底物") or "").strip()
    prod = (row.get("产物") or "").strip()
    enzymes = enzyme_needles(enz, gene)
    subs = compound_needles(sub)
    prods = compound_needles(prod)
    numbered = bool(_NUMBERED.match(sub) or _NUMBERED.match(prod))
    body_iso = isolate_body_regions(body) or body

    for e in enzymes:
        for s in (subs or [""]):
            if not s and not numbered and not prods:
                continue
            hit = extract_claim_sentence(body_iso, e, s or e, prod, require_product=False)
            if hit and hit.text and len(hit.text) >= 40:
                return _norm(hit.text)[:800], f"alias_claim:{hit.method}"
        if prods:
            for p in prods:
                hit = extract_claim_sentence(body_iso, e, p, "", require_product=False)
                if hit and hit.text and len(hit.text) >= 40:
                    return _norm(hit.text)[:800], "alias_claim:product"

    sentences = split_natural_sentences(body_iso)
    for sent in sentences:
        if len(sent) < 40 or not _CAT.search(sent):
            continue
        if not any(_enzyme_in_sentence(sent, e) for e in enzymes):
            continue
        ok_chem = numbered or (not subs and not prods)
        if subs and _compound_in_sentence(sent, subs):
            ok_chem = True
        if prods and _compound_in_sentence(sent, prods):
            ok_chem = True
        if ok_chem:
            return _norm(sent)[:800], "alias_sentence"

    for e in enzymes:
        w = _window_around(body_iso, e)
        if w:
            return w, "alias_enzyme_window"
    return "", ""


def _parse_json_object(text: str) -> dict[str, Any]:
    raw = (text or "").strip()
    if not raw:
        return {}
    raw = re.sub(r"^```(?:json)?\s*|\s*```$", "", raw, flags=re.I)
    try:
        data = json.loads(raw)
        return data if isinstance(data, dict) else {}
    except json.JSONDecodeError:
        pass
    match = re.search(r"\{[\s\S]*\}", raw)
    if not match:
        return {}
    try:
        data = json.loads(match.group(0))
    except json.JSONDecodeError:
        return {}
    return data if isinstance(data, dict) else {}


def _quote_in_text(text: str, *candidates: str) -> str:
    from span_resolver import normalize_for_match

    if not text:
        return ""
    norm_text = normalize_for_match(text)
    for raw in candidates:
        q = _norm(raw or "")
        if len(q) < 12:
            continue
        if q in text:
            return q[:800]
        nq = normalize_for_match(q)
        if len(nq) >= 12 and nq in norm_text:
            idx = text.lower().find(q[:40].lower())
            if idx >= 0:
                return _norm(text[idx : idx + min(len(q) + 80, 800)])
            return q[:800]
    try:
        from recover_spans_v2 import fuzzy_locate
    except Exception:
        fuzzy_locate = None  # type: ignore
    if fuzzy_locate:
        for raw in candidates:
            q = _norm(raw or "")
            if len(q) < 20:
                continue
            hit = fuzzy_locate(text, q, min_ratio=0.86)
            if hit:
                _start, _end, span, _ratio = hit
                span = _norm(span)
                if len(span) >= 40:
                    return span[:800]
    return ""


def _event_payload(row: dict[str, str], key: str) -> dict[str, str]:
    return {
        "key": key,
        "pmid": row.get("pmid") or "",
        "organism": row.get("source_organism") or "",
        "enzyme": row.get("酶") or "",
        "gene": row.get("基因") or "",
        "substrate": row.get("底物") or "",
        "product": row.get("产物") or "",
        "reaction_type": row.get("reaction_type") or "",
        "aliases_hint": "; ".join(enzyme_needles(row.get("酶") or "", row.get("基因") or "")[:8]),
    }


def _paper_prompt(events: list[dict[str, str]], article_text: str, filename: str) -> list[dict[str, str]]:
    system = (
        "你是天然产物生物合成 P450 文献证据定位助手。"
        "只根据用户提供的全文寻找证据，不要编造，不要用外部知识。只输出合法 JSON。"
    )
    user = (
        "任务：为下列催化事件在全文中各找一句最直接的原文。\n"
        "注意：酶名在文中可能带突变后缀（如 CYP719A42L294D）、物种前缀或别名"
        "（C4H / F3'H / MAX1 / flavonoid 3'-hydroxylase）；底物可能是表格编号"
        "（compound 1）或俗名。仍须引用全文逐字出现的句子。\n"
        "要求：\n"
        "1. supporting_sentence 必须是全文中连续出现的自然句，12–800 字符；\n"
        "2. quote_hint 也必须逐字出自全文；\n"
        "3. 找不到则该条 found=false；\n"
        "4. 否定句（could not convert / no activity）标 found=false；\n"
        "5. 不要把参考文献列表或页眉拼进句子。\n\n"
        "输出 JSON：\n"
        '{"items":[{"key":"与输入相同","found":true,"quote_hint":"","supporting_sentence":"","missing_reason":""}]}\n\n'
        f"事件列表：\n{json.dumps(events, ensure_ascii=False)}\n\n"
        f"文件：{filename}\n\n"
        f"全文：\n{article_text}\n"
    )
    return [{"role": "system", "content": system}, {"role": "user", "content": user}]


def _row_key(row: dict[str, str]) -> str:
    return "|".join(
        [
            (row.get("pmid") or "").strip(),
            (row.get("酶") or "").strip(),
            (row.get("基因") or "").strip(),
            (row.get("底物") or "").strip(),
            (row.get("产物") or "").strip(),
        ]
    )


def _load_rows(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    fields = list(rows[0].keys()) if rows else []
    return rows, fields


def _write_rows(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _empty_rows(rows: list[dict[str, str]]) -> list[tuple[int, dict[str, str]]]:
    out: list[tuple[int, dict[str, str]]] = []
    for i, row in enumerate(rows):
        if not is_complete_esp(row):
            continue
        if not (row.get("claim段原文") or "").strip():
            out.append((i, row))
    return out


def _article_for_row(row: dict[str, str], index: dict[str, dict[str, Path]]) -> tuple[str, str]:
    paths: dict[str, Path] = {}
    for k in _keys_for_row(row):
        if k in index:
            paths.update(index[k])
    if not paths:
        return "", ""
    return _load_text(paths)


def main() -> None:
    parser = argparse.ArgumentParser(description="Alias + per-paper LLM span recovery (no recover_claims_strict)")
    parser.add_argument("--skip-llm", action="store_true")
    parser.add_argument("--llm-limit-papers", type=int, default=0, help="0 = all remaining papers")
    parser.add_argument("--delay-sec", type=float, default=0.3)
    parser.add_argument("--max-chars", type=int, default=50000)
    parser.add_argument("--gold-only", action="store_true")
    args = parser.parse_args()

    index = _index_literature()
    targets = [("gold", GOLD)] if args.gold_only else [("gold", GOLD), ("kb", KB)]
    report: dict[str, Any] = {"mode": "alias_then_llm" if not args.skip_llm else "alias_only", "tables": {}}
    llm = None
    llm_calls = 0

    for label, path in targets:
        rows, fields = _load_rows(path)
        stats: Counter[str] = Counter()
        empty0 = _empty_rows(rows)
        stats["empty_before"] = len(empty0)

        leftover: list[tuple[int, dict[str, str], str]] = []
        for i, row in empty0:
            body, kind = _article_for_row(row, index)
            if len(body) < 200:
                stats["no_text"] += 1
                leftover.append((i, row, ""))
                continue
            span, method = locate_alias(row, body)
            if span:
                row["claim段原文"] = span
                note = f"span:{method}"
                old = (row.get("ai_notes") or "").strip()
                row["ai_notes"] = f"{old}; {note}".strip("; ") if old else note
                stats["alias_hit"] += 1
            else:
                leftover.append((i, row, kind))
                stats["alias_miss"] += 1

        still = [(i, r, k) for i, r, k in leftover if not (r.get("claim段原文") or "").strip()]
        if not args.skip_llm and still:
            from llm_retry import llm_call_with_retry
            from p450_data_crew import build_llm

            if llm is None:
                llm = build_llm()
            by_pmid: dict[str, list[tuple[int, dict[str, str]]]] = defaultdict(list)
            for i, row, _k in still:
                pmid = (row.get("pmid") or "").strip() or f"nopmid:{i}"
                by_pmid[pmid].append((i, row))
            papers = list(by_pmid.items())
            if args.llm_limit_papers > 0:
                papers = papers[: args.llm_limit_papers]
            for pi, (pmid, items) in enumerate(papers, start=1):
                sample = items[0][1]
                body, kind = _article_for_row(sample, index)
                if len(body) < 200:
                    stats["llm_no_text"] += len(items)
                    continue
                text = body[: args.max_chars]
                uniq_map: dict[str, list[dict[str, str]]] = defaultdict(list)
                for _i, row in items:
                    uniq_map[_row_key(row)].append(row)
                events = [_event_payload(grp[0], key) for key, grp in uniq_map.items()]
                print(f"[{label} LLM {pi}/{len(papers)}] PMID={pmid} events={len(events)} src={kind}", flush=True)
                try:
                    raw = llm_call_with_retry(llm, _paper_prompt(events, text, kind or "article"))
                    proposal = _parse_json_object(raw)
                    llm_calls += 1
                except Exception as exc:
                    stats["llm_error"] += 1
                    print(f"  llm_error: {exc}", flush=True)
                    continue
                by_key = {}
                for item in proposal.get("items") or []:
                    if isinstance(item, dict) and item.get("key"):
                        by_key[str(item["key"])] = item
                for key, grp in uniq_map.items():
                    item = by_key.get(key) or {}
                    if not item.get("found"):
                        stats["llm_not_found"] += len(grp)
                        continue
                    snapped = _quote_in_text(
                        body,
                        str(item.get("supporting_sentence") or ""),
                        str(item.get("quote_hint") or ""),
                    )
                    if not snapped:
                        stats["llm_quote_miss"] += len(grp)
                        continue
                    for row in grp:
                        if (row.get("claim段原文") or "").strip():
                            continue
                        row["claim段原文"] = snapped
                        note = "span:llm_paper"
                        old = (row.get("ai_notes") or "").strip()
                        row["ai_notes"] = f"{old}; {note}".strip("; ") if old else note
                        stats["llm_hit"] += 1
                time.sleep(args.delay_sec)

        empty1 = sum(1 for r in rows if not (r.get("claim段原文") or "").strip())
        stats["empty_after"] = empty1
        _write_rows(path, rows, fields)
        report["tables"][label] = dict(stats)
        print(f"{label}: {dict(stats)}", flush=True)

    report["llm_calls"] = llm_calls
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"report: {REPORT}")


if __name__ == "__main__":
    main()
