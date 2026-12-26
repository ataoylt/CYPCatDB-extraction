#!/usr/bin/env python3
"""二次补证据：给 unresolved 行找回连续自然句 Claim。

默认：先按自然句提取（酶+底物同句、否定作废、禁止跨段拼接）。
字符窗口 / 相邻段落覆盖仅在显式 --allow-char-window 时回退。
加 --llm 才对失败行二次问模型（须原文整句，禁止改写）。
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
import re
import shutil
import sys
import time
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

_CATALYTIC = re.compile(
    r"(?i)\b("
    r"convert(?:ed|s|ing)?|oxidiz(?:e|ed|es|ation)|hydroxylat(?:e|ed|es|ion)|"
    r"cataly(?:ze|sed|zes|sis|tic\s+activity)|form(?:ed|ation)\b|"
    r"transform(?:ed|s|ation)?|metaboliz(?:e|ed|es)|yield(?:ed|s)\b|"
    r"biosynthesiz(?:e|ed|es)|produc(?:e|ed|es|ing|tion)"
    r")\b"
)
_CATALYTIC_COMPACT = re.compile(
    r"(?i)("
    r"convert(?:ed|s|ing)?|oxidiz(?:e|ed|es|ation)|hydroxylat(?:e|ed|es|ion)|"
    r"cataly(?:ze|sed|zes|sis|ticactivity)|(?:form(?:ed|ation))"
    r"|transform(?:ed|s|ation)?|metaboliz(?:e|ed|es)|yield(?:ed|s)"
    r"|biosynthesiz(?:e|ed|es)|produc(?:e|ed|es|ing|tion)"
    r")"
)
_JUNK = re.compile(
    r"(?i)(\*correspondence|thisarticlewassubmittedto|specialtysection|editedby|"
    r"copyright|creative\s*commons|all\s+rights\s+reserved)"
)

_CHEM_ALIASES: dict[str, tuple[str, ...]] = {
    "geranylgeranyl diphosphate": ("GGPP", "GGDP", "geranylgeranyl pyrophosphate"),
    "geranylgeranyl pyrophosphate": ("GGPP", "GGDP", "geranylgeranyl diphosphate"),
    "ent-copalyl diphosphate": ("ent-CPP", "ent-copalyl pyrophosphate"),
    "ent-8,13-copalyl diphosphate": ("ent-8,13-CPP", "ent-8,13-copalyl pyrophosphate"),
    "2,3-oxidosqualene": ("oxidosqualene",),
    "trans-cinnamic acid": ("cinnamic acid", "t-cinnamic acid"),
    "p-coumaric acid": ("4-coumaric acid", "p-coumarate", "4-coumarate"),
    "22-hydroxycholesterol": ("C22-hydroxycholesterol", "22-hydroxy cholesterol"),
    "7,8-epoxymelianol": ("epoxymelianol",),
    "cinnamate": ("cinnamic acid", "trans-cinnamic acid"),
    "4-coumarate": ("p-coumaric acid", "4-coumaric acid", "p-coumarate"),
}


def _has_catalytic(text: str) -> bool:
    if _CATALYTIC.search(text or ""):
        return True
    compact = re.sub(r"[^A-Za-z0-9]+", "", text or "")
    return bool(_CATALYTIC_COMPACT.search(compact))


def _entity_mentions(hay: str, needle: str, soft_mentions) -> bool:
    n = (needle or "").strip()
    if not n:
        return False
    if soft_mentions(hay, n):
        return True
    m = re.match(r"^([A-Za-z][A-Za-z0-9'\-]{1,}?)(\d+[A-Za-z0-9\-]*)?$", n)
    if m and m.group(2):
        base = m.group(1)
        if len(base) >= 2 and re.search(rf"(?i)\b{re.escape(base)}\b", hay or ""):
            return True
    key = n.lower()
    for canon, aliases in _CHEM_ALIASES.items():
        names = (canon, *aliases)
        if key == canon or key in {a.lower() for a in aliases} or soft_mentions(n, canon):
            if any(soft_mentions(hay, a) for a in names):
                return True
    return False


def _load_dotenv(path: Path) -> None:
    if not path.is_file():
        return
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        k, v = k.strip(), v.strip().strip('"').strip("'")
        if k and k not in os.environ:
            os.environ[k] = v


def _load_script(name: str):
    path = REPO / "scripts" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _pmid_from_row(row: dict[str, str]) -> str:
    lit = (row.get("文献ID") or "").strip()
    if "PMID:" in lit.upper():
        return lit.split(";")[0].split(":", 1)[-1].strip()
    if lit.isdigit():
        return lit
    sf = (row.get("source_file") or "").strip()
    if sf.lower().endswith(".pdf") and Path(sf).stem.isdigit():
        return Path(sf).stem
    return ""


def _span_hash(text: str) -> str:
    return hashlib.sha256((text or "").encode("utf-8")).hexdigest()[:16]


def _passage_prompt(row: dict[str, str], article: str, filename: str) -> list[dict[str, str]]:
    enzyme = (row.get("酶") or "").strip()
    sub = (row.get("底物") or "").strip()
    prod = (row.get("产物") or "").strip()
    org = (row.get("source_organism") or "").strip()
    from claim_extract import CLAIM_LLM_SYSTEM

    system = (
        CLAIM_LLM_SYSTEM
        + "\n只输出一个 JSON 对象，不要 Markdown。\n"
        "优先 Results；禁止把图注、页眉、参考文献与正文拼成一句。\n"
        '输出：{"found":true/false,"passage":"连续原文整句","anchor":"句内24-48字原文",'
        '"section_guess":"Results|Methods|Other|","missing_reason":""}'
    )
    user = (
        f"文件={filename}\n物种={org}\n酶={enzyme}\n底物={sub}\n产物={prod}\n"
        f"证据类型={row.get('evidence_type') or ''}\n\n正文：\n{article}"
    )
    return [{"role": "system", "content": system}, {"role": "user", "content": user}]


def _score_window(
    text: str,
    section: str,
    enzyme: str,
    sub: str,
    prod: str,
    soft_mentions,
    *,
    require_catalytic: bool,
) -> float:
    if len((text or "").strip()) < 40:
        return 0.0
    if _JUNK.search(text[:400]):
        return 0.0
    if section in ("Introduction", "Abstract"):
        return 0.0
    if not _entity_mentions(text, enzyme, soft_mentions):
        return 0.0
    if not _entity_mentions(text, sub, soft_mentions):
        return 0.0
    if not _entity_mentions(text, prod, soft_mentions):
        return 0.0
    cat = _has_catalytic(text)
    if require_catalytic and not cat:
        return 0.0
    score = 0.70
    if cat:
        score += 0.12
    if section == "Results":
        score += 0.10
    elif section == "Discussion":
        score += 0.02
    elif section == "Materials and Methods":
        score -= 0.04
    # prefer tighter windows
    n = len(text)
    if n <= 600:
        score += 0.06
    elif n <= 1200:
        score += 0.02
    elif n > 2200:
        score -= 0.08
    return score


def _first_entity_pos(text: str, needle: str, soft_mentions) -> int:
    """Approximate first mention offset; -1 if absent."""
    n = (needle or "").strip()
    if not n or not text:
        return -1
    low = text.lower()
    # direct / alias candidates
    cands = [n]
    key = n.lower()
    for canon, aliases in _CHEM_ALIASES.items():
        names = (canon, *aliases)
        if key == canon or key in {a.lower() for a in aliases}:
            cands.extend(names)
    m = re.match(r"^([A-Za-z][A-Za-z0-9'\-]{1,}?)(\d+[A-Za-z0-9\-]*)?$", n)
    if m and m.group(2) and len(m.group(1)) >= 2:
        cands.append(m.group(1))
    best = -1
    for a in cands:
        a = a.strip()
        if len(a) < 2:
            continue
        pos = low.find(a.lower())
        if pos >= 0 and (best < 0 or pos < best):
            best = pos
    if best >= 0:
        return best
    # compact fallback
    compact = re.sub(r"[^a-z0-9]+", "", low)
    cn = re.sub(r"[^a-z0-9]+", "", n.lower())
    if len(cn) >= 4:
        cp = compact.find(cn)
        if cp >= 0:
            return int(cp / max(len(compact), 1) * len(text))
    # last resort: confirm present then use mid
    if soft_mentions(text, n) or _entity_mentions(text, n, soft_mentions):
        return max(0, len(text) // 3)
    return -1


def _shrink_cover(
    text: str,
    start: int,
    end: int,
    enzyme: str,
    sub: str,
    prod: str,
    soft_mentions,
    *,
    max_chars: int,
    pad: int = 120,
) -> tuple[int, int, str] | None:
    """Shrink [start,end) around entity hits; keep enzyme+sub+prod."""
    window = text[start:end]
    if not (
        _entity_mentions(window, enzyme, soft_mentions)
        and _entity_mentions(window, sub, soft_mentions)
        and _entity_mentions(window, prod, soft_mentions)
    ):
        return None
    if end - start <= min(max_chars, 1600):
        return start, end, window

    pe = _first_entity_pos(window, enzyme, soft_mentions)
    ps = _first_entity_pos(window, sub, soft_mentions)
    pp = _first_entity_pos(window, prod, soft_mentions)
    hits = [p for p in (pe, ps, pp) if p >= 0]
    if len(hits) < 2:
        s, e = start, min(end, start + max_chars)
        return s, e, text[s:e]

    lo = min(hits)
    hi = max(hits) + 40
    s = start + max(0, lo - pad)
    e = start + min(len(window), hi + pad)
    if e - s > max_chars:
        # center on mid of hits
        mid = start + (lo + hi) // 2
        s = max(start, mid - max_chars // 2)
        e = min(end, s + max_chars)
        s = max(start, e - max_chars)
    frag = text[s:e]
    if not (
        _entity_mentions(frag, enzyme, soft_mentions)
        and _entity_mentions(frag, sub, soft_mentions)
        and _entity_mentions(frag, prod, soft_mentions)
    ):
        # expand symmetrically until entities fit or hit max
        while e - s < max_chars and (s > start or e < end):
            s = max(start, s - 80)
            e = min(end, e + 80)
            frag = text[s:e]
            if (
                _entity_mentions(frag, enzyme, soft_mentions)
                and _entity_mentions(frag, sub, soft_mentions)
                and _entity_mentions(frag, prod, soft_mentions)
            ):
                break
        if not (
            _entity_mentions(frag, enzyme, soft_mentions)
            and _entity_mentions(frag, sub, soft_mentions)
            and _entity_mentions(frag, prod, soft_mentions)
        ):
            return start, min(end, start + max_chars), text[start : min(end, start + max_chars)]
    return s, e, text[s:e]


def _local_passage(
    doc,
    enzyme: str,
    sub: str,
    prod: str,
    soft_mentions,
    *,
    max_chars: int,
    para_width: int,
    require_catalytic: bool,
) -> dict | None:
    paras = [p for p in doc.paragraphs if len(p.text.strip()) >= 25]
    if not paras:
        return None
    best: tuple[float, str, int, int, str, str] | None = None

    for i, center in enumerate(paras):
        for w in range(0, para_width + 1):
            lo = max(0, i - w)
            hi = min(len(paras), i + w + 1)
            chunk = paras[lo:hi]
            raw_s, raw_e = chunk[0].start, chunk[-1].end
            shrunk = _shrink_cover(
                doc.text,
                raw_s,
                raw_e,
                enzyme,
                sub,
                prod,
                soft_mentions,
                max_chars=max_chars,
            )
            if shrunk is None:
                continue
            start, end, span = shrunk
            sc = _score_window(
                span,
                center.section_name,
                enzyme,
                sub,
                prod,
                soft_mentions,
                require_catalytic=require_catalytic,
            )
            if sc <= 0:
                continue
            sc += 0.04 * (para_width - w)
            sc += max(0.0, 0.08 * (1.0 - len(span) / max_chars))
            method = "passage_para" if w == 0 else f"passage_para_w{w}"
            if best is None or sc > best[0]:
                best = (sc, span, start, end, center.section_name, method)

    if best is None or best[0] < 0.70:
        return None
    sc, span, start, end, section, method = best
    return {
        "evidence_span": span,
        "evidence_start": start,
        "evidence_end": end,
        "section_name": section,
        "method": method,
        "score": sc,
    }


def _apply_hit(
    row: dict,
    *,
    span_text: str,
    s_char: int,
    e_char: int,
    method: str,
    score: float,
    md_path: Path,
    section: str,
    sem: str,
    claim_hint: str,
) -> None:
    row["evidence_span"] = span_text
    row["evidence_start"] = str(s_char)
    row["evidence_end"] = str(e_char)
    row["supporting_sentence"] = claim_hint[:800]
    row["quote_hint"] = claim_hint[:800]
    row["evidence_claim"] = claim_hint[:400]
    row["span_match_method"] = method
    row["source_artifact_path"] = str(md_path.resolve())
    row["span_literal_match"] = "exact" if "exact" in method or method.startswith("passage_") else "fuzzy"
    row["span_semantic_check"] = sem
    row["evidence_align_status"] = "aligned"
    row["evidence_align_reason"] = f"passage:{method}:{float(score):.2f}"
    row["evidence_span_hash"] = _span_hash(span_text)
    row["evidence_score"] = f"{float(score):.3f}"
    if section and section != "Unknown":
        row["section_name"] = section
        row["text_section"] = section


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--csv",
        type=Path,
        default=REPO / "output/reactions_from_downloaded_pdfs_strict_span.csv",
    )
    ap.add_argument("--limit", type=int, default=0, help="0 = all remaining targets")
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--delay-sec", type=float, default=0.35)
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--also-medium", action="store_true")
    ap.add_argument(
        "--all-complete",
        action="store_true",
        help="处理所有酶+底物+产物齐全的行（不限 High / In vitro·In vivo）",
    )
    ap.add_argument("--llm", action="store_true", help="对本地失败行再用 LLM 补整句 Claim")
    ap.add_argument(
        "--allow-char-window",
        action="store_true",
        help="句级提取失败时回退到旧的字符窗口/相邻段覆盖（默认关闭）",
    )
    ap.add_argument("--require-catalytic", action="store_true")
    ap.add_argument("--max-chars", type=int, default=2200)
    ap.add_argument("--para-width", type=int, default=2, help="仅 --allow-char-window 时使用")
    ap.add_argument("--min-ratio", type=float, default=0.82)
    args = ap.parse_args()

    _load_dotenv(REPO / ".env")
    from span_resolver import get_document_index, normalize_for_match, normalize_section_name, resolve_md_path

    deepseek = _load_script("recover_spans_deepseek")
    v2 = _load_script("recover_spans_v2")
    quote_mod = _load_script("recover_unresolved_quotes")
    relocate = _load_script("relocate_weak_spans")

    _article_text = deepseek._article_text
    _parse_json_object = deepseek._parse_json_object
    fuzzy_locate = v2.fuzzy_locate
    locate_by_recall = v2.locate_by_recall
    compact_gap_locate = quote_mod.compact_gap_locate
    soft_mentions = relocate.soft_mentions
    semantic_label = relocate.semantic_label

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    with args.csv.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fields = list(reader.fieldnames or [])
        rows = list(reader)

    for col in (
        "quote_hint",
        "supporting_sentence",
        "evidence_claim",
        "evidence_span",
        "evidence_start",
        "evidence_end",
        "span_match_method",
        "source_artifact_path",
        "source_sha256",
        "span_literal_match",
        "span_semantic_check",
        "evidence_align_status",
        "evidence_align_reason",
        "evidence_span_hash",
        "evidence_score",
        "section_name",
        "text_section",
        "paragraph_id",
        "sentence_id",
    ):
        if col not in fields:
            fields.append(col)

    def _complete(r: dict) -> bool:
        enz = (r.get("酶") or "").strip()
        sub = (r.get("底物") or "").strip()
        prod = (r.get("产物") or "").strip()
        if not enz or not sub or not prod:
            return False
        bad = ("文中未报告", "见正文", "未结构化")
        if any(b in enz or b in sub or b in prod for b in bad):
            return False
        return True

    def _needs_span(r: dict) -> bool:
        st = (r.get("evidence_align_status") or "").strip()
        return st in ("", "unresolved")

    if args.all_complete:
        targets = [i for i, r in enumerate(rows) if _needs_span(r) and _complete(r)]
    else:
        confs = {"High", "Medium"} if args.also_medium else {"High"}
        targets = [
            i
            for i, r in enumerate(rows)
            if _needs_span(r)
            and (r.get("confidence") or "") in confs
            and (r.get("evidence_type") or "") in ("In vitro", "In vivo")
            and _complete(r)
        ]
    end = args.offset + args.limit if args.limit > 0 else None
    targets = targets[args.offset : end]

    print(
        f"句级 Claim 补证据：候选 {len(targets)} 行 "
        f"(csv={args.csv.name}, apply={args.apply}, llm={args.llm}, "
        f"char_window={args.allow_char_window}, all_complete={args.all_complete})",
        flush=True,
    )
    if not targets:
        return

    llm = None
    if args.llm:
        from llm_retry import llm_call_with_retry
        from p450_data_crew import build_llm

        llm = build_llm()
        llm_call = llm_call_with_retry
    else:
        llm_call = None

    status: Counter[str] = Counter()
    report: list[dict] = []
    recovered_idx: list[int] = []

    if args.apply:
        backup = args.csv.with_name(f"{args.csv.stem}.pre_passage_{stamp}.bak.csv")
        shutil.copy2(args.csv, backup)
        print(f"Backup → {backup}", flush=True)

    doc_cache: dict[str, object] = {}

    for n, idx in enumerate(targets, 1):
        row = rows[idx]
        key = f"{row.get('source_file')}|{row.get('酶')}|{row.get('底物')}|{row.get('产物')}"
        enzyme = (row.get("酶") or "").strip()
        sub = (row.get("底物") or "").strip()
        prod = (row.get("产物") or "").strip()
        print(
            f"[{n}/{len(targets)}] {row.get('source_file')} | {enzyme} | {sub} → {prod}",
            flush=True,
        )

        llm_row = dict(row)
        llm_row["PubMed_ID"] = _pmid_from_row(row)
        text, md_path = _article_text(llm_row, REPO)
        if not text or md_path is None:
            md_path = resolve_md_path(
                REPO, str(row.get("source_file") or ""), _pmid_from_row(row)
            )
            if md_path and md_path.is_file():
                text = md_path.read_text(encoding="utf-8", errors="ignore")
        if not text or md_path is None:
            status["missing_md"] += 1
            report.append({"key": key, "ok": False, "reason": "missing_md"})
            continue

        cache_key = str(md_path.resolve())
        if cache_key not in doc_cache:
            try:
                doc_cache[cache_key] = get_document_index(Path(md_path))
            except Exception as exc:
                status["doc_index_error"] += 1
                report.append({"key": key, "ok": False, "reason": f"doc_index:{exc!s:.120}"})
                continue
        doc = doc_cache[cache_key]

        from claim_extract import extract_claim_sentence, contiguous_in_source

        sent_hit = extract_claim_sentence(text, enzyme, sub, prod, require_product=False)
        if sent_hit is not None:
            loc = text.find(sent_hit.text)
            if loc < 0:
                # hyphen/whitespace-normalized location
                compact = sent_hit.text
                loc = text.find(compact[:80]) if len(compact) >= 80 else -1
            if loc >= 0 and contiguous_in_source(text, sent_hit.text):
                hit = {
                    "evidence_span": sent_hit.text,
                    "evidence_start": loc,
                    "evidence_end": loc + len(sent_hit.text),
                    "section_name": "Results",
                    "method": sent_hit.method,
                    "score": 0.95,
                }
            else:
                hit = None
        else:
            hit = None
        if hit is None and args.allow_char_window:
            hit = _local_passage(
                doc,
                enzyme,
                sub,
                prod,
                soft_mentions,
                max_chars=args.max_chars,
                para_width=args.para_width,
                require_catalytic=args.require_catalytic,
            )
        if hit:
            status["local_recovered"] += 1
            report.append(
                {
                    "key": key,
                    "ok": True,
                    "method": hit["method"],
                    "score": round(float(hit["score"]), 3),
                    "span": hit["evidence_span"][:220],
                }
            )
            if args.apply:
                _apply_hit(
                    row,
                    span_text=hit["evidence_span"],
                    s_char=int(hit["evidence_start"]),
                    e_char=int(hit["evidence_end"]),
                    method=hit["method"],
                    score=float(hit["score"]),
                    md_path=Path(md_path),
                    section=hit["section_name"],
                    sem="sub_and_prod_in_span",
                    claim_hint=hit["evidence_span"],
                )
                recovered_idx.append(idx)
                if n % 50 == 0:
                    with args.csv.open("w", encoding="utf-8-sig", newline="") as f:
                        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
                        w.writeheader()
                        w.writerows(rows)
            print(
                f"       → OK ({hit['method']}, s={float(hit['score']):.2f}, "
                f"len={len(hit['evidence_span'])})",
                flush=True,
            )
            continue

        if not args.llm or llm is None or llm_call is None:
            status["local_miss"] += 1
            report.append({"key": key, "ok": False, "reason": "local_miss"})
            continue

        # LLM passage fallback
        try:
            raw = llm_call(llm, _passage_prompt(row, text, Path(md_path).name), max_retries=3)
            proposal = _parse_json_object(str(raw))
        except Exception as exc:
            status["llm_error"] += 1
            report.append({"key": key, "ok": False, "reason": f"llm_error:{exc!s:.160}"})
            time.sleep(args.delay_sec)
            continue

        found = bool(proposal.get("found"))
        passage = str(proposal.get("passage") or proposal.get("supporting_sentence") or "").strip()
        anchor = str(proposal.get("anchor") or "").strip()
        if not found or len(passage) < 40:
            status["no_passage"] += 1
            report.append(
                {
                    "key": key,
                    "ok": False,
                    "reason": "no_passage",
                    "missing": str(proposal.get("missing_reason") or "")[:200],
                }
            )
            time.sleep(args.delay_sec)
            continue

        if not (
            _entity_mentions(passage, enzyme, soft_mentions)
            and _entity_mentions(passage, sub, soft_mentions)
            and _entity_mentions(passage, prod, soft_mentions)
        ):
            status["quote_gate_entities"] += 1
            report.append({"key": key, "ok": False, "reason": "quote_gate_entities", "quote": passage[:160]})
            time.sleep(args.delay_sec)
            continue

        max_span_len = min(args.max_chars, max(800, int(len(passage) * 1.5) + 80))
        span = None
        method = ""
        ratio = 0.0
        norm_text = normalize_for_match(text)

        if 24 <= len(anchor) <= 96 and anchor in text:
            apos = text.find(anchor)
            win_s = max(0, apos - 400)
            win_e = min(len(text), apos + len(anchor) + 800)
            window = text[win_s:win_e]
            if (
                _entity_mentions(window, enzyme, soft_mentions)
                and _entity_mentions(window, sub, soft_mentions)
                and _entity_mentions(window, prod, soft_mentions)
            ):
                span = (win_s, win_e, window, 0.92)
                method = "llm_passage_anchor"

        if span is None and passage in text:
            pos = text.find(passage)
            span = (pos, pos + len(passage), passage, 1.0)
            method = "llm_passage_exact"

        if span is None:
            for locator, name, kw in (
                (lambda: fuzzy_locate(text, passage, min_ratio=0.95), "llm_passage_exact", {}),
                (lambda: fuzzy_locate(text, passage, min_ratio=args.min_ratio), "llm_passage_fuzzy", {}),
                (lambda: locate_by_recall(text, passage, min_recall=0.8), "llm_passage_recall", {}),
                (
                    lambda: compact_gap_locate(text, passage, min_cover=0.7, max_span_factor=1.8),
                    "llm_passage_compact",
                    {},
                ),
            ):
                loc = locator()
                if loc and (loc[1] - loc[0]) <= max_span_len:
                    span = loc
                    method = name
                    break
            if span is None and normalize_for_match(passage) in norm_text:
                loc = fuzzy_locate(text, passage, min_ratio=0.9)
                if loc and (loc[1] - loc[0]) <= max_span_len:
                    span = loc
                    method = "llm_passage_fuzzy"

        if span is None:
            status["locate_failed"] += 1
            report.append({"key": key, "ok": False, "reason": "locate_failed", "quote": passage[:160]})
            time.sleep(args.delay_sec)
            continue

        s_char, e_char, span_text, ratio = span
        if len(span_text) > max_span_len:
            status["gate_span_too_long"] += 1
            report.append({"key": key, "ok": False, "reason": f"gate_span_too_long:{len(span_text)}"})
            time.sleep(args.delay_sec)
            continue
        if not (
            _entity_mentions(span_text, enzyme, soft_mentions)
            and _entity_mentions(span_text, sub, soft_mentions)
            and _entity_mentions(span_text, prod, soft_mentions)
        ):
            status["gate_entities"] += 1
            report.append({"key": key, "ok": False, "reason": "gate_entities", "span": span_text[:160]})
            time.sleep(args.delay_sec)
            continue
        if args.require_catalytic and not _has_catalytic(span_text):
            status["gate_catalytic"] += 1
            report.append({"key": key, "ok": False, "reason": "gate_catalytic"})
            time.sleep(args.delay_sec)
            continue

        section_guess = normalize_section_name(str(proposal.get("section_guess") or ""))
        if section_guess in ("Introduction", "Abstract"):
            status["gate_section"] += 1
            report.append({"key": key, "ok": False, "reason": f"gate_section:{section_guess}"})
            time.sleep(args.delay_sec)
            continue

        status["llm_recovered"] += 1
        report.append(
            {
                "key": key,
                "ok": True,
                "method": method,
                "ratio": round(float(ratio), 3),
                "span": span_text[:220],
            }
        )
        if args.apply:
            _apply_hit(
                row,
                span_text=span_text,
                s_char=int(s_char),
                e_char=int(e_char),
                method=method,
                score=float(ratio),
                md_path=Path(md_path),
                section=section_guess,
                sem="sub_and_prod_in_span",
                claim_hint=passage,
            )
            recovered_idx.append(idx)
            if n % 20 == 0:
                with args.csv.open("w", encoding="utf-8-sig", newline="") as f:
                    w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
                    w.writeheader()
                    w.writerows(rows)
        print(f"       → OK ({method}, r={float(ratio):.2f}, len={len(span_text)})", flush=True)
        time.sleep(args.delay_sec)

    # shared-span demote: keep rows whose enzyme is in the shared window
    if args.apply and recovered_idx:
        groups: dict[tuple[str, str, str], list[int]] = defaultdict(list)
        for i, r in enumerate(rows):
            if (r.get("evidence_align_status") or "") != "aligned":
                continue
            k = (
                (r.get("source_file") or "").strip(),
                (r.get("evidence_start") or "").strip(),
                (r.get("evidence_end") or "").strip(),
            )
            if k[0] and k[1]:
                groups[k].append(i)
        demoted = 0
        for _k, idxs in groups.items():
            if len(idxs) <= 1:
                continue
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
            span0 = rows[idxs[0]].get("evidence_span") or ""
            keepers = [
                i
                for i in idxs
                if _entity_mentions(span0, (rows[i].get("酶") or "").strip(), soft_mentions)
            ]
            if not keepers:
                keepers = [next((i for i in idxs if i in recovered_idx), idxs[0])]
            keep_set = set(keepers)
            for i in idxs:
                if i in keep_set:
                    continue
                rows[i]["evidence_span"] = ""
                rows[i]["evidence_start"] = ""
                rows[i]["evidence_end"] = ""
                rows[i]["span_match_method"] = "unresolved"
                rows[i]["evidence_align_status"] = "unresolved"
                rows[i]["evidence_align_reason"] = "shared_span_demoted_after_passage"
                rows[i]["span_semantic_check"] = "compounds_not_in_span"
                demoted += 1
        status["shared_demoted"] = demoted

    if args.apply:
        with args.csv.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    out_dir = REPO / "output" / "claim_llm"
    out_dir.mkdir(parents=True, exist_ok=True)
    report_path = out_dir / f"passage_recover_{stamp}.json"
    aligned_now = sum(1 for r in rows if (r.get("evidence_align_status") or "") == "aligned")
    payload = {
        "csv": str(args.csv),
        "targets": len(targets),
        "apply": args.apply,
        "llm": args.llm,
        "require_catalytic": args.require_catalytic,
        "status": dict(status),
        "aligned_in_table": aligned_now,
        "report": report[:5000],
    }
    report_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nstats: {dict(status)}")
    print(f"aligned_in_table={aligned_now}")
    print(f"report → {report_path}")


if __name__ == "__main__":
    main()
