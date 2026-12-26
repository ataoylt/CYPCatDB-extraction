#!/usr/bin/env python3
"""LLM quote recovery for unresolved High In vitro/In vivo rows in main table.

Uses DeepSeek/OpenAI to propose verbatim quote_hint/supporting_sentence from MD,
then fuzzy-locates a real MD substring as evidence_span.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import sys
import time
from collections import Counter
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))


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


def _soft_sem(span: str, sub: str, prod: str) -> str:
    from entity_aliases import build_entity_aliases, sentence_mentions_any

    ea = build_entity_aliases({"底物": sub, "产物": prod})
    sub_a = (ea.get("substrate") or {}).get("aliases") or [sub]
    prod_a = (ea.get("product") or {}).get("aliases") or [prod]
    ss = sentence_mentions_any(span, sub_a)
    sp = sentence_mentions_any(span, prod_a)
    if ss and sp:
        return "sub_and_prod_in_span"
    if ss or sp:
        return "partial_in_span"
    return "compounds_not_in_span"


def _compact_alnum(text: str) -> tuple[str, list[int]]:
    """Lowercase alnum-only string + map compact index → original char index."""
    out: list[str] = []
    mapping: list[int] = []
    for i, ch in enumerate(text or ""):
        if ch.isalnum():
            out.append(ch.lower())
            mapping.append(i)
    return "".join(out), mapping


def compact_gap_locate(
    md_text: str,
    target: str,
    *,
    chunk: int = 14,
    min_cover: float = 0.45,
    max_span_factor: float = 4.0,
) -> tuple[int, int, str, float] | None:
    """Locate quote despite glued words / interleaved page chrome.

    Matches short compact chunks of the LLM quote in the MD compact stream,
    then returns the minimal original MD window covering those hits.
    """
    c_md, map_md = _compact_alnum(md_text)
    c_tgt, _ = _compact_alnum(target)
    if len(c_tgt) < 24 or len(c_md) < 24:
        return None

    # exact compact first (handles glue-only, no interleaving)
    for frac in (1.0, 0.9, 0.75, 0.6):
        L = int(len(c_tgt) * frac)
        if L < 24:
            continue
        frag = c_tgt[:L]
        pos = c_md.find(frag)
        if pos >= 0:
            s = map_md[pos]
            e = map_md[min(len(map_md) - 1, pos + L - 1)] + 1
            return s, e, md_text[s:e], float(frac)

    step = max(4, chunk // 2)
    hits: list[tuple[int, int]] = []  # compact start,end
    covered = 0
    i = 0
    while i + chunk <= len(c_tgt):
        frag = c_tgt[i : i + chunk]
        pos = c_md.find(frag)
        if pos >= 0:
            hits.append((pos, pos + chunk))
            covered += chunk
            i += chunk
        else:
            i += step
    if not hits:
        return None
    cover = covered / len(c_tgt)
    if cover < min_cover:
        return None
    c_s = min(h[0] for h in hits)
    c_e = max(h[1] for h in hits)
    # reject absurdly wide windows (likely false anchors)
    max_compact = int(len(c_tgt) * max_span_factor) + 40
    if c_e - c_s > max_compact:
        # keep densest cluster: greedily take hits near first
        cluster = [hits[0]]
        for h in hits[1:]:
            if h[0] - cluster[0][0] <= max_compact:
                cluster.append(h)
        c_s = min(h[0] for h in cluster)
        c_e = max(h[1] for h in cluster)
        covered2 = sum(h[1] - h[0] for h in cluster)
        cover = covered2 / len(c_tgt)
        if cover < min_cover:
            return None
    s = map_md[c_s]
    e = map_md[min(len(map_md) - 1, c_e - 1)] + 1
    span = md_text[s:e]
    if len(span) < 20:
        return None
    return s, e, span, cover


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", type=Path, default=REPO / "output/reactions_from_downloaded_pdfs.csv")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--backend", default="deepseek", choices=("deepseek", "openai", "api", "cloud"))
    ap.add_argument("--delay-sec", type=float, default=0.35)
    ap.add_argument("--min-ratio", type=float, default=0.78)
    ap.add_argument(
        "--also-medium",
        action="store_true",
        help="Also include Medium confidence In vitro/In vivo",
    )
    args = ap.parse_args()

    _load_dotenv(REPO / ".env")
    os.environ.setdefault("LLM_BACKEND", args.backend)
    os.environ.setdefault("P450_SPAN_RECOVERY_MAX_CHARS", "120000")

    import importlib.util

    from llm_retry import llm_call_with_retry
    from p450_data_crew import build_llm
    from span_resolver import normalize_for_match

    def _load_script(name: str):
        path = REPO / "scripts" / f"{name}.py"
        spec = importlib.util.spec_from_file_location(name, path)
        if spec is None or spec.loader is None:
            raise RuntimeError(f"Cannot load {path}")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    deepseek = _load_script("recover_spans_deepseek")
    v2 = _load_script("recover_spans_v2")
    _article_text = deepseek._article_text
    _parse_json_object = deepseek._parse_json_object
    _prompt = deepseek._prompt
    fuzzy_locate = v2.fuzzy_locate
    locate_by_recall = v2.locate_by_recall

    def _row_for_llm(r: dict[str, str]) -> dict[str, str]:
        """Adapt main-table fields to recover_spans_deepseek helpers."""
        out = dict(r)
        lit = (out.get("文献ID") or "").strip()
        pmid = ""
        if "PMID:" in lit.upper():
            part = lit.split(";")[0]
            pmid = part.split(":", 1)[-1].strip()
        elif lit.isdigit():
            pmid = lit
        elif (out.get("source_file") or "").endswith(".pdf"):
            pmid = Path(out["source_file"]).stem
        out["PubMed_ID"] = pmid or out.get("PubMed_ID") or ""
        out["记录ID"] = (
            out.get("记录ID")
            or f"{out.get('source_file')}|{out.get('酶')}|{out.get('底物')}|{out.get('产物')}"
        )
        return out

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
        "span_literal_match",
        "span_semantic_check",
        "evidence_align_status",
        "evidence_align_reason",
        "extraction_confidence",
        "section_name",
        "text_section",
    ):
        if col not in fields:
            fields.append(col)

    confs = {"High", "Medium"} if args.also_medium else {"High"}
    targets = [
        i
        for i, r in enumerate(rows)
        if (r.get("evidence_align_status") or "") == "unresolved"
        and (r.get("confidence") or "") in confs
        and (r.get("evidence_type") or "") in ("In vitro", "In vivo")
    ]
    targets = targets[args.offset : (args.offset + args.limit) if args.limit > 0 else None]

    print(f"Targets: {len(targets)} (apply={args.apply})", flush=True)
    if not targets:
        return

    llm = build_llm()
    status: Counter[str] = Counter()
    report_rows: list[dict] = []
    changed = 0

    if args.apply:
        backup = args.csv.with_name(f"{args.csv.stem}.pre_quote_recover_{stamp}.bak.csv")
        shutil.copy2(args.csv, backup)
        print(f"Backup → {backup}", flush=True)

    for n, idx in enumerate(targets, 1):
        row = rows[idx]
        key = f"{row.get('source_file')}|{row.get('酶')}|{row.get('底物')}|{row.get('产物')}"
        print(
            f"[{n}/{len(targets)}] {row.get('source_file')} {row.get('酶')} "
            f"{row.get('底物')}→{row.get('产物')}",
            flush=True,
        )
        llm_row = _row_for_llm(row)
        text, md_path = _article_text(llm_row, REPO)
        if not text or md_path is None:
            status["missing_md"] += 1
            report_rows.append({"key": key, "ok": False, "reason": "missing_md"})
            continue

        try:
            raw = llm_call_with_retry(llm, _prompt(llm_row, text, md_path.name))
            proposal = _parse_json_object(raw)
        except Exception as exc:
            status["llm_error"] += 1
            report_rows.append({"key": key, "ok": False, "reason": "llm_error", "error": str(exc)[:240]})
            time.sleep(args.delay_sec)
            continue

        found = bool(proposal.get("found"))
        quote = str(proposal.get("quote_hint") or "").strip()
        sent = str(proposal.get("supporting_sentence") or "").strip()
        candidate = sent if len(sent) >= len(quote) else quote

        if not found or len(candidate) < 12:
            status["no_direct_span"] += 1
            if args.apply:
                row["evidence_align_reason"] = f"llm_no_direct:{str(proposal.get('missing_reason') or '')[:120]}"
            report_rows.append(
                {
                    "key": key,
                    "ok": False,
                    "reason": "no_direct_span",
                    "missing_reason": str(proposal.get("missing_reason") or "")[:200],
                }
            )
            time.sleep(args.delay_sec)
            continue

        method = None
        span = None
        norm_text = normalize_for_match(text)
        for cand in [c for c in (candidate, sent, quote) if c and len(c) >= 12]:
            if cand in text:
                pos = text.find(cand)
                span = (pos, pos + len(cand), cand, 1.0)
                method = "verified_span"
                break
            if normalize_for_match(cand) in norm_text:
                loc = fuzzy_locate(text, cand, min_ratio=0.95)
                if loc:
                    span = loc
                    method = "verified_span"
                    break
            loc = fuzzy_locate(text, cand, min_ratio=args.min_ratio)
            if loc:
                span = loc
                method = "retrieved_span"
                break
            loc = locate_by_recall(text, cand, min_recall=0.78)
            if loc:
                span = loc
                method = "retrieved_span"
                break
            loc = compact_gap_locate(text, cand, min_cover=0.42)
            if loc:
                span = loc
                method = "retrieved_span"
                break

        if method is None or span is None:
            status["locate_failed"] += 1
            report_rows.append(
                {"key": key, "ok": False, "reason": "locate_failed", "llm_quote": candidate[:180]}
            )
            time.sleep(args.delay_sec)
            continue

        s_char, e_char, span_text, ratio = span
        status[method] += 1
        if args.apply:
            row["evidence_span"] = span_text
            row["evidence_start"] = str(s_char)
            row["evidence_end"] = str(e_char)
            row["quote_hint"] = quote or span_text
            row["supporting_sentence"] = sent or span_text
            claim = str(proposal.get("evidence_claim") or "").strip()
            if claim:
                row["evidence_claim"] = claim
            row["source_artifact_path"] = str(md_path.resolve())
            row["span_match_method"] = "llm_quote" if method == "verified_span" else "llm_fuzzy_locate"
            row["span_literal_match"] = "exact"
            row["span_semantic_check"] = _soft_sem(span_text, row.get("底物") or "", row.get("产物") or "")
            row["evidence_align_status"] = "aligned"
            row["evidence_align_reason"] = f"quote_recover:{method}:{ratio:.2f}"
            if proposal.get("confidence") not in (None, ""):
                row["extraction_confidence"] = str(proposal.get("confidence"))
            sec = str(proposal.get("section_name") or "").strip()
            if sec and sec != "Unknown":
                row["section_name"] = sec
                row["text_section"] = sec
            changed += 1

        report_rows.append(
            {
                "key": key,
                "ok": True,
                "method": method,
                "ratio": round(ratio, 3),
                "semantic": _soft_sem(span_text, row.get("底物") or "", row.get("产物") or ""),
                "span_preview": span_text[:160],
            }
        )
        time.sleep(args.delay_sec)

    if args.apply:
        with args.csv.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    align = Counter(r.get("evidence_align_status") for r in rows)
    summary = {
        "mode": "apply" if args.apply else "dry_run",
        "processed": len(targets),
        "changed": changed,
        "status": dict(status),
        "final_align_status": dict(align),
        "strict_semantic": sum(
            1 for r in rows if r.get("span_semantic_check") == "sub_and_prod_in_span"
        ),
    }
    out = REPO / "output/table_clean" / f"quote_recover_{stamp}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps({"summary": summary, "rows": report_rows}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    print(f"Report → {out}")


if __name__ == "__main__":
    main()
