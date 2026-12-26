#!/usr/bin/env python3
"""
Recover missing evidence_span for Queue B with DeepSeek / OpenAI-compatible LLM.

The LLM only proposes verbatim quote hints from the full article text. The local
span_resolver then re-locates the quote, computes offsets/hash, and applies the
normal Gold gate. Default mode is dry-run; use --apply to write back to SSOT.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any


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


def _target_payload(row: dict[str, str]) -> dict[str, str]:
    return {
        "record_id": row.get("记录ID") or "",
        "pmid": row.get("PubMed_ID") or "",
        "title": row.get("文献标题") or "",
        "organism": row.get("source_organism") or "",
        "gene": row.get("基因") or row.get("酶") or "",
        "enzyme": row.get("酶") or row.get("基因") or "",
        "substrate": row.get("底物") or "",
        "product": row.get("产物") or "",
        "reaction_type": row.get("reaction_type") or "",
        "evidence_type": row.get("evidence_type") or "",
    }


def _max_chars() -> int:
    raw = (os.environ.get("P450_SPAN_RECOVERY_MAX_CHARS") or "").strip()
    try:
        return int(raw) if raw else 60000
    except ValueError:
        return 60000


def _article_text(row: dict[str, str], repo_root: Path) -> tuple[str, Path | None]:
    from span_resolver import resolve_md_path

    md_path = resolve_md_path(
        repo_root,
        str(row.get("source_file") or ""),
        str(row.get("PubMed_ID") or ""),
    )
    if md_path is None or not md_path.is_file():
        return "", None
    text = md_path.read_text(encoding="utf-8", errors="ignore")
    return text[: _max_chars()], md_path


def _prompt(row: dict[str, str], article_text: str, filename: str) -> list[dict[str, str]]:
    target = _target_payload(row)
    system = (
        "你是植物 CYP450 文献证据定位助手。你必须只根据用户提供的全文寻找证据，"
        "不要编造，不要使用外部知识。只输出合法 JSON，不要 Markdown。"
    )
    user = (
        "任务：为目标催化事件在全文中定位最直接的原文证据句。\n"
        "要求：\n"
        "1. quote_hint 必须是全文中逐字出现的短语或短句，长度 12-220 字符；\n"
        "2. supporting_sentence 尽量逐字复制完整原文句子；\n"
        "3. 证据优先级：\n"
        "   (a) 本文 Results / Materials and Methods 中的直接实验句；\n"
        "   (b) 综述正文中逐字引用、明确描述该酶催化底物→产物的句子"
        "（如 'X et al. showed/ reported/ demonstrated that ... converted ...'）；\n"
        "   (c) Abstract 中的直接陈述。\n"
        "4. 若文章为综述：只要正文中有逐字可核验的引用句描述该反应，found=true，"
        "evidence_source=review_cited；不要求综述作者亲自做实验。\n"
        "5. quote_hint 与 supporting_sentence 必须能在正文中逐字检索到；若不能逐字匹配，必须 found=false。\n"
        "6. 禁止仅凭作者推断、表格编号、或未见原文的二次概括；找不到逐字句则 found=false。\n"
        "7. Claim 必须是连续自然句，禁止把不相邻半句、图注、页眉或参考文献拼在一起。\n"
        "8. 若原文用 exception of / could not / no conversion 否定该酶对该底物，found=false。\n"
        "9. 不要输出推理过程，只输出 JSON 对象。\n\n"
        "输出 JSON schema：\n"
        "{"
        '"found": true/false, '
        '"evidence_source": "primary_experiment|review_cited", '
        '"evidence_claim": "结构化催化断言", '
        '"quote_hint": "全文中逐字出现的定位短语", '
        '"supporting_sentence": "完整原文句子", '
        '"section_name": "Results|Materials and Methods|Abstract|Discussion|Introduction|Unknown", '
        '"confidence": 0.0, '
        '"missing_reason": ""'
        "}\n\n"
        f"目标催化事件：\n{json.dumps(target, ensure_ascii=False)}\n\n"
        f"全文文件：{filename}\n\n"
        f"全文：\n{article_text}\n"
    )
    return [{"role": "system", "content": system}, {"role": "user", "content": user}]


def _quote_verified_in_text(text: str, *candidates: str) -> bool:
    from span_resolver import normalize_for_match

    if not text:
        return False
    norm_text = normalize_for_match(text)
    for raw in candidates:
        q = (raw or "").strip()
        if not q:
            continue
        if q in text:
            return True
        nq = normalize_for_match(q)
        if len(nq) >= 12 and nq in norm_text:
            return True
    return False


def _apply_llm_hint(row: dict[str, str], proposal: dict[str, Any], repo_root: Path) -> tuple[bool, str]:
    from span_resolver import attach_evidence_span, gold_span_gate, is_span_resolved

    if not proposal.get("found"):
        return False, str(proposal.get("missing_reason") or "not_found")
    quote = str(proposal.get("quote_hint") or "").strip()
    sent = str(proposal.get("supporting_sentence") or "").strip()
    claim = str(proposal.get("evidence_claim") or "").strip()
    if len(quote) < 8 and len(sent) < 20:
        return False, "weak_or_empty_quote"

    article_text, _md = _article_text(row, repo_root)
    if not _quote_verified_in_text(article_text, quote, sent):
        return False, "quote_not_in_fulltext"

    if quote:
        row["quote_hint"] = quote
    if sent:
        row["supporting_sentence"] = sent
    if claim:
        row["evidence_claim"] = claim
    if proposal.get("confidence") not in (None, ""):
        row["extraction_confidence"] = str(proposal.get("confidence"))
    proposed_section = str(proposal.get("section_name") or "").strip()
    if proposed_section and proposed_section != "Unknown":
        row["section_name"] = proposed_section
        row["text_section"] = proposed_section

    evidence_source = str(proposal.get("evidence_source") or "").strip().lower()
    if evidence_source == "review_cited":
        row["evidence_attribution"] = "review_cited"
        row["evidence_type"] = "Review_summary"
        note = "evidence:review_cited_span"
        old = (row.get("ai_notes") or "").strip()
        row["ai_notes"] = f"{old}; {note}".strip("; ").strip() if old else note

    # Queue B rows are usually explicitly marked pending; clear stale lifecycle
    # fields so attach_infrastructure_fields can promote successful resolutions.
    row["evidence_status"] = ""
    if (row.get("publication_status") or "") != "excluded":
        row["publication_status"] = ""

    attach_evidence_span(row, repo_root=repo_root)
    if not is_span_resolved(row):
        return False, "local_resolver_unresolved"
    ok, reason = gold_span_gate(row)
    return ok, reason


def main() -> None:
    parser = argparse.ArgumentParser(description="Recover Queue B spans with DeepSeek API")
    parser.add_argument("--csv", type=Path, default=None, help="SSOT CSV (default: canonical)")
    parser.add_argument("--queue", type=Path, default=None, help="Queue B CSV")
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--limit", type=int, default=20)
    parser.add_argument("--offset", type=int, default=0)
    parser.add_argument("--apply", action="store_true", help="Write successful recoveries to SSOT")
    parser.add_argument("--backend", default="deepseek", choices=("deepseek", "openai", "api", "cloud"))
    parser.add_argument("--model", default="", help="Override DEEPSEEK_MODEL / OPENAI_MODEL")
    parser.add_argument("--delay-sec", type=float, default=0.5)
    parser.add_argument("--out", type=Path, default=None, help="JSON report path")
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    os.environ.setdefault("LLM_BACKEND", args.backend)
    if args.model:
        if args.backend == "deepseek":
            os.environ["DEEPSEEK_MODEL"] = args.model
        else:
            os.environ["OPENAI_MODEL"] = args.model

    from llm_retry import llm_call_with_retry
    from p450_data_crew import build_llm
    from provenance_ssot import republish_ssot, resolve_production_csv
    from span_resolver import gold_span_gate

    ssot_path = resolve_production_csv(repo, args.csv)
    with ssot_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
        fieldnames = list(rows[0].keys()) if rows else []
    by_id = {r.get("记录ID", ""): r for r in rows}

    queue_path = args.queue or (repo / "output" / "provenance" / "queues" / "queue_b_span_recovery.csv")
    with queue_path.open(encoding="utf-8-sig", newline="") as f:
        queue = list(csv.DictReader(f))
    queue = queue[args.offset : args.offset + args.limit if args.limit > 0 else None]

    llm = build_llm()
    changed_ids: set[str] = set()
    report_rows: list[dict[str, Any]] = []
    status = Counter()
    before_pass = sum(
        1
        for r in rows
        if (r.get("gold_tier") or r.get("data_tier") or "").strip().lower() == "gold"
        and gold_span_gate(r)[0]
    )

    for i, qrow in enumerate(queue, start=1):
        rid = qrow.get("记录ID") or ""
        row = by_id.get(rid)
        if row is None:
            status["missing_row"] += 1
            continue
        text, md_path = _article_text(row, repo)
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
            report_rows.append({"record_id": rid, "status": "llm_error", "error": str(exc)[:500]})
            row.clear()
            row.update(original)
            continue

        ok, reason = _apply_llm_hint(row, proposal, repo)
        if ok:
            changed_ids.add(rid)
            status["recovered_gate_pass"] += 1
        else:
            status[f"not_recovered:{reason}"] += 1
            row.clear()
            row.update(original)

        report_rows.append(
            {
                "record_id": rid,
                "ok": ok,
                "reason": reason,
                "proposal": proposal,
                "span_match_method": row.get("span_match_method"),
                "section_name": row.get("section_name"),
                "evidence_score": row.get("evidence_score"),
            }
        )
        time.sleep(args.delay_sec)

    after_pass = sum(
        1
        for r in rows
        if (r.get("gold_tier") or r.get("data_tier") or "").strip().lower() == "gold"
        and gold_span_gate(r)[0]
    )
    report = {
        "mode": "apply" if args.apply else "dry_run",
        "queue": str(queue_path),
        "processed": len(queue),
        "changed": len(changed_ids),
        "status": dict(status),
        "gold_gate_pass_before": before_pass,
        "gold_gate_pass_after": after_pass,
        "gold_gate_delta": after_pass - before_pass,
        "rows": report_rows,
    }

    out = args.out or (repo / "output" / "provenance" / "span_recovery_deepseek.report.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"Processed: {len(queue)}")
    print(f"Recovered: {len(changed_ids)}")
    print(f"Gold gate: {before_pass} → {after_pass} (+{after_pass - before_pass})")
    print(f"Report → {out}")

    if args.apply and changed_ids:
        dest, manifest, validation = republish_ssot(
            repo,
            rows,
            fieldnames,
            csv_path=ssot_path,
            changed_ids=changed_ids,
            validate=True,
            refresh_spans=False,
        )
        print(f"SSOT → {dest}")
        print(f"Manifest → {manifest}")
        print(f"Validation errors: {validation.get('error_count', 0)}")


if __name__ == "__main__":
    main()
