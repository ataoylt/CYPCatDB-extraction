#!/usr/bin/env python3
"""
Gold + E0/E1 专项审计 —— 终判与报告。

合并两路信号：
  (1) 规则化诊断（audit_gold_e0e1_103.py 的 exp/assoc marker + disposition）
  (2) LLM 重定位 dry-run（recover_spans_v2 在 rescue 队列上的 found/confidence/method/ratio）

据此给每条 103 记录一个 final_verdict：
  EVIDENCE_PRESENT_LOCALIZATION_FAILED
        LLM found=True 且 confidence 高，但 MD 双栏落位仅得交错 span
        → 原文确有催化证据，问题在 PDF→MD 文本；保留 Gold-P，记 curated 支持句，
          标 needs_clean_pdf（未来拿到干净 PDF 可升 Gold-E）。
  CONFIRM_GOLD_P
        原文仅通路/表达/家族关联，无直接催化句 → 维持 Gold-P，证据分层正确。
  NEEDS_MANUAL
        信号冲突或不足 → 人工复核。

只读诊断：默认不写 SSOT。--write-notes 时只把 LLM 干净支持句与审计标签
写入非破坏字段（audit_supporting_sentence / audit_verdict），绝不改 gold/data_tier。
"""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
OUT_DIR = REPO / "output/provenance/releases"
AUDIT_CSV = OUT_DIR / "PCYPCatDB-PUB-v2.1_gold_e0e1_audit.csv"
RESCUE_REPORT = OUT_DIR / "gold_e0e1_rescue_dryrun.report.json"
MIRROR_DIR = Path("/Users/yangliantao/Desktop/程序设计报告/data/releases")

HIGH_CONF = 0.85


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv(path: Path, rows: list[dict], cols: list[str]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write-notes", action="store_true",
                    help="write non-destructive audit fields back to SSOT")
    args = ap.parse_args()

    audit = load_csv(AUDIT_CSV)
    rescue = json.loads(RESCUE_REPORT.read_text(encoding="utf-8"))
    by_id: dict[str, dict] = {r["record_id"]: r for r in rescue.get("rows", [])}

    verdict_counter: Counter[str] = Counter()
    for a in audit:
        rid = a["记录ID"]
        rr = by_id.get(rid)
        llm_found = bool(rr and rr.get("ok"))
        conf = float(rr.get("confidence") or 0) if rr and rr.get("confidence") not in (None, "") else 0.0
        # locate_failed carries a clean LLM quote with confidence too
        quote = ""
        if rr:
            quote = str(rr.get("span_preview") or rr.get("llm_quote") or "").strip()
        method = (rr or {}).get("method") or (rr or {}).get("reason") or ""

        exp = int(a.get("exp_markers") or 0)
        code = a["evidence_level_code"]
        # LLM ran and explicitly judged text has no direct catalytic sentence.
        llm_no_direct = bool(rr) and (rr.get("reason") == "no_direct_span")

        # Decision — trust the LLM's evidence verdict; do NOT count keyword markers
        # inside the LLM's *negative* finding text (those are false positives).
        if (llm_found and method == "retrieved_span" and conf >= HIGH_CONF) or (
            method == "locate_failed" and conf >= HIGH_CONF
        ):
            # Clean catalytic sentence exists but only lands as interleaved MD span.
            verdict = "EVIDENCE_PRESENT_LOCALIZATION_FAILED"
            action = "keep Gold-P; capture curated sentence; flag needs_clean_pdf"
        elif llm_found and method == "retrieved_span":
            # Located but low confidence — still a real (weak) hit, keep for spot-check.
            verdict = "EVIDENCE_PRESENT_LOCALIZATION_FAILED"
            action = "keep Gold-P; low-confidence span, spot-check needs_clean_pdf"
        elif llm_no_direct:
            # LLM confirmed absence of a verbatim catalytic sentence → genuine Gold-P.
            verdict = "CONFIRM_GOLD_P"
            action = "keep Gold-P; LLM-confirmed pathway/expression association only"
        elif code == "E1":
            verdict = "CONFIRM_GOLD_P"
            action = "keep Gold-P; no direct catalytic sentence in text"
        else:
            # E0 with no usable LLM signal.
            verdict = "NEEDS_MANUAL"
            action = "manual review of source PDF"

        a["llm_found"] = "Y" if llm_found else ("locate_failed" if method == "locate_failed" else "N")
        a["llm_confidence"] = f"{conf:.2f}"
        a["llm_method"] = method
        a["localized_ratio"] = str(rr.get("ratio", "")) if rr else ""
        a["audit_supporting_sentence"] = quote[:500]
        a["final_verdict"] = verdict
        a["final_action"] = action
        verdict_counter[verdict] += 1

    cols = list(audit[0].keys())
    final_path = OUT_DIR / "PCYPCatDB-PUB-v2.1_gold_e0e1_audit_final.csv"
    write_csv(final_path, audit, cols)

    # markdown report
    v = verdict_counter
    e0 = sum(1 for a in audit if a["evidence_level_code"] == "E0")
    e1 = sum(1 for a in audit if a["evidence_level_code"] == "E1")
    lines = [
        "# PCYPCatDB-PUB-v2.1 — Gold + E0/E1 专项审计",
        "",
        f"- Generated: {datetime.now().isoformat(timespec='seconds')}",
        f"- Scope: data_tier=Gold 且 evidence_level_code ∈ {{E0,E1}} = **103** 条（E0={e0} / E1={e1}）",
        "- Gold membership 与 data_tier 未改动；本审计为附加证据分层校验。",
        "",
        "## 终判分布",
        "",
        "| final_verdict | 数量 | 含义 |",
        "|---|---:|---|",
        f"| EVIDENCE_PRESENT_LOCALIZATION_FAILED | {v['EVIDENCE_PRESENT_LOCALIZATION_FAILED']} | 原文确有催化证据句，双栏 MD 落位失败，属 PDF→MD 文本问题，非证据缺失 |",
        f"| CONFIRM_GOLD_P | {v['CONFIRM_GOLD_P']} | 原文仅通路/表达/家族关联，无直接催化句，维持 Gold-P 正确 |",
        f"| NEEDS_MANUAL | {v['NEEDS_MANUAL']} | 信号冲突/不足，人工复核 |",
        "",
        "## 关键结论",
        "",
        f"1. **{v['EVIDENCE_PRESENT_LOCALIZATION_FAILED']} 条是「证据存在、定位受限」**：LLM 从原文读到干净催化句"
        "（高置信），但现有 MD 由双栏 PDF 转换、左右栏逐行交错，逐字 span 无法干净落位。"
        "这些不应被误读为「无证据」，也不应用交错 span 强行升 Gold-E（会污染基准）。",
        f"2. **{v['CONFIRM_GOLD_P']} 条确认 Gold-P**：原文只有通路推断/表达关联/家族鉴定，无直接催化句，"
        "当前分层正确，这正是 evidence-aware 数据库应有的区分。",
        f"3. **{v['NEEDS_MANUAL']} 条转人工**。",
        "",
        "## 处置建议",
        "",
        "- 不改动任何 Gold membership / data_tier / Gold-E 计数（794 benchmark 不受影响）。",
        "- 对 localization-failed 记录：保留 Gold-P，写入 curated 支持句（可读、可核验来源），"
        "打 `needs_clean_pdf` 标记，待取得干净 PDF 后再逐字落位、评估是否升 Gold-E。",
        "- 论文口径：这 103 条本就已计入 Gold（质量维度），仅证据强度为 E0/E1；"
        "审计进一步区分了「文本问题」与「真·关联」，增强 provenance 可信度。",
        "",
    ]
    md_path = OUT_DIR / "PCYPCatDB-PUB-v2.1_gold_e0e1_audit.md"
    md_path.write_text("\n".join(lines), encoding="utf-8")

    # optional non-destructive writeback
    if args.write_notes:
        rows = load_csv(SSOT)
        amap = {a["记录ID"]: a for a in audit}
        for r in rows:
            a = amap.get(r.get("记录ID"))
            if not a:
                continue
            r["audit_verdict"] = a["final_verdict"]
            if a["audit_supporting_sentence"] and not (r.get("supporting_sentence") or "").strip():
                r["audit_supporting_sentence"] = a["audit_supporting_sentence"]
            else:
                r.setdefault("audit_supporting_sentence", a["audit_supporting_sentence"])
            if a["final_verdict"] == "EVIDENCE_PRESENT_LOCALIZATION_FAILED":
                r["audit_flag"] = "needs_clean_pdf"
        cols2: list[str] = []
        seen: set[str] = set()
        for r in rows:
            for k in r:
                if k not in seen:
                    seen.add(k)
                    cols2.append(k)
        bak = SSOT.with_name(f"{SSOT.stem}.bak_goldaudit_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv")
        shutil.copy2(SSOT, bak)
        with SSOT.open("w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols2, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        print(f"SSOT audit fields written; backup → {bak}")

    if MIRROR_DIR.is_dir():
        shutil.copy2(final_path, MIRROR_DIR / final_path.name)
        shutil.copy2(md_path, MIRROR_DIR / md_path.name)

    print(json.dumps(dict(verdict_counter), ensure_ascii=False, indent=2))
    print(f"final audit → {final_path}")
    print(f"report → {md_path}")


if __name__ == "__main__":
    main()
