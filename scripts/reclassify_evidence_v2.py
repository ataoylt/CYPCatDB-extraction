#!/usr/bin/env python3
"""
Evidence Recovery v2 — 抽检修正 + no_direct_span 重分类。

A. 修正 retrieved_span 错标：
   v2 落位后又跑了一次标准 resolver，部分 span 被清空但标签遗留。
   - evidence_span 为空的 retrieved_span → evidence_status=locate_failed / evidence_level=needs_manual
   - 仍有 span 的按 token 重合度打质量分：retrieved_high / retrieved_low

B. no_direct_span 重分类为：
   - expression_correlation  （文中只有基因表达/转录/上调证据）
   - pathway_supported       （通路推断/家族鉴定/候选基因/综述引用，无直接催化句）
   写入 evidence_level；evidence_status 保持 no_direct_span（可核验来源标签）。

默认 dry-run；--apply 写回 SSOT（带备份）。
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"

EXPRESSION_KW = [
    "表达上调", "表达下调", "表达分析", "表达模式", "基因表达", "上调", "下调",
    "转录", "共表达", "expression", "transcript", "co-express", "upregulat",
    "downregulat", "rna-seq", "qrt-pcr", "qpcr", "wgcna", "相关性", "correlat",
]
PATHWAY_KW = [
    "通路", "pathway", "推断", "预测", "注释", "分类", "鉴定", "候选基因", "候选",
    "家族", "family", "identif", "annotat", "predict", "phylogen", "系统发育",
    "综述", "review", "引用", "cited", "clade", "homolog", "同源",
]


def _load(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _reason_of(row: dict[str, str]) -> str:
    m = re.search(r"evidence_v2:no_direct_span:(.*)$", row.get("ai_notes") or "")
    return m.group(1) if m else ""


def _classify_reason(reason: str) -> str:
    low = reason.lower()
    exp = sum(1 for k in EXPRESSION_KW if k in reason or k in low)
    pat = sum(1 for k in PATHWAY_KW if k in reason or k in low)
    # 表达证据优先（更具体）；否则归通路支持
    if exp > 0 and exp >= pat:
        return "expression_correlation"
    return "pathway_supported"


def _token_overlap(span: str, sent: str) -> float:
    from span_resolver import normalize_for_match

    st = {t for t in normalize_for_match(sent).split() if len(t) >= 4}
    sp = {t for t in normalize_for_match(span).split() if len(t) >= 4}
    if not st:
        return 0.0
    return len(st & sp) / len(st)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--apply", action="store_true")
    args = ap.parse_args()

    rows = _load(SSOT)
    for r in rows:
        r.setdefault("evidence_level", "")

    fix = Counter()
    recl = Counter()

    for r in rows:
        lvl = (r.get("evidence_level") or "").strip()
        status = (r.get("evidence_status") or "").strip()

        # A. retrieved_span 修正
        if lvl == "retrieved_span":
            span = (r.get("evidence_span") or "").strip()
            if not span:
                r["evidence_status"] = "locate_failed"
                r["evidence_level"] = "needs_manual"
                fix["retrieved_empty→locate_failed"] += 1
            else:
                ov = _token_overlap(span, r.get("supporting_sentence") or "")
                if ov >= 0.6:
                    r["evidence_level"] = "retrieved_high"
                    fix["retrieved_high"] += 1
                else:
                    r["evidence_level"] = "retrieved_low"
                    fix["retrieved_low"] += 1

        # B. no_direct_span 重分类
        if status == "no_direct_span":
            cat = _classify_reason(_reason_of(r))
            r["evidence_level"] = cat
            recl[cat] += 1

    print("== A. retrieved_span 修正 ==")
    for k, v in fix.items():
        print(f"  {k}: {v}")
    print("\n== B. no_direct_span 重分类 ==")
    for k, v in recl.items():
        print(f"  {k}: {v}")
    print(f"  total reclassified: {sum(recl.values())}")

    if args.apply:
        cols: list[str] = []
        seen: set[str] = set()
        for r in rows:
            for k in r:
                if k not in seen:
                    seen.add(k)
                    cols.append(k)
        bak = SSOT.with_name(f"{SSOT.stem}.bak_reclass_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv")
        shutil.copy2(SSOT, bak)
        with SSOT.open("w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        print(f"\nAPPLIED → {SSOT}\nbackup → {bak}")
    else:
        print("\n(dry-run; add --apply to write)")


if __name__ == "__main__":
    main()
