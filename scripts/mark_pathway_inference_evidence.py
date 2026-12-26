#!/usr/bin/env python3
"""
Evidence Recovery v2 — Step 1.

Pathway_inference 记录本质上没有直接实验原文证据句，不应算作 "unresolved 待补"。
把它们从 unresolved 缺口中显式移除，改标注为：

  evidence_status = pathway_inferred
  evidence_level  = pathway_supported

默认 dry-run，仅统计；--apply 才写回 SSOT（带时间戳备份）。
"""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"

PATHWAY_STATUS = "pathway_inferred"
PATHWAY_LEVEL = "pathway_supported"


def _load(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _write(path: Path, rows: list[dict[str, str]]) -> None:
    cols: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for k in row:
            if k not in seen:
                seen.add(k)
                cols.append(k)
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--apply", action="store_true")
    ap.add_argument(
        "--include-resolved",
        action="store_true",
        help="也重标注已被 fuzzy 共现命中的 pathway_inference（默认只处理 unresolved）",
    )
    args = ap.parse_args()

    from span_resolver import is_span_resolved

    rows = _load(SSOT)
    if "evidence_level" not in rows[0]:
        for r in rows:
            r.setdefault("evidence_level", "")

    def is_pathway(r: dict[str, str]) -> bool:
        return (r.get("evidence_type") or "").strip() == "Pathway_inference"

    unresolved_before = sum(1 for r in rows if not is_span_resolved(r))

    changed = 0
    touched_tier: Counter[str] = Counter()
    for r in rows:
        if not is_pathway(r):
            continue
        if not args.include_resolved and is_span_resolved(r):
            continue
        if (r.get("evidence_status") or "") == PATHWAY_STATUS and (
            r.get("evidence_level") or ""
        ) == PATHWAY_LEVEL:
            continue
        r["evidence_status"] = PATHWAY_STATUS
        r["evidence_level"] = PATHWAY_LEVEL
        changed += 1
        touched_tier[(r.get("data_tier") or "∅")] += 1

    # unresolved 缺口（排除 pathway_inferred 后）
    def is_recovery_target(r: dict[str, str]) -> bool:
        if is_span_resolved(r):
            return False
        if (r.get("evidence_status") or "") == PATHWAY_STATUS:
            return False
        return True

    recovery_after = sum(1 for r in rows if is_recovery_target(r))

    print(f"unresolved (raw, span-based) before: {unresolved_before}")
    print(f"pathway_inference rows re-labeled:  {changed}")
    print(f"  by data_tier: {dict(touched_tier)}")
    print(f"real recovery targets after exclude pathway_inferred: {recovery_after}")

    if args.apply:
        bak = SSOT.with_name(
            f"{SSOT.stem}.bak_pathway_{datetime.now().strftime('%Y%m%d_%H%M%S')}.csv"
        )
        shutil.copy2(SSOT, bak)
        _write(SSOT, rows)
        print(f"APPLIED → {SSOT}")
        print(f"backup  → {bak}")
    else:
        print("(dry-run; add --apply to write)")


if __name__ == "__main__":
    main()
