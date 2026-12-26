#!/usr/bin/env python3
"""
Gold + E0/E1 专项审计（103 条）。

对象：data_tier=Gold 且 evidence_level_code ∈ {E0, E1} 的 103 条弱证据 Gold。
  E0 (37) = unresolved / locate_failed（多为「LLM 读到句子但双栏 MD 落位失败」）
  E1 (66) = no_direct_evidence / pathway_inference（原文确无直接催化句）

阶段 1（本脚本，确定性、不改 SSOT）：
  - 对每条判定失败模式；
  - 从 ai_notes / supporting_sentence 检测实验标记（in vitro / 异源重构 / microsomes …）
    与关联标记（表达 / 候选基因 / 家族鉴定 …）；
  - 给出 rule-based 处置建议：
      RESCUE_LOCATE   E0，含真实实验描述 → 应重定位，疑似被误降级
      CONFIRM_GOLD_P  含通路/关联证据但无直接催化句 → 维持 Gold-P
      NEEDS_MANUAL    信号不足 → 人工复核
  - 导出 queue + 审计表 + 摘要。

用法：默认只诊断输出；不写回 SSOT。
"""

from __future__ import annotations

import csv
import re
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
OUT_DIR = REPO / "output/provenance/releases"
QUEUE_DIR = REPO / "output/provenance/queues"

EXPERIMENTAL_MARKERS = [
    "in vitro", "microsome", "microsomal", "recombinant", "purified",
    "enzyme assay", "incubated", "incubation", "converts", "converted",
    "catalyz", "catalys", "heterologous", "n. benthamiana", "nicotiana benthamiana",
    "yeast", "s. cerevisiae", "cerevisiae", "reconstitut", "co-express", "coexpress",
    "transient expression", "agroinfiltrat", "kinetic", "km ", "kcat", "产物", "体外",
    "重组", "微粒体", "异源", "酵母", "催化", "孵育",
]
ASSOCIATION_MARKERS = [
    "candidate gene", "候选基因", "expression", "表达", "transcript", "转录",
    "co-expression network", "共表达", "phylogen", "系统发育", "identif", "鉴定",
    "annotat", "注释", "family", "家族", "homolog", "同源", "predict", "预测",
    "clade", "review", "综述", "correlat", "相关",
]


def load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write_csv(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def llm_finding(row: dict[str, str]) -> str:
    """Recover the LLM's own textual finding from ai_notes (v2 rescue leaves it there)."""
    note = row.get("ai_notes") or ""
    m = re.search(r"no_direct_span:(.*)$", note)
    if m:
        return m.group(1).strip()
    # E0 locate_failed keeps the extracted description at the tail of ai_notes
    cleaned = re.sub(r"^(ation;\s*|tion;\s*)+", "", note).strip()
    return cleaned[-400:]


def count_markers(text: str, markers: list[str]) -> int:
    low = text.lower()
    return sum(1 for m in markers if m in low or m in text)


def disposition(row: dict[str, str]) -> tuple[str, int, int, str]:
    code = row.get("evidence_level_code") or ""
    finding = llm_finding(row)
    corpus = " ".join(
        str(row.get(k) or "")
        for k in ("supporting_sentence", "evidence_claim", "evidence_span")
    ) + " " + finding
    exp = count_markers(corpus, EXPERIMENTAL_MARKERS)
    assoc = count_markers(corpus, ASSOCIATION_MARKERS)
    detail = (row.get("evidence_status_detail") or "").strip()

    if code == "E0":
        # unresolved / locate_failed: if a real experimental description is present,
        # this is a localization miss, not absence of evidence.
        if exp >= 2 and exp >= assoc:
            return "RESCUE_LOCATE", exp, assoc, "E0 locate_failed 但含实验描述，疑似误降级，应重定位"
        if exp >= 1:
            return "RESCUE_LOCATE", exp, assoc, "E0 含实验线索，尝试重定位后再判"
        return "NEEDS_MANUAL", exp, assoc, "E0 无明显实验线索，人工核对原文"
    # E1 no_direct_evidence / pathway_inference
    if exp >= 2 and exp > assoc:
        return "RESCUE_LOCATE", exp, assoc, "E1 被判无直接证据但含较强实验描述，复核是否可回收"
    if assoc >= 1 or exp == 0:
        return "CONFIRM_GOLD_P", exp, assoc, "原文仅通路/表达/家族关联，无直接催化句，维持 Gold-P"
    return "NEEDS_MANUAL", exp, assoc, "证据信号弱，人工复核"


AUDIT_COLS = [
    "记录ID", "PubMed_ID", "酶", "基因", "底物", "产物", "reaction_type",
    "data_tier", "gold_evidence_class", "evidence_level_code", "evidence_status",
    "evidence_status_detail", "curated_evidence_type", "original_evidence_type",
    "exp_markers", "assoc_markers", "disposition", "disposition_reason",
    "llm_finding", "source_artifact_path",
]


def main() -> None:
    rows = load_csv(SSOT)
    sub = [
        r for r in rows
        if (r.get("data_tier") or "") == "Gold"
        and (r.get("evidence_level_code") or "") in ("E0", "E1")
    ]

    audit = []
    disp_counter: Counter[str] = Counter()
    disp_by_code: dict[str, Counter] = {"E0": Counter(), "E1": Counter()}
    for r in sub:
        disp, exp, assoc, reason = disposition(r)
        disp_counter[disp] += 1
        disp_by_code[r.get("evidence_level_code")][disp] += 1
        audit.append({
            "记录ID": r.get("记录ID", ""),
            "PubMed_ID": r.get("PubMed_ID", ""),
            "酶": r.get("酶", ""),
            "基因": r.get("基因", ""),
            "底物": r.get("底物", ""),
            "产物": r.get("产物", ""),
            "reaction_type": r.get("reaction_type", ""),
            "data_tier": r.get("data_tier", ""),
            "gold_evidence_class": r.get("gold_evidence_class", ""),
            "evidence_level_code": r.get("evidence_level_code", ""),
            "evidence_status": r.get("evidence_status", ""),
            "evidence_status_detail": r.get("evidence_status_detail", ""),
            "curated_evidence_type": r.get("curated_evidence_type", ""),
            "original_evidence_type": r.get("original_evidence_type", ""),
            "exp_markers": exp,
            "assoc_markers": assoc,
            "disposition": disp,
            "disposition_reason": reason,
            "llm_finding": llm_finding(r)[:500],
            "source_artifact_path": r.get("source_artifact_path", ""),
        })

    QUEUE_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    queue_path = QUEUE_DIR / "queue_gold_e0e1_103.csv"
    audit_path = OUT_DIR / "PCYPCatDB-PUB-v2.1_gold_e0e1_audit.csv"
    write_csv(queue_path, [{"记录ID": a["记录ID"]} for a in audit], ["记录ID"])
    write_csv(audit_path, audit, AUDIT_COLS)

    # RESCUE queue for the LLM re-localization pass
    rescue = [a for a in audit if a["disposition"] == "RESCUE_LOCATE"]
    write_csv(QUEUE_DIR / "queue_gold_e0e1_rescue.csv",
              [{"记录ID": a["记录ID"]} for a in rescue], ["记录ID"])

    print(f"Gold E0/E1 audited: {len(sub)}")
    print(f"  E0={sum(1 for r in sub if r.get('evidence_level_code')=='E0')} "
          f"E1={sum(1 for r in sub if r.get('evidence_level_code')=='E1')}")
    print("disposition:", dict(disp_counter))
    print("  E0:", dict(disp_by_code["E0"]))
    print("  E1:", dict(disp_by_code["E1"]))
    print(f"rescue queue: {len(rescue)}")
    print(f"queue → {queue_path}")
    print(f"audit → {audit_path}")


if __name__ == "__main__":
    main()
