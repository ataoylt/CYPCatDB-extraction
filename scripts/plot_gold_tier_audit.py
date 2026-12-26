#!/usr/bin/env python3
"""Gold / gold_tier / mass_check 口径对照图（答辩用）."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

plt.rcParams["font.sans-serif"] = ["PingFang SC", "Arial Unicode MS", "Heiti SC", "SimHei", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "output/releases/PCYPCatDB_modular/tier_audit.json"
OUT_DIR = Path("/Users/yangliantao/Desktop/程序设计报告/figures/proposal")
OUT = OUT_DIR / "fig_gold_tier_definitions.png"


def main() -> None:
    audit = json.loads(AUDIT.read_text(encoding="utf-8"))
    ct = audit["cross_tab"]
    rec = audit["recommended_public_figure"]

    fig, ax = plt.subplots(figsize=(10, 5.5))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6)
    ax.axis("off")

    ax.text(5, 5.5, "PCYPCatDB 数据分层口径（答辩统一版）", ha="center", fontsize=16, fontweight="bold")

    boxes = [
        (0.4, 3.6, "全库事件", rec["total_events"], "#E8EEF4", "3538 条催化事件"),
        (2.6, 3.6, "data_tier = Gold", ct["data_tier_Gold_count"], "#2E7D6B", "正式发布口径\n物种+实验+SMILES+ΔMass"),
        (4.8, 3.6, "Gold + RC", rec["Gold_with_RC_complete"], "#3CAEA3", "Gold-E\n双路径 RC 完整"),
        (7.0, 3.6, "ML Benchmark", rec["Gold_E_benchmark"], "#F6A01A", "794 条\nEngine B 主基准"),
    ]
    for x, y, title, val, color, note in boxes:
        rect = mpatches.FancyBboxPatch((x, y), 1.8, 1.2, boxstyle="round,pad=0.05", fc=color, ec="#333", lw=1.2)
        ax.add_patch(rect)
        ax.text(x + 0.9, y + 0.85, title, ha="center", va="center", fontsize=10, fontweight="bold")
        ax.text(x + 0.9, y + 0.45, str(val), ha="center", va="center", fontsize=18, fontweight="bold")
        ax.text(x + 0.9, y - 0.25, note, ha="center", va="top", fontsize=8, color="#444")

    # arrows
    for x0, x1 in [(2.2, 2.6), (4.4, 4.8), (6.6, 7.0)]:
        ax.annotate("", xy=(x1, 4.2), xytext=(x0, 4.2), arrowprops=dict(arrowstyle="->", lw=1.5))

    # legacy note
    ax.text(
        5, 2.5,
        f"legacy gold_tier=gold: {ct['gold_tier_gold_count']}（ΔMass 旧标签，⊃ data_tier Gold）\n"
        f"mass_check=pass: {audit['mass_check'].get('pass', '?')}（≠ Gold）\n"
        f"chem_consistency PASS: {audit['chem_consistency_status'].get('PASS', '?')}（结构 QC，独立字段）",
        ha="center", va="top", fontsize=9, color="#333",
        bbox=dict(boxstyle="round", fc="#FFF8E7", ec="#F6A01A", alpha=0.9),
    )

    ax.text(5, 0.4, "答辩主数字请用 data_tier=Gold（1169）；794 为 ML 子集", ha="center", fontsize=10, style="italic")

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Wrote {OUT}")


if __name__ == "__main__":
    main()
