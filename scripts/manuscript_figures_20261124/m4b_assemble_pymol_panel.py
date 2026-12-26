#!/usr/bin/env python3
"""Assemble the PyMOL structure panel into a single labelled figure.

Takes the individual PyMOL renders produced by `m4_pymol_render.py` and
lays them out as a publication panel, with each structure captioned by
CYP name, organism, accession and structural source (experimental crystal
structure vs AlphaFold predicted model).

    python scripts/manuscript_figures_20261124/m4b_assemble_pymol_panel.py
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
OUT = ROOT / "outputs/manuscript_figures_20261124"
PY = OUT / "pymol"
MM = 1 / 25.4

INK = "#1A1A1A"
GREY = "#4D4D4D"
ACCENT = "#0072B2"


def setup_fonts() -> str:
    available = {f.name for f in font_manager.fontManager.ttflist}
    for name in ["Hiragino Sans GB", "Songti SC", "PingFang HK",
                 "Arial Unicode MS", "Heiti SC"]:
        if name in available:
            plt.rcParams["font.family"] = "sans-serif"
            plt.rcParams["font.sans-serif"] = [name, "Helvetica", "Arial",
                                               "DejaVu Sans"]
            plt.rcParams["axes.unicode_minus"] = False
            return name
    plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    return "DejaVu Sans"


def main():
    setup_fonts()
    jp = PY / "rendered_structures.json"
    if not jp.exists():
        print("run m4_pymol_render.py first")
        return
    recs = json.loads(jp.read_text(encoding="utf-8"))
    # experimental structures first
    exp = [r for r in recs if r["source"] == "RCSB_PDB_EXPERIMENTAL"]
    pred = [r for r in recs if r["source"] != "RCSB_PDB_EXPERIMENTAL"]
    shown = (exp + pred)[:12]
    print(f"panel: {len(exp)} experimental + {len(pred)} predicted; "
          f"showing {len(shown)}")

    ncol = 4
    nrow = (len(shown) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol,
                             figsize=(183 * MM, (nrow * 44) * MM))
    fig.patch.set_facecolor("white")
    for idx, ax in enumerate(axes.flat):
        ax.axis("off")
        if idx >= len(shown):
            continue
        r = shown[idx]
        p = PY / r["file"]
        if not p.exists():
            continue
        ax.imshow(plt.imread(p))
        is_exp = r["source"] == "RCSB_PDB_EXPERIMENTAL"
        tag = (r.get("pdb_entry") or r.get("accession") or "")
        ax.set_title(f"{r.get('cyp_name')}", fontsize=8.5, fontweight="bold",
                     color=INK, pad=2)
        ax.text(0.5, -0.02, f"{r.get('organism')}",
                transform=ax.transAxes, ha="center", va="top", fontsize=6.5,
                color=GREY)
        ax.text(0.5, -0.075, f"{tag}　{'晶体结构' if is_exp else 'AlphaFold 预测'}",
                transform=ax.transAxes, ha="center", va="top", fontsize=6.5,
                color=ACCENT if is_exp else GREY)

    fig.tight_layout(pad=0.5)
    for ext in ("png", "svg", "pdf"):
        fig.savefig(PY / f"Fig3_cyp_structures.{ext}", dpi=600,
                    bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  -> pymol/Fig3_cyp_structures.png / .svg / .pdf")


if __name__ == "__main__":
    main()
