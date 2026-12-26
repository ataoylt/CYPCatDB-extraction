#!/usr/bin/env python3
"""Shared Nature-grade Matplotlib style for the P1 modelling figures.

Colour-blind-safe (Wong/Nature) palette with explicit semantic roles, CJK
font handling for bilingual labels, and export helpers that keep text
editable in vector formats.
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from pathlib import Path

# ---- semantic palette (Wong / Nature colour-blind safe) ---------------------
PALETTE = {
    "neutral":   "#4D4D4D",   # grey   - context, reference
    "control":   "#0072B2",   # blue   - the strong/verified tier
    "treatment": "#D55E00",   # vermillion - the model / intervention
    "highlight": "#009E73",   # green  - what worked
    "warning":   "#E69F00",   # amber  - caveat / hold
    "negative":  "#CC79A7",   # purple - failure / rejected
    "uncertain": "#56B4E9",   # sky    - weak evidence
    "light":     "#BFBFBF",   # light grey - scaffolding
    "dark":      "#1A1A1A",
}

# ordered categories for the evidence funnel / disposition bars
DISPOSITION_COLORS = {
    "VERIFIED_CORE": PALETTE["control"],
    "FUNCTIONAL_SUPPORT": PALETTE["highlight"],
    "LITERATURE_ASSOCIATION": PALETTE["uncertain"],
    "NOT_ASSESSED": PALETTE["light"],
    "UNRESOLVED": PALETTE["warning"],
    "EXCLUDED_HISTORY": PALETTE["negative"],
    "HOLD_FOR_HUMAN": PALETTE["warning"],
}

CJK_FONTS = ["Noto Sans CJK SC", "Source Han Sans SC", "PingFang SC",
             "Hiragino Sans GB", "Heiti SC", "Arial Unicode MS",
             "Songti SC", "STSong"]


def setup_fonts() -> str:
    """Prefer a CJK-capable sans font so bilingual labels never show tofu."""
    available = {f.name for f in font_manager.fontManager.ttflist}
    for name in CJK_FONTS:
        if name in available:
            plt.rcParams["font.family"] = "sans-serif"
            plt.rcParams["font.sans-serif"] = [name, "Helvetica", "Arial",
                                               "DejaVu Sans"]
            return name
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]
    return "DejaVu Sans"


def apply_style() -> None:
    setup_fonts()
    plt.rcParams.update({
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": 7,
        "axes.titlesize": 8,
        "axes.labelsize": 7,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 300,
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
        "axes.unicode_minus": False,
    })


def panel_label(ax, letter: str, dx: float = -0.10, dy: float = 1.06) -> None:
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=8,
            fontweight="bold", va="top", ha="left")


def export(fig, outdir: Path, stem: str) -> dict:
    outdir.mkdir(parents=True, exist_ok=True)
    paths = {}
    for ext in ("svg", "pdf"):
        p = outdir / f"{stem}.{ext}"
        fig.savefig(p, format=ext)
        paths[ext] = p
    png = outdir / f"{stem}.png"
    fig.savefig(png, format="png", dpi=600)
    paths["png"] = png
    return paths
