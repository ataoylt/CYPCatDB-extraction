#!/usr/bin/env python3
"""RDKit-generated chemistry panels for the CYPCatDB manuscript.

Structures are resolved BY NAME from the frozen working database
(PCYPCatDB_v1.0_working_20261103.sqlite, SHA256 007d303d…e74b36) — no SMILES
is hand-written, so every drawn molecule is one that is actually stored.

  Fig2a  12 representative natural-product structures, one per chemical
         class.  RDKit draws the molecule; the Chinese/English class label
         and the compound name are laid out with Matplotlib so that CJK text
         is rendered with a real CJK font (RDKit's own legend path in this
         RDKit build rejects string legends).
  Fig4a  record-level biosynthesis reaction schemes, substrate -> product,
         with the CYP named on the arrow.

    venv/bin/python scripts/manuscript_figures_20261124/m1_rdkit_panels.py
"""
from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "outputs/manuscript_figures_20261124"
RD = OUT / "rdkit"

MM = 1 / 25.4
INK = "#1A1A1A"
GREY = "#4D4D4D"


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
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    return "DejaVu Sans"


def draw_options(width: int, height: int, font: int | None = None):
    o = rdMolDraw2D.MolDrawOptions()
    o.maxFontSize = font or max(16, int(min(width, height) / 22))
    o.bondLineWidth = 2
    o.padding = 0.04
    o.fixedBondLength = 38
    o.addStereoAnnotation = True
    o.singleColourWedgeBonds = False
    o.useDefaultAtomPalette()
    o.clearBackground = False
    return o


def connect():
    c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    c.row_factory = sqlite3.Row
    return c


def find_structure(c, name: str, prefer: str = "either"):
    pat = f"%{name.lower()}%"
    rows = list(c.execute(
        """select substrate_name, substrate_smiles, product_name, product_smiles
           from event
           where (lower(substrate_name) like ? or lower(product_name) like ?)
             and (substrate_smiles is not null or product_smiles is not null)""",
        (pat, pat)))
    order = [("substrate_name", "substrate_smiles"),
             ("product_name", "product_smiles")]
    if prefer == "product":
        order.reverse()
    for r in rows:
        for cn, cs in order:
            if (r[cn] or "").strip().lower() == name.lower() and r[cs]:
                return (r[cn] or "").strip(), r[cs]
    for r in rows:
        for cn, cs in order:
            if r[cs]:
                return (r[cn] or name).strip(), r[cs]
    return None


def mol_from(smi: str):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    return Chem.MolFromSmiles(Chem.MolToSmiles(m))


FIG2A = [
    ("单萜",         "Monoterpene",             "geraniol"),
    ("倍半萜",       "Sesquiterpene",           "α-humulene"),
    ("二萜",         "Diterpene",               "ent-kaurene"),
    ("三萜",         "Triterpene",              "beta-amyrin"),
    ("甾醇",         "Sterol",                  "cholesterol"),
    ("黄烷酮",       "Flavanone",               "naringenin"),
    ("异黄酮",       "Isoflavone",              "daidzein"),
    ("吲哚生物碱",   "Indole alkaloid",         "tryptamine"),
    ("异喹啉生物碱", "Isoquinoline alkaloid",   "dihydrosanguinarine"),
    ("双苄基异喹啉", "Bisbenzylisoquinoline",   "(S)-tetrahydrocolumbamine"),
    ("环烯醚萜",     "Iridoid",                 "loganin"),
    ("苯丙素",       "Phenylpropanoid",         "coniferyl alcohol"),
]


def fig2a(c):
    setup_fonts()
    items = []
    for zh, en, query in FIG2A:
        hit = find_structure(c, query)
        if hit is None:
            print(f"  [miss] {query}")
            continue
        nm, smi = hit
        m = mol_from(smi)
        if m is None:
            print(f"  [bad ] {nm}")
            continue
        items.append((zh, en, nm, m, smi))
    print(f"  fig2a: {len(items)}/12 structures resolved")

    tmp = RD / "_tmp"
    tmp.mkdir(exist_ok=True)
    for i, (zh, en, nm, m, smi) in enumerate(items):
        d = rdMolDraw2D.MolDraw2DCairo(760, 560)
        d.SetDrawOptions(draw_options(760, 560, font=22))
        d.DrawMolecules([m])
        d.FinishDrawing()
        (tmp / f"m{i:02d}.png").write_bytes(d.GetDrawingText())

    ncol, nrow = 4, 3
    fig, axes = plt.subplots(nrow, ncol, figsize=(183 * MM, 132 * MM))
    fig.patch.set_facecolor("white")
    for idx, ax in enumerate(axes.flat):
        ax.axis("off")
        if idx >= len(items):
            continue
        zh, en, nm, m, smi = items[idx]
        ax.imshow(plt.imread(tmp / f"m{idx:02d}.png"))
        ax.set_title(f"{zh}  {en}", fontsize=8, fontweight="bold",
                     color=INK, pad=3)
        ax.text(0.5, -0.02, nm, transform=ax.transAxes, ha="center",
                va="top", fontsize=7, color=GREY)
    fig.tight_layout(pad=0.6)
    for ext in ("png", "svg", "pdf"):
        fig.savefig(RD / f"Fig2a_12_natural_product_structures.{ext}",
                    dpi=600, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  -> Fig2a_12_natural_product_structures.png / .svg / .pdf")

    (RD / "Fig2a_structure_sources.json").write_text(json.dumps(
        [dict(class_zh=z, class_en=e, db_name=n, smiles=s,
              source="event.substrate_smiles / event.product_smiles")
         for z, e, n, m, s in items], ensure_ascii=False, indent=2),
        encoding="utf-8")
    return items


FIG4A_ROUTES = [
    dict(key="sesame",
         title_zh="芝麻 Sesamum indicum",
         title_en="Sesamum indicum — lignan sesamin (CYP81Q1)",
         steps=[
             ("non-CYP", "coniferyl alcohol", "(+)-pinoresinol", "非 CYP 步骤"),
             ("CYP81Q1", "(+)-pinoresinol", "(+)-piperitol", "氧化脱氧"),
             ("CYP81Q1", "(+)-piperitol", "(+)-sesamin", "甲基二氧桥化"),
         ]),
    dict(key="brassinosteroid",
         title_zh="油菜素甾醇 Brassinosteroid",
         title_en="Brassinosteroid — CYP85A / CYP90A",
         steps=[
             ("CYP85A", "6-deoxocastasterone", "castasterone", "C-6 羟化"),
             ("CYP85A", "castasterone", "brassinolide", "C-7 羟化"),
         ]),
    dict(key="ginsenoside",
         title_zh="人参皂苷 Panax ginseng",
         title_en="Panax ginseng — CYP716A52v2 (oleanolic-type saponin)",
         steps=[
             ("CYP716A52v2", "beta-amyrin", "oleanolic acid", "C-28 氧化"),
             ("CYP716A52v2", "oleanolic acid", "oleanolic aldehyde",
              "C-28 继续氧化"),
         ]),
    dict(key="morphine",
         title_zh="吗啡生物碱 Morphine alkaloid",
         title_en="Papaver somniferum — reticuline to morphinan (CYP719 / CYP80G)",
         steps=[
             ("CYP719B1", "(S)-reticuline", "salutaridine", "C–C 偶联"),
             ("CYP80G2", "(S)-reticuline", "(S)-corytuberine", "C–C 偶联"),
         ]),
]

ACCENT = {"CYP81Q1": "#0072B2", "CYP85A": "#009E73", "CYP716A52v2": "#D55E00",
          "CYP719B1": "#CC79A7", "CYP80G2": "#E69F00", "non-CYP": "#8A9BA8"}


def draw_step(sub_smiles, prod_smiles, sub_name, prod_name, enzyme, note,
              width=1560, height=470):
    setup_fonts()
    sub = mol_from(sub_smiles)
    prod = mol_from(prod_smiles)
    if sub is None or prod is None:
        return None
    rdDepictor.Compute2DCoords(sub)
    rdDepictor.Compute2DCoords(prod)

    tmp = RD / "_tmp"
    tmp.mkdir(exist_ok=True)
    paths = []
    for k, m in enumerate((sub, prod)):
        d = rdMolDraw2D.MolDraw2DCairo(900, 560)
        d.SetDrawOptions(draw_options(900, 560, font=24))
        d.DrawMolecules([m])
        d.FinishDrawing()
        p = tmp / f"step_{k}.png"
        p.write_bytes(d.GetDrawingText())
        paths.append(p)

    fig = plt.figure(figsize=(150 * MM, 44 * MM))
    fig.patch.set_facecolor("white")
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    ax.imshow(plt.imread(paths[0]), extent=(0.01, 0.41, 0.16, 0.94),
              aspect="auto", zorder=2)
    ax.imshow(plt.imread(paths[1]), extent=(0.59, 0.99, 0.16, 0.94),
              aspect="auto", zorder=2)

    ax.annotate("", xy=(0.565, 0.55), xytext=(0.435, 0.55),
                arrowprops=dict(arrowstyle="-|>", color=INK, linewidth=1.8,
                                mutation_scale=22), zorder=3)
    col = ACCENT.get(enzyme, GREY)
    ax.text(0.50, 0.63, enzyme, ha="center", va="bottom", fontsize=8.5,
            fontweight="bold", color=col, zorder=4)
    ax.text(0.50, 0.46, note, ha="center", va="top", fontsize=7,
            color=GREY, zorder=4)

    ax.text(0.21, 0.12, sub_name, ha="center", va="top", fontsize=7,
            color=GREY, zorder=4)
    ax.text(0.79, 0.12, prod_name, ha="center", va="top", fontsize=7,
            color=GREY, zorder=4)
    return fig


def fig4a(c):
    setup_fonts()
    panels = []
    idx = 0
    for route in FIG4A_ROUTES:
        for enzyme, sub_q, prod_q, note in route["steps"]:
            s_hit = find_structure(c, sub_q, prefer="substrate")
            p_hit = find_structure(c, prod_q, prefer="product")
            if not s_hit or not p_hit:
                print(f"  [miss] {route['key']}: {sub_q} -> {prod_q}")
                continue
            fig = draw_step(s_hit[1], p_hit[1], s_hit[0], p_hit[0],
                            enzyme, note)
            if fig is None:
                continue
            stem = f"Fig4a_step{idx+1:02d}_{route['key']}"
            for ext in ("png", "svg"):
                fig.savefig(RD / f"{stem}.{ext}", dpi=600, bbox_inches="tight",
                            facecolor="white")
            plt.close(fig)
            panels.append(dict(route=route["key"], title_zh=route["title_zh"],
                               title_en=route["title_en"], enzyme=enzyme,
                               substrate_name=s_hit[0],
                               substrate_smiles=s_hit[1],
                               product_name=p_hit[0],
                               product_smiles=p_hit[1], note=note,
                               file=f"{stem}.png"))
            idx += 1
    print(f"  fig4a: {len(panels)} reaction steps drawn")
    (RD / "Fig4a_reaction_sources.json").write_text(
        json.dumps(panels, ensure_ascii=False, indent=2), encoding="utf-8")
    return panels


def main():
    RD.mkdir(parents=True, exist_ok=True)
    c = connect()
    print("[1/2] Fig 2a — 12 natural-product structures")
    fig2a(c)
    print("[2/2] Fig 4a — biosynthesis reaction schemes")
    fig4a(c)
    print("done")


if __name__ == "__main__":
    main()
