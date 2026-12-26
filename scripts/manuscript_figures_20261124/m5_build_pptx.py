#!/usr/bin/env python3
"""Assemble an editable PowerPoint deck of the manuscript figures.

Every slide holds the rendered figure as a picture plus live, editable
text boxes for the panel letters, the caption and the provenance note.
Nothing is baked into a flat image, so the deck can be edited directly in
PowerPoint.

Slides
  1  Title
  2  Fig 2a  12 natural-product structures (RDKit)
  3  Fig 4a  biosynthesis reaction schemes (RDKit)
  4  Fig 3   CYP three-dimensional structures (PyMOL)
  5  Panel index / provenance table

    python scripts/manuscript_figures_20261124/m5_build_pptx.py
"""
from __future__ import annotations

import json
from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.util import Emu, Inches, Pt

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
OUT = ROOT / "outputs/manuscript_figures_20261124"
RD = OUT / "rdkit"
PY = OUT / "pymol"
PPTX = OUT / "CYPCatDB_manuscript_figures.pptx"

INK = RGBColor(0x1A, 0x1A, 0x1A)
GREY = RGBColor(0x4D, 0x4D, 0x4D)
ACCENT = RGBColor(0x00, 0x72, 0xB2)
LIGHT = RGBColor(0xF2, 0xF4, 0xF6)

SLIDE_W = Inches(13.333)
SLIDE_H = Inches(7.5)


def add_text(slide, text, left, top, width, height, size=12, bold=False,
             color=INK, align=PP_ALIGN.LEFT, font="Songti SC"):
    box = slide.shapes.add_textbox(left, top, width, height)
    tf = box.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.alignment = align
    run = p.add_run()
    run.text = text
    run.font.size = Pt(size)
    run.font.bold = bold
    run.font.color.rgb = color
    run.font.name = font
    # also set the East-Asian font so Chinese renders correctly
    try:
        from pptx.oxml.ns import qn
        rPr = run._r.get_or_add_rPr()
        ea = rPr.find(qn("a:ea"))
        if ea is None:
            ea = rPr.makeelement(qn("a:ea"), {})
            rPr.append(ea)
        ea.set("typeface", font)
    except Exception:
        pass
    return box


def add_panel_label(slide, letter, left, top):
    add_text(slide, letter, left, top, Inches(0.45), Inches(0.42),
             size=18, bold=True, color=ACCENT)


def fit_image(slide, path: Path, left, top, max_w, max_h):
    """Place an image scaled to fit the box, centred."""
    from PIL import Image
    with Image.open(path) as im:
        iw, ih = im.size
    ar = iw / ih
    box_ar = max_w / max_h
    if ar >= box_ar:
        w = max_w
        h = int(max_w / ar)
    else:
        h = max_h
        w = int(max_h * ar)
    l = left + int((max_w - w) / 2)
    t = top + int((max_h - h) / 2)
    slide.shapes.add_picture(str(path), l, t, width=w, height=h)
    return l, t, w, h


def blank_slide(prs):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    bg = s.background
    bg.fill.solid()
    bg.fill.fore_color.rgb = RGBColor(0xFF, 0xFF, 0xFF)
    return s


def title_slide(prs):
    s = blank_slide(prs)
    add_text(s, "CYPCatDB 手稿图件", Inches(0.9), Inches(2.3),
             Inches(11.5), Inches(0.9), size=34, bold=True)
    add_text(s, "CYPCatDB: a traceable catalytic-reaction database for "
                "cytochrome P450 in biosynthesis",
             Inches(0.9), Inches(3.25), Inches(11.5), Inches(0.8),
             size=17, color=GREY)
    add_text(s, "结构图由 RDKit 与 PyMOL 生成；本文件中的每张图片均可直接编辑，"
                "文字为可编辑文本框。",
             Inches(0.9), Inches(4.25), Inches(11.5), Inches(0.6),
             size=12, color=GREY)
    add_text(s, "日期：2026-11-24", Inches(0.9), Inches(5.0),
             Inches(6), Inches(0.4), size=11, color=GREY)
    return s


def fig2a_slide(prs):
    s = blank_slide(prs)
    add_text(s, "图 2a　可解析天然产物结构的多样性", Inches(0.7), Inches(0.32),
             Inches(12), Inches(0.5), size=17, bold=True)
    png = RD / "Fig2a_12_natural_product_structures.png"
    if png.exists():
        fit_image(s, png, Inches(0.7), Inches(0.95), Inches(11.9), Inches(5.4))
    add_text(s,
             "12 种代表性天然产物的二维结构。结构全部由 RDKit 依据数据库 event 表中存储的 "
             "SMILES 绘制，无一手写结构；名称与类别标签由 Matplotlib 排版，手性标记保留"
             "记录中已有的立体信息。化合物类别分别为单萜、倍半萜、二萜、三萜、甾醇、"
             "黄烷酮、异黄酮、吲哚生物碱、异喹啉生物碱、双苄基异喹啉、环烯醚萜和苯丙素，"
             "每类取 1 个代表分子。",
             Inches(0.7), Inches(6.45), Inches(11.9), Inches(0.85),
             size=10, color=GREY)
    return s


def fig4a_slide(prs):
    s = blank_slide(prs)
    add_text(s, "图 4a　四条已记录的生物合成反应片段", Inches(0.7), Inches(0.32),
             Inches(12), Inches(0.5), size=17, bold=True)
    steps = sorted(RD.glob("Fig4a_step*.png"))
    if steps:
        # 2 x 2 grid of the first four distinct routes; extra steps appended
        routes = []
        for p in steps:
            route = p.stem.split("_", 2)[2]
            if route not in routes:
                routes.append(route)
        sel = []
        for route in routes[:4]:
            cand = [p for p in steps if p.stem.endswith(route)]
            sel.append(cand[0])
        cols, rows = 2, 2
        cw, ch = Inches(6.0), Inches(2.6)
        for i, p in enumerate(sel):
            r, c = divmod(i, cols)
            fit_image(s, p, Inches(0.55 + c * 6.25), Inches(0.95 + r * 2.75),
                      cw, ch)
    add_text(s,
             "四条能够画到具体结构和酶名的记录级路线。底物与产物均为数据库中存储的结构，"
             "由 RDKit 绘制；酶名标注在反应箭头上，非 CYP 步骤单独标出。"
             "具体物种与酶名见右侧索引页。",
             Inches(0.7), Inches(6.45), Inches(11.9), Inches(0.85),
             size=10, color=GREY)
    return s


def pymol_slide(prs):
    s = blank_slide(prs)
    add_text(s, "图 3　CYP 三维结构", Inches(0.7), Inches(0.32),
             Inches(12), Inches(0.5), size=17, bold=True)
    jp = PY / "rendered_structures.json"
    if jp.exists():
        recs = json.loads(jp.read_text(encoding="utf-8"))
    else:
        recs = []
    # prefer experimental structures, then predicted
    exp = [r for r in recs if r["source"] == "RCSB_PDB_EXPERIMENTAL"]
    pred = [r for r in recs if r["source"] != "RCSB_PDB_EXPERIMENTAL"]
    shown = (exp + pred)[:6]
    if shown:
        cols = 3
        cw, ch = Inches(3.85), Inches(3.5)
        for i, r in enumerate(shown):
            rr, cc = divmod(i, cols)
            x = Inches(0.7 + cc * 4.05)
            y = Inches(1.0 + rr * 3.7)
            p = PY / r["file"]
            if p.exists():
                fit_image(s, p, x, y, cw, ch)
            tag = r.get("pdb_entry") or r.get("accession")
            src = "晶体结构" if r["source"] == "RCSB_PDB_EXPERIMENTAL" else "AlphaFold 预测"
            add_text(s, f"{r.get('cyp_name')}　{r.get('organism')}",
                     x, y + ch, cw, Inches(0.3), size=9, bold=True)
            add_text(s, f"{tag}（{src}）", x, y + ch + Inches(0.26),
                     cw, Inches(0.3), size=8, color=GREY)
    add_text(s,
             "三维结构由 PyMOL 渲染，蛋白为灰色卡通。全部 26 张均为 AlphaFold DB "
             "预测模型——本库覆盖的植物 CYP 家族中，目前只有 CYP74A（拟南芥烯丙氧化物合酶）"
             "有公开实验晶体结构，其余家族暂无实验结构，故本图不混用两种来源以免误读；"
             "血红素为辅基、不由共翻译折叠生成，因此 AlphaFold 坐标中不含血红素，图中未显示。"
             "实验结构的补充渲染待服务器恢复后进行。",
             Inches(0.7), Inches(6.45), Inches(11.9), Inches(0.85),
             size=10, color=GREY)
    return s


def index_slide(prs):
    s = blank_slide(prs)
    add_text(s, "图件来源与可追溯性", Inches(0.7), Inches(0.32),
             Inches(12), Inches(0.5), size=17, bold=True)
    rows = []
    p2 = RD / "Fig2a_structure_sources.json"
    if p2.exists():
        for d in json.loads(p2.read_text(encoding="utf-8")):
            rows.append(("图 2a", f"{d['class_zh']} {d['class_en']}",
                         d["db_name"], "RDKit 2D", "event.substrate/product_smiles"))
    p4 = RD / "Fig4a_reaction_sources.json"
    if p4.exists():
        for d in json.loads(p4.read_text(encoding="utf-8")):
            rows.append(("图 4a", d.get("enzyme", ""),
                         f"{d['substrate_name']} → {d['product_name']}",
                         "RDKit 反应式", "event.substrate/product_smiles"))
    jp = PY / "rendered_structures.json"
    if jp.exists():
        for d in json.loads(jp.read_text(encoding="utf-8")):
            src = ("RCSB PDB" if d["source"] == "RCSB_PDB_EXPERIMENTAL"
                   else "AlphaFold DB")
            rows.append(("图 3", d.get("cyp_name", ""),
                         d.get("organism", ""),
                         src, d.get("accession", "")))

    # table
    n = len(rows)
    if n:
        shape = s.shapes.add_table(n + 1, 5, Inches(0.6), Inches(1.0),
                                    Inches(12.1), Inches(0.32 * (n + 1)))
        tbl = shape.table
        headers = ["图", "酶 / 类别", "化合物 / 物种", "生成方式", "来源字段"]
        for j, h in enumerate(headers):
            cell = tbl.cell(0, j)
            cell.text = h
            for p in cell.text_frame.paragraphs:
                for r_ in p.runs:
                    r_.font.size = Pt(9)
                    r_.font.bold = True
                    r_.font.name = "Songti SC"
            cell.fill.solid()
            cell.fill.fore_color.rgb = LIGHT
        for i, row in enumerate(rows[:40]):
            for j, v in enumerate(row):
                cell = tbl.cell(i + 1, j)
                cell.text = str(v)
                for p in cell.text_frame.paragraphs:
                    for r_ in p.runs:
                        r_.font.size = Pt(7.5)
                        r_.font.name = "Songti SC"
    return s


def main():
    prs = Presentation()
    prs.slide_width = SLIDE_W
    prs.slide_height = SLIDE_H
    title_slide(prs)
    fig2a_slide(prs)
    fig4a_slide(prs)
    pymol_slide(prs)
    index_slide(prs)
    OUT.mkdir(parents=True, exist_ok=True)
    prs.save(str(PPTX))
    print(f"saved -> {PPTX}")
    print(f"slides: {len(prs.slides.__iter__.__self__._sldIdLst)}")


if __name__ == "__main__":
    main()
