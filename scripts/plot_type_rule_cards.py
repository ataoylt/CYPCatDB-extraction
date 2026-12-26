#!/usr/bin/env python3
"""Figure 3 for §3.6: one reaction class, one assertion card (not a slogan funnel)."""

from __future__ import annotations

import io
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

OUT = Path("/Users/yangliantao/Desktop/程序设计报告/figures/fig3_type_rules.png")

OH_S = "CC(C)c1cc2c(cc1O)[C@@]1(C)CCCC(C)(C)[C@@H]1CC2"
OH_P = "CC(C)c1cc2c(c(O)c1O)[C@@]1(C)CCCC(C)(C)[C@@H]1CC2"
CY_S = "COc1ccc(C[C@H]2c3cc(O)c(OC)cc3CCN2C)cc1O"
CY_P = "COc1cc2c(cc1O)C[C@H]1c3c(cc(OC)c(O)c3-2)CCN1C"
CL_S = "CCOc1ccc2c(C(F)(F)F)cc(=O)oc2c1"
CL_P = "O=c1cc(C(F)(F)F)c2ccc(O)cc2o1"
GL_S = "COc1ccc(-c2coc3cc(O)ccc3c2=O)cc1"
GL_P = "COc1ccc(-c2coc3cc(O[C@@H]4O[C@H](CO)[C@@H](O)[C@H](O)[C@H]4O)ccc3c2=O)cc1"

INK = (15, 23, 42)
MUTED = (100, 116, 139)
GREEN = (15, 107, 71)
GREEN_BG = (240, 253, 246)
ORANGE = (180, 83, 9)
ORANGE_BG = (255, 247, 237)
RED = (159, 18, 57)
RED_BG = (254, 242, 242)
SEA = (30, 90, 138)
SEA_BG = (239, 246, 255)
LINE = (226, 232, 240)
CARD = (248, 250, 252)


def font(size: int, bold: bool = False):
    paths = [
        ("/System/Library/Fonts/PingFang.ttc", 0 if not bold else 2),
        ("/System/Library/Fonts/STHeiti Medium.ttc" if bold else "/System/Library/Fonts/STHeiti Light.ttc", 0),
        ("/System/Library/Fonts/Supplemental/Arial Unicode.ttf", 0),
        ("/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf", 0),
    ]
    for p, idx in paths:
        try:
            return ImageFont.truetype(p, size, index=idx)
        except OSError:
            continue
    return ImageFont.load_default()


def mol_img(smiles: str, w=320, h=210, highlight=None) -> Image.Image:
    mol = Chem.MolFromSmiles(smiles)
    d = rdMolDraw2D.MolDraw2DCairo(w, h)
    opts = d.drawOptions()
    opts.padding = 0.06
    opts.bondLineWidth = 1.5
    if highlight:
        d.DrawMolecule(mol, highlightAtoms=highlight)
    else:
        d.DrawMolecule(mol)
    d.FinishDrawing()
    return Image.open(io.BytesIO(d.GetDrawingText())).convert("RGBA")


def rounded(draw, box, fill, outline=None, width=2, radius=16):
    draw.rounded_rectangle(box, radius=radius, fill=fill, outline=outline, width=width)


def main():
    W = 2480
    card_top = 620
    card_h = 700
    H = card_top + card_h + 56
    img = Image.new("RGB", (W, H), "white")
    dr = ImageDraw.Draw(img)
    f_title = font(36, True)
    f_h = font(22, True)
    f_b = font(18)
    f_s = font(15)
    f_tiny = font(13)

    dr.text((56, 28), "一类化学反应，一张断言卡", font=f_title, fill=INK)
    dr.text(
        (56, 78),
        "规则写成四栏谓词，而不是反应名称散文。只有四栏同时成立才 PASS；用错家族则按该家族否决，不另开宽松旁路。",
        font=f_b,
        fill=MUTED,
    )

    # —— schema table ——
    headers = ["家族", "MCS 用法", "主谓词（必须写清）", "Δmass 窗口", "文本标签"]
    rows = [
        ["加氧 / 羟基化", "min(C_S,C_P) ≥ 0.75\n硬否决", "ΔC = 0；ΔO 与 OH / 羰基计数一致", "+15.995（+O）\n+13.979（−2H+O）\n+29.974（甲基→羧基）", "不信任 “oxidation”"],
        ["成环 / 偶联", "≈ 0.50 仅咨询\n不可否决", "环数增加，或重原子约 1.7–2.2 倍（二聚）", "−2.016（氧化成环）\n氧桥另计", "标签可错，看环差"],
        ["断裂 / 去烷基", "只看产物覆盖 C_P\n不要求盖住底物", "产物是底物子图，且重原子更少", "质量下降\n（失去烷基/片段）", "cleavage / dealkyl"],
        ["不相容", "不建规则", "水解、糖基化等非 P450 一步", "例如糖基 +162", "直接 REVIEW / FAIL"],
    ]
    x0, y0 = 48, 130
    col_w = [280, 430, 720, 520, 420]
    row_h = 102
    head_h = 44
    xx = x0
    for w, htxt in zip(col_w, headers):
        rounded(dr, (xx, y0, xx + w - 8, y0 + head_h), SEA, radius=8)
        dr.text((xx + 14, y0 + 10), htxt, font=f_s, fill="white")
        xx += w
    fills = [GREEN_BG, ORANGE_BG, SEA_BG, RED_BG]
    for i, row in enumerate(rows):
        yy = y0 + head_h + 8 + i * row_h
        xx = x0
        rounded(dr, (x0, yy, x0 + sum(col_w) - 8, yy + row_h - 8), fills[i], LINE, 1, 10)
        for w, cell in zip(col_w, row):
            lines = cell.split("\n")
            ty = yy + 10
            for li, line in enumerate(lines):
                dr.text((xx + 14, ty), line, font=f_h if li == 0 and w == col_w[0] else f_s, fill=INK)
                ty += 22
            xx += w

    # —— four worked pairs ——
    cases = [
        {
            "title": "A  羟基化  PASS",
            "sub": "ferruginol",
            "prod": "11-hydroxyferruginol",
            "s": OH_S,
            "p": OH_P,
            "color": GREEN,
            "bg": GREEN_BG,
            "checks": [
                "MCS = 0.955  ≥  0.75  硬门槛过",
                "ΔC = 0，ΔO = +1，酚 OH 增加",
                "Δmass = +15.995  ≈  +O",
                "若当成环规则：环数未增加 → 不走成环",
            ],
        },
        {
            "title": "B  芳基偶联成环  PASS",
            "sub": "(S)-reticuline",
            "prod": "isoboldine",
            "s": CY_S,
            "p": CY_P,
            "color": ORANGE,
            "bg": ORANGE_BG,
            "checks": [
                "环数 3 → 4，Δmass = −2.016（−2H）",
                "MCS = 0.58：成环只咨询，不否决",
                "若误入羟基化：0.58 < 0.75 → 硬否决",
                "这就是不能用全局 MCS 的原因",
            ],
        },
        {
            "title": "C  去烷基 / 断裂  PASS",
            "sub": "7-ethoxy-coumarin",
            "prod": "7-hydroxy-coumarin",
            "s": CL_S,
            "p": CL_P,
            "color": SEA,
            "bg": SEA_BG,
            "checks": [
                "产物覆盖 C_P = 1.00（整分子在底物里）",
                "重原子减少；Δmass = −28.031（−C2H4）",
                "不要求底物被产物 MCS 盖住",
                "子图关系成立 → 一步断裂可接受",
            ],
        },
        {
            "title": "D  糖基化  无规则",
            "sub": "formononetin",
            "prod": "ononin",
            "s": GL_S,
            "p": GL_P,
            "color": RED,
            "bg": RED_BG,
            "checks": [
                "Δmass = +162.053（己糖）",
                "环数因糖环增加，但机制不是 P450 一步",
                "不为它写更宽的 MCS 或 +162 旁路",
                "不相容 → REVIEW / FAIL，不入库为 PASS",
            ],
        },
    ]

    gap = 20
    card_w = (W - 48 * 2 - gap * 3) // 4
    for i, c in enumerate(cases):
        x = 48 + i * (card_w + gap)
        rounded(dr, (x, card_top, x + card_w, card_top + card_h), "white", c["color"], 3, 18)
        dr.rectangle((x, card_top, x + card_w, card_top + 52), fill=c["color"])
        dr.text((x + 16, card_top + 14), c["title"], font=f_h, fill="white")
        s_im = mol_img(c["s"], card_w - 28, 168)
        p_im = mol_img(c["p"], card_w - 28, 168)
        img.paste(s_im, (x + 14, card_top + 60), s_im)
        dr.text((x + 18, card_top + 224), "底物  " + c["sub"], font=f_tiny, fill=MUTED)
        ay = card_top + 248
        dr.polygon(
            [(x + card_w // 2 - 9, ay), (x + card_w // 2 + 9, ay), (x + card_w // 2, ay + 14)],
            fill=c["color"],
        )
        img.paste(p_im, (x + 14, card_top + 264), p_im)
        dr.text((x + 18, card_top + 428), "产物  " + c["prod"], font=f_tiny, fill=MUTED)
        ty = card_top + 458
        rounded(dr, (x + 12, ty - 6, x + card_w - 12, card_top + card_h - 16), c["bg"], None, 0, 12)
        for line in c["checks"]:
            dr.text((x + 22, ty + 4), "·  " + line, font=f_s, fill=INK)
            ty += 30

    dr.text(
        (56, H - 48),
        "分子对取自金标层：CYP76AH4；CYP80G1；O-去烷基示例；CYP81E11 糖基化作为不相容对照。MCS 为 completeRingsOnly 覆盖率。",
        font=f_tiny,
        fill=MUTED,
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    img.save(OUT, "PNG")
    print("wrote", OUT, img.size, OUT.stat().st_size)


if __name__ == "__main__":
    main()
