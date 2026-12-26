#!/usr/bin/env python3
"""Figure for manuscript §4.6 (Pillow + RDKit; no matplotlib)."""

from __future__ import annotations

import io
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path("/Users/yangliantao/Desktop/程序设计报告")
OUT = ROOT / "figures" / "fig7_forskolin_case.png"

MANOYL = "C=C[C@@]1(C)CC[C@@H]2[C@@]3(C)CCCC(C)(C)[C@@H]3CC[C@@]2(C)O1"
MILT = "CC(C)C1=CCC2=C(CC[C@H]3C(C)(C)CCC[C@]23C)C1"
FERR = "CC(C)c1cc2c(cc1O)[C@@]1(C)CCCC(C)(C)[C@@H]1CC2"
DEAC = (
    "C=C[C@@]1(C)CC(=O)[C@]2(O)[C@@]3(C)[C@@H](O)CCC(C)(C)[C@@H]3"
    "[C@H](O)[C@H](O)[C@@]2(C)O1"
)


def font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    candidates = [
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
    ]
    for p in candidates:
        try:
            return ImageFont.truetype(p, size)
        except OSError:
            continue
    return ImageFont.load_default()


def mol_png(smiles: str, size=(300, 210)) -> Image.Image:
    mol = Chem.MolFromSmiles(smiles)
    drawer = rdMolDraw2D.MolDraw2DCairo(size[0], size[1])
    opts = drawer.drawOptions()
    opts.padding = 0.08
    opts.bondLineWidth = 1.7
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGBA")


def rounded(draw: ImageDraw.ImageDraw, box, fill, outline, width=2, dash=False):
    draw.rounded_rectangle(box, radius=14, fill=fill, outline=None)
    if not dash:
        draw.rounded_rectangle(box, radius=14, outline=outline, width=width)
        return
    x0, y0, x1, y1 = box
    # dashed outline via short segments
    segs = []
    for x in range(x0 + 10, x1 - 10, 14):
        segs.append((x, y0, min(x + 8, x1 - 8), y0))
        segs.append((x, y1, min(x + 8, x1 - 8), y1))
    for y in range(y0 + 10, y1 - 10, 14):
        segs.append((x0, y, x0, min(y + 8, y1 - 8)))
        segs.append((x1, y, x1, min(y + 8, y1 - 8)))
    for a, b, c, d in segs:
        draw.line((a, b, c, d), fill=outline, width=width)


def wrap(draw, text, fnt, max_w):
    words = text.split()
    lines, cur = [], ""
    for w in words:
        trial = (cur + " " + w).strip()
        if draw.textlength(trial, font=fnt) <= max_w:
            cur = trial
        else:
            if cur:
                lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    return lines


def main():
    W, H = 2400, 1480
    img = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(img)
    f_title = font(34, bold=True)
    f_h = font(22, bold=True)
    f_b = font(20)
    f_s = font(16)
    green = (15, 107, 71)
    ink = (15, 23, 42)
    muted = (100, 116, 139)
    orange = (194, 65, 12)
    red = (159, 18, 57)

    d.text((48, 28), "A   True one-step events  (pending intermediates kept)", font=f_title, fill=ink)
    d.text((1320, 28), "B   Not a one-step node", font=f_title, fill=ink)
    d.line((1260, 90, 1260, 1420), fill=(226, 232, 240), width=3)

    man = mol_png(MANOYL, (420, 300))
    img.paste(man, (60, 160), man)
    d.text((90, 470), "13R-manoyl oxide", font=f_h, fill=ink)
    d.text((90, 504), "structure resolved", font=f_s, fill=green)

    pending = [
        (680, 120, "CYP76AH16 · hydroxylation", "9-hydroxy-13R-manoyl oxide (coleorol)\nproduct SMILES pending"),
        (680, 360, "CYP76AH15 · oxidation", "11-oxo-13R-manoyl oxide\nproduct SMILES pending"),
        (680, 600, "CYP76AH8 / CYP76AH17 · hydroxylation", "1,11-dihydroxy-13R-manoyl oxide\nproduct SMILES pending"),
    ]
    src_y = [280, 320, 360]
    for i, (x, yy, enz, prod) in enumerate(pending):
        y0 = src_y[i]
        d.line((490, y0, 668, yy + 90), fill=green, width=3)
        d.polygon([(650, yy + 78), (650, yy + 102), (676, yy + 90)], fill=green)
        box = (x, yy, x + 540, yy + 200)
        rounded(d, box, fill=(255, 247, 237), outline=orange, width=3, dash=True)
        d.text((x + 24, yy + 22), enz, font=f_s, fill=green)
        ty = yy + 62
        for line in prod.split("\n"):
            d.text((x + 24, ty), line, font=f_b, fill=ink)
            ty += 34

    milt = mol_png(MILT, (380, 260))
    ferr = mol_png(FERR, (380, 260))
    img.paste(milt, (60, 980), milt)
    img.paste(ferr, (700, 980), ferr)
    d.line((450, 1110, 690, 1110), fill=green, width=4)
    d.polygon([(690, 1100), (690, 1120), (710, 1110)], fill=green)
    d.text((470, 1068), "CYP76AH15  one-step", font=f_h, fill=green)
    d.text((90, 1250), "miltiradiene · both_resolved", font=f_s, fill=muted)
    d.text((730, 1250), "ferruginol · both_resolved", font=f_s, fill=muted)

    note = (
        "If deacetylforskolin were stored as the product of one hydroxylation of 13R-manoyl oxide, "
        "the three named intermediates would collapse into the cluster end product."
    )
    ty = 120
    for line in wrap(d, note, f_b, 980):
        d.text((1320, ty), line, font=f_b, fill=ink)
        ty += 30

    deac = mol_png(DEAC, (520, 360))
    img.paste(deac, (1480, 280), deac)
    d.text((1520, 660), "deacetylforskolin (co-expression observation)", font=f_s, fill=muted)

    box = (1340, 760, 2280, 1180)
    rounded(d, box, fill=(254, 242, 242), outline=red, width=3, dash=True)
    lines = [
        "Not stored as one-step E–S–P",
        "",
        "Keep unknown / pending nodes.",
        "Do not back-fill the cluster",
        "end product as a hydroxylation",
        "of 13R-manoyl oxide.",
    ]
    ty = 800
    for line in lines:
        d.text((1390, ty), line, font=f_h if line.startswith("Not") else f_b, fill=red if line.startswith("Not") else ink)
        ty += 52

    d.text(
        (48, 1410),
        "Gold PMID 28290983  ·  Coleus forskohlii  ·  pending = named intermediate without locked SMILES  ·  evidence from NMR / explicit conversion sentences, not figure TIC dumps",
        font=f_s,
        fill=muted,
    )
    OUT.parent.mkdir(parents=True, exist_ok=True)
    img.save(OUT, "PNG")
    print("wrote", OUT, OUT.stat().st_size)


if __name__ == "__main__":
    main()
