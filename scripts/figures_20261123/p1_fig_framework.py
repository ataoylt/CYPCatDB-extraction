#!/usr/bin/env python3
"""Model framework diagram for the P1 CYPCatDB modelling project.

This is a CONCEPTUAL / ARCHITECTURE figure, so it is drawn as SVG (precise
academic shapes, editable vector text) with a matching Draw.io source that
carries the same node and edge graph.

Every node is backed by a real artefact in this repository or by a run that
was executed on 192.168.18.156.  Nothing is invented to make the diagram
look complete.

Node inventory and its evidence
-------------------------------
Track A (catalytic function)
  A1  Evidence-grade partition
        event_assessment: 2664 assessed events -> VERIFIED_CORE 193,
        FUNCTIONAL_SUPPORT 100, LITERATURE_ASSOCIATION 435, NOT_ASSESSED 1683
  A2  CYP-substrate compatibility model
        scripts/p1_cyp_substrate_model.py ; ESM-2 650M embeddings
        multimodal RF AUC 0.9190, AP 0.9743 ; reaction class 79.01%
  A3  Product generation (external prior)
        DeepMetab ensemble, 2477 predictions, run on 156 RTX 4090
        SOM at experimental centre 60.0%
  A4  Reaction-type rule library
        event.reaction_type vocabulary ; 20 DeepMetab rules are human-drug
        metabolism only

Track B (missing CYP sequence recovery)
  B1  Non-self homology evidence
        scripts/p1_build_benchmark_queries.py (816 queries)
        scripts/p1_run_nonself_homology.py (MMseqs2 GPU / Diamond / blastp)
  B2  ESM-2 650M embedding
        scripts/p1_compute_esm_embeddings.py ; esm2_t33_650M.npz
  B3  XGBoost sequence ranker
        15 features ; recovery benchmark 418 held-out targets
  B4  Leave-pair-out sub-family profiles
        scripts/p1_build_subfamily_profiles.py -> 435 HMM profiles
        scripts/p1_pairwise_profile_discrimination.py -> p = 0.92 (null)

Decision gates
  G1  evidence tier gate   (a record may only train the model of its tier)
  G2  extrapolation gate   (DeepMetab used as prior, never as adjudicator)
  G3  sequence ceiling     (member assignment needs an external anchor)

Outputs
  O1  CYP-substrate compatibility table
  O2  candidate product proposals with SOM and uncertainty
  O3  family-level sequence candidates with rank and confidence

    python scripts/figures_20261123/p1_fig_framework.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p1_figure_style import PALETTE, apply_style  # noqa: F401

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs/figures_20261123"

# ---- geometry --------------------------------------------------------------
W, H = 1240, 820
FONT = "Helvetica, Arial, sans-serif"

# node: (id, x, y, w, h, label_lines, fill, stroke, role)
NODES = [
    # ---- data foundation (left spine) ----
    ("data_db", 28, 40, 168, 96,
     ["PCYPCatDB", "2664 events · 1573 enzymes", "1290 dual-SMILES"],
     "#F2F5F8", "#8A9BA8", "data"),
    ("data_frozen", 28, 176, 168, 88,
     ["Frozen evidence grades", "VERIFIED_CORE 193", "FUNCTIONAL_SUPPORT 100"],
     "#E8F1F8", PALETTE["control"], "data"),
    ("data_seq", 28, 304, 168, 96,
     ["Sequence resources", "432 formal reference", "336 V4 candidates"],
     "#E8F1F8", PALETTE["control"], "data"),
    ("data_missing", 28, 440, 168, 96,
     ["Missing-sequence targets", "1573 enzymes", "470 have a candidate"],
     "#FFF4E8", PALETTE["warning"], "data"),
    ("data_papers", 28, 576, 168, 88,
     ["Original literature", "PMID-linked evidence", "PDF-verified quotes"],
     "#F2F5F8", "#8A9BA8", "data"),

    # ---- TRACK A ----
    ("trackA", 240, 28, 470, 348, [], "#FBFCFD", PALETTE["control"], "lane"),
    ("a_gate", 262, 52, 200, 62,
     ["G1  Evidence-tier gate", "train only on the tier's own labels"],
     "#E8F1F8", PALETTE["control"], "gate"),
    ("a_compat", 480, 52, 208, 62,
     ["A2  Compatibility model", "ECFP4 + 10 descriptors + ESM-2 650M"],
     "#FFFFFF", PALETTE["neutral"], "model"),
    ("a_prior", 262, 140, 200, 76,
     ["A3  DeepMetab ensemble", "external prior (156, RTX 4090)"],
     "#FFFFFF", PALETTE["treatment"], "model"),
    ("a_rules", 480, 140, 208, 76,
     ["A4  Reaction-type rules", "hydroxylation / oxidation transfer;",
      "cyclisation, demethylation do not"],
     "#FFF4E8", PALETTE["warning"], "model"),
    ("a_out", 262, 248, 426, 76,
     ["O1 / O2  Outputs", "CYP-substrate compatibility table · candidate products",
      "with site of metabolism and uncertainty"],
     "#EAF7F0", PALETTE["highlight"], "out"),
    ("a_gate2", 700, 52, 0, 0, [], "#FFFFFF", "#FFFFFF", "hidden"),

    # ---- TRACK B ----
    ("trackB", 240, 400, 470, 300, [], "#FBFCFD", PALETTE["treatment"], "lane"),
    ("b_queries", 262, 424, 200, 76,
     ["B1  Non-self queries", "816: ortholog proxies +",
      "leave-one-out family consensus"],
     "#FFFFFF", PALETTE["neutral"], "model"),
    ("b_search", 480, 424, 208, 76,
     ["B1  Homology search", "MMseqs2 GPU / Diamond / blastp",
      "against references and candidates"],
     "#FFFFFF", PALETTE["neutral"], "model"),
    ("b_embed", 262, 512, 200, 64,
     ["B2  ESM-2 650M", "mean-pooled 1280-d embeddings"],
     "#FFFFFF", PALETTE["neutral"], "model"),
    ("b_ranker", 480, 512, 208, 64,
     ["B3  XGBoost ranker", "15 features, ESM + HMMER + MMseqs2"],
     "#FFFFFF", PALETTE["treatment"], "model"),
    ("b_out", 262, 600, 426, 76,
     ["O3  Sequence candidates", "family-level candidates with rank, margin,",
      "confidence and evidence grade"],
     "#EAF7F0", PALETTE["highlight"], "out"),

    # ---- decision gates / limits on the right ----
    ("g2", 748, 40, 220, 88,
     ["G2  Extrapolation gate", "median Tanimoto to DeepMetab training set = 0.076",
      "→ external baseline, never an adjudicator"],
     "#FFF4E8", PALETTE["warning"], "gate"),
    ("g3", 748, 150, 220, 108,
     ["G3  Sequence ceiling", "member assignment: 0.88x random;",
      "leave-pair-out HMM p = 0.92;",
      "ESM 1.00x random",
      "→ external anchor needed"],
     "#FBE9F1", PALETTE["negative"], "gate"),
    ("g4", 748, 280, 220, 84,
     ["Grouped folds", "split by CYP family and",
      "substrate scaffold, never randomly"],
     "#F2F5F8", "#8A9BA8", "gate"),

    # ---- external anchors ----
    ("anchor", 748, 396, 220, 124,
     ["REQUIRED EXTERNAL INPUT", "reference genome synteny", "transcriptome /",
      "expression evidence", "paralogue-specific", "phylogenetic markers"],
     "#EAF7F0", PALETTE["highlight"], "gate"),
    ("anchor_b", 748, 540, 220, 108,
     ["SUPPORTING EVIDENCE", "435 sub-family HMM profiles",
      "(leave-one-out)", "425 sibling pairs tested",
      "family centroid from other members"],
     "#F7F7F7", PALETTE["light"], "gate"),

    # ---- bottom band ----
    ("freeze", 28, 700, 940, 80,
     ["FROZEN AND UNCHANGED BY THIS WORK", "Gold · G6 · training pair set 118 / 4 / 13 · "
      "formal sqlite SHA256 007d303d…e74b36",
      "This project writes only to outputs/ and scripts/ ; no record was promoted"],
     "#F7F7F7", PALETTE["neutral"], "note"),
]

EDGES = [
    ("data_db", "data_frozen", "grade"),
    ("data_db", "data_seq", "seq"),
    ("data_db", "data_missing", "missing"),
    ("data_papers", "data_frozen", "quotes"),
    ("data_seq", "b_queries", "targets"),
    ("data_missing", "b_queries", "targets"),
    ("data_frozen", "a_gate", "labels"),
    ("a_gate", "a_compat", "positive pair"),
    ("a_gate", "a_prior", "site prior"),
    ("a_compat", "a_out", ""),
    ("a_prior", "a_out", ""),
    ("a_rules", "a_out", "filter"),
    ("b_queries", "b_search", "queries"),
    ("b_search", "b_embed", "hits"),
    ("b_search", "b_ranker", "search features"),
    ("b_embed", "b_ranker", "ESM features"),
    ("b_ranker", "b_out", "ranked"),
    ("g2", "a_prior", "constrains"),
    ("g3", "b_ranker", "limits"),
    ("g4", "b_ranker", "constrains"),
    ("anchor", "b_ranker", "required input"),
    ("anchor_b", "b_ranker", "weak signal"),
    ("b_out", "a_out", "enzyme identity"),
]


def esc(s: str) -> str:
    return (s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def wrap(text: str, n: int) -> list:
    words = text.split()
    lines, cur = [], ""
    for w in words:
        if len(cur) + len(w) + 1 > n and cur:
            lines.append(cur)
            cur = w
        else:
            cur = (cur + " " + w).strip()
    if cur:
        lines.append(cur)
    return lines


def build_svg() -> str:
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
        f'viewBox="0 0 {W} {H}">',
        f'<rect width="{W}" height="{H}" fill="#FFFFFF"/>',
        f'<g font-family="{FONT}">',
    ]
    node_by_id = {n[0]: n for n in NODES}

    # lanes first
    for n in NODES:
        nid, x, y, w, h, lines, fill, stroke, role = n
        if role == "lane":
            parts.append(
                f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="10" '
                f'fill="{fill}" stroke="{stroke}" stroke-width="1.4" '
                f'stroke-dasharray="6 3"/>')
            parts.append(
                f'<text x="{x+12}" y="{y+20}" font-size="13" font-weight="bold" '
                f'fill="{stroke}">{esc(lines[0] if lines else "")}</text>')
            # lane title is stored separately below
    # lane titles
    for nid, title, sub, x, y in [
        ("trackA", "TRACK A  —  Catalytic function prediction",
         "known sequence + substrate SMILES → compatibility, reaction type, "
         "site of metabolism, product proposal", 240, 28),
        ("trackB", "TRACK B  —  Missing CYP sequence recovery",
         "enzyme identity + organism + CYP name → ranked candidate sequences", 240, 400),
    ]:
        parts.append(
            f'<text x="{x+12}" y="{y+20}" font-size="13" font-weight="bold" '
            f'fill="{PALETTE["control"] if nid=="trackA" else PALETTE["treatment"]}">'
            f'{esc(title)}</text>')
        parts.append(
            f'<text x="{x+12}" y="{y+36}" font-size="10.5" fill="{PALETTE["neutral"]}">'
            f'{esc(sub)}</text>')

    # edges
    for a, b, label in EDGES:
        if a not in node_by_id or b not in node_by_id:
            continue
        _, ax_, ay_, aw, ah, *_ = node_by_id[a]
        _, bx_, by_, bw, bh, *_ = node_by_id[b]
        x1 = ax_ + aw / 2
        y1 = ay_ + ah / 2
        x2 = bx_ + bw / 2
        y2 = by_ + bh / 2
        # anchor on the sides for a horizontal connection
        if abs(y1 - y2) < abs(x2 - x1):
            if x2 > x1:
                x1 = ax_ + aw
                x2 = bx_
            else:
                x1 = ax_
                x2 = bx_ + bw
        else:
            if y2 > y1:
                y1 = ay_ + ah
                y2 = by_
            else:
                y1 = ay_
                y2 = by_ + bh
        parts.append(
            f'<path d="M {x1:.1f} {y1:.1f} L {x2:.1f} {y2:.1f}" '
            f'stroke="{PALETTE["light"]}" stroke-width="1.5" fill="none" '
            f'marker-end="url(#arrow)"/>')
        if label:
            mx = (x1 + x2) / 2
            my = (y1 + y2) / 2
            parts.append(
                f'<text x="{mx:.1f}" y="{my-4:.1f}" font-size="9" '
                f'fill="{PALETTE["neutral"]}" text-anchor="middle">{esc(label)}</text>')

    # nodes
    for n in NODES:
        nid, x, y, w, h, lines, fill, stroke, role = n
        if role in ("lane", "hidden") or not lines:
            continue
        if role == "note":
            parts.append(
                f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" '
                f'fill="{fill}" stroke="{stroke}" stroke-width="1" '
                f'stroke-dasharray="4 3"/>')
        elif role == "gate":
            parts.append(
                f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" '
                f'fill="{fill}" stroke="{stroke}" stroke-width="1.6"/>')
        else:
            parts.append(
                f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" '
                f'fill="{fill}" stroke="{stroke}" stroke-width="1.3"/>')

        if role == "out":
            parts.append(
                f'<rect x="{x}" y="{y}" width="5" height="{h}" rx="2" '
                f'fill="{PALETTE["highlight"]}"/>')

        # text
        if role == "note":
            cy = y + 17
            for i, line in enumerate(lines):
                bold = ' font-weight="bold"' if i == 0 else ''
                size = 11 if i == 0 else 10
                fill = PALETTE["dark"] if i == 0 else PALETTE["neutral"]
                parts.append(
                    f'<text x="{x+12}" y="{cy}" font-size="{size}"{bold} '
                    f'fill="{fill}">{esc(line)}</text>')
                cy += 15
            continue

        if role == "gate" and lines and lines[0].isupper():
            cy = y + 16
            for i, line in enumerate(lines):
                bold = ' font-weight="bold"' if i == 0 else ''
                size = 11 if i == 0 else 9.8
                parts.append(
                    f'<text x="{x+11}" y="{cy}" font-size="{size}"{bold} '
                    f'fill="{PALETTE["dark"] if i==0 else PALETTE["neutral"]}">'
                    f'{esc(line)}</text>')
                cy += 14 if i == 0 else 12.5
            continue

        # wrapped body
        head = lines[0]
        body = lines[1:]
        parts.append(
            f'<text x="{x+11}" y="{y+17}" font-size="11" font-weight="bold" '
            f'fill="{PALETTE["dark"]}">{esc(head)}</text>')
        cy = y + 31
        for line in body:
            for sub in wrap(line, 34):
                parts.append(
                    f'<text x="{x+11}" y="{cy}" font-size="9.6" '
                    f'fill="{PALETTE["neutral"]}">{esc(sub)}</text>')
                cy += 12.5

    # arrowhead
    parts.insert(2, f'<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" '
                    f'refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
                    f'<path d="M 0 0 L 10 5 L 0 10 z" fill="{PALETTE["light"]}"/>'
                    f'</marker></defs>')
    parts.append("</g></svg>")
    return "\n".join(parts)


def build_drawio() -> str:
    """Uncompressed Draw.io source carrying the same node/edge graph."""
    d = ["<mxfile host=\"app.diagrams.net\" modified=\"2026-11-24T00:00:00.000Z\" "
         "agent=\"p1-figure-builder\" version=\"24.0.0\" type=\"device\">",
         "  <diagram id=\"p1-framework\" name=\"Model framework\">",
         "    <mxGraphModel dx=\"1400\" dy=\"900\" grid=\"0\" gridSize=\"10\" "
         "guides=\"1\" tooltips=\"1\" connect=\"1\" arrows=\"1\" fold=\"1\" "
         "page=\"1\" pageScale=\"1\" pageWidth=\"1600\" pageHeight=\"1100\" "
         "math=\"0\" shadow=\"0\">",
         "      <root>",
         "        <mxCell id=\"0\"/>",
         "        <mxCell id=\"1\" parent=\"0\"/>"]
    idx = {}
    for i, (nid, x, y, w, h, lines, fill, stroke, role) in enumerate(NODES):
        if role == "hidden" or not lines:
            continue
        idx[nid] = f"n{i}"
        if role == "lane":
            continue
        style = {
            "data": "rounded=1;whiteSpace=wrap;html=1;fillColor=%s;strokeColor=%s;"
                    "fontSize=10;align=left;verticalAlign=top;spacingLeft=8;spacingTop=4;"
                    % (fill, stroke),
            "model": "rounded=1;whiteSpace=wrap;html=1;fillColor=%s;strokeColor=%s;"
                     "fontSize=10;align=left;verticalAlign=top;spacingLeft=8;spacingTop=4;"
                     % (fill, stroke),
            "gate": "rounded=1;whiteSpace=wrap;html=1;fillColor=%s;strokeColor=%s;"
                    "fontSize=10;align=left;verticalAlign=top;spacingLeft=8;spacingTop=4;"
                    "strokeWidth=2;" % (fill, stroke),
            "out": "rounded=1;whiteSpace=wrap;html=1;fillColor=%s;strokeColor=%s;"
                   "fontSize=10;align=left;verticalAlign=top;spacingLeft=8;spacingTop=4;"
                   "strokeWidth=2;" % (fill, stroke),
            "note": "rounded=0;whiteSpace=wrap;html=1;fillColor=%s;strokeColor=%s;"
                    "fontSize=10;align=left;verticalAlign=top;spacingLeft=8;spacingTop=4;"
                    "dashed=1;" % (fill, stroke),
        }[role]
        value = "&lt;br&gt;".join(esc(l).replace("&amp;amp;", "&amp;")
                                 for l in lines)
        d.append(f'        <mxCell id="n{i}" value="{value}" style="{style}" '
                 f'parent="1" vertex="1">')
        d.append(f'          <mxGeometry x="{x}" y="{y}" width="{w}" height="{h}" '
                 f'as="geometry"/>')
        d.append("        </mxCell>")
    for i, (a, b, label) in enumerate(EDGES):
        if a not in idx or b not in idx:
            continue
        style = ("edgeStyle=none;html=1;rounded=0;strokeColor=%s;strokeWidth=1.5;"
                 "endArrow=block;endFill=1;" % PALETTE["light"])
        if label:
            style += "labelBackgroundColor=#FFFFFF;fontSize=9;fontColor=%s;" \
                     % PALETTE["neutral"]
            value = esc(label)
        else:
            value = ""
        d.append(f'        <mxCell id="e{i}" value="{value}" style="{style}" '
                 f'edge="1" parent="1" source="{idx[a]}" target="{idx[b]}">')
        d.append('          <mxGeometry relative="1" as="geometry"/>')
        d.append("        </mxCell>")
    d.append("      </root>")
    d.append("    </mxGraphModel>")
    d.append("  </diagram>")
    d.append("</mxfile>")
    return "\n".join(d)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    svg = build_svg()
    (OUT / "P1_model_framework.svg").write_text(svg, encoding="utf-8")
    print(f"[ok] P1_model_framework.svg ({len(svg)} bytes)")
    dx = build_drawio()
    (OUT / "P1_model_framework.drawio").write_text(dx, encoding="utf-8")
    print(f"[ok] P1_model_framework.drawio ({len(dx)} bytes)")


if __name__ == "__main__":
    main()
