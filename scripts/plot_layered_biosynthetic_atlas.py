#!/usr/bin/env python3
"""Render a traceable PCYPCatDB reaction-module atlas from frozen records.

This script deliberately does *not* estimate pathway coverage or reaction
ablation.  Those claims require a licensed/curated external pathway reference
panel that is not bundled with the frozen release.  Every green edge is one
real, frozen PCYPCatDB Event; the one grey edge is explicitly non-CYP context.
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
from collections import OrderedDict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch
from rdkit import Chem
from rdkit.Chem import Draw

ROOT = Path(__file__).resolve().parents[1]
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
TIERS = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_FIVE_TIER_RELEASE_2949.tsv"
OUT = ROOT / "outputs/layered_biosynthetic_network_atlas_draft_20261203"

GREEN = "#0B5D3B"
GREEN_DARK = "#073E28"
GREY = "#87919A"
INK = "#182129"
PANEL = "#F7F9F8"
ORANGE = "#D97706"  # legend only: no unrecorded reference edge was imported.


# The modules are curated visual samples, not claims of six complete pathways.
# In particular, the BIA and flavonoid modules contain experimentally recorded
# transformations from different source organisms and are marked as such.
MODULES = OrderedDict([
    ("A", {
        "title": "Lignan methylenedioxy bridge",
        "subtitle": "Sesamum indicum; consecutive recorded CYP81Q1 steps",
        "nodes": [("pino", "(+)-pinoresinol", (0.14, 0.57)),
                  ("pipe", "(+)-piperitol", (0.50, 0.57)),
                  ("sesa", "(+)-sesamin", (0.86, 0.57))],
        "edges": [("pino", "pipe", "PCYP_EVT_43d09ec5c89df69f", "CYP81Q1", "RECORDED_CYP"),
                  ("pipe", "sesa", "PCYP_EVT_6b81cdef09280498", "CYP81Q1", "RECORDED_CYP")],
    }),
    ("B", {
        "title": "Triterpenoid oxidative branch",
        "subtitle": "Glycyrrhiza uralensis; recorded CYP steps",
        "nodes": [("amyr", "β-amyrin", (0.14, 0.57)),
                  ("oxo", "11-oxo-β-amyrin", (0.50, 0.57)),
                  ("gly", "glycyrrhetinic acid", (0.86, 0.57))],
        "edges": [("amyr", "oxo", "PCYP_EVT_47d556e5dcd015b8", "CYP88D6", "RECORDED_CYP"),
                  ("oxo", "gly", "PCYP_EVT_3fce6fd4f49d93d0", "CYP72A154", "RECORDED_CYP")],
    }),
    ("C", {
        "title": "Artemisinin precursor module",
        "subtitle": "Artemisia annua; grey arrow is non-CYP context",
        "nodes": [("amor", "amorpha-4,11-diene", (0.12, 0.57)),
                  ("alcohol", "artemisinic alcohol", (0.39, 0.57)),
                  ("ald", "artemisinic aldehyde", (0.66, 0.57)),
                  ("acid", "artemisinic acid", (0.91, 0.57))],
        "edges": [("amor", "alcohol", "PCYP_EVT_23cdfd8a0285cb69", "CYP71AV1", "RECORDED_CYP"),
                  ("alcohol", "ald", "PCYP_EVT_9cadbac66f8b52c8", "CYP71AV1", "RECORDED_CYP"),
                  ("ald", "acid", "PCYP_EVT_2f5488939e02dc83", "ALDH1", "CONTEXT_NON_CYP")],
    }),
    ("D", {
        "title": "Benzylisoquinoline CYP branches",
        "subtitle": "Recorded reactions; species differ across branches",
        "nodes": [("ret", "(S)-reticuline", (0.14, 0.53)),
                  ("scou", "(S)-scoulerine", (0.51, 0.73)),
                  ("cory", "(S)-corytuberine", (0.51, 0.28)),
                  ("can", "(S)-canadine", (0.87, 0.73))],
        "edges": [("ret", "scou", "PCYP_EVT_0de9bee4dbba70f6", "CYP71BG29", "RECORDED_CYP"),
                  ("ret", "cory", "PCYP_EVT_337e9e1227761930", "CYP80G2", "RECORDED_CYP"),
                  ("scou", "can", "PCYP_EVT_06322a57b7c6f28f", "CYP719A21", "RECORDED_CYP")],
    }),
    ("E", {
        "title": "Flavonoid oxidative module",
        "subtitle": "Recorded reactions; species differ between steps",
        "nodes": [("nar", "(2S)-naringenin", (0.14, 0.57)),
                  ("eri", "eriodictyol", (0.50, 0.57)),
                  ("lut", "luteolin", (0.86, 0.57))],
        "edges": [("nar", "eri", "PCYP_EVT_56d34ec63959a52a", "CYP75B", "RECORDED_CYP"),
                  ("eri", "lut", "PCYP_EVT_9f5032739fe0ebe2", "CYP75B3", "RECORDED_CYP")],
    }),
    ("F", {
        "title": "Brassinosteroid oxidation / catabolism",
        "subtitle": "Arabidopsis thaliana; recorded CYP steps",
        "nodes": [("dcast", "6-deoxocastasterone", (0.12, 0.57)),
                  ("cast", "castasterone", (0.39, 0.57)),
                  ("bl", "brassinolide", (0.66, 0.57)),
                  ("hbl", "26-hydroxybrassinolide", (0.91, 0.57))],
        "edges": [("dcast", "cast", "PCYP_EVT_75c0421203e42919", "CYP85A2", "RECORDED_CYP"),
                  ("cast", "bl", "PCYP_EVT_5ab0da29040ca9c1", "CYP85A2", "RECORDED_CYP"),
                  ("bl", "hbl", "PCYP_EVT_c3b462b6832408cf", "CYP72B1", "RECORDED_CYP")],
    }),
])


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path, key: str) -> dict[str, dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return {r[key]: r for r in csv.DictReader(handle, delimiter="\t")}


def mol_image(smiles: str, size=(150, 82)):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid frozen SMILES: {smiles}")
    return Draw.MolToImage(mol, size=size, kekulize=False)


def add_node(ax, xy, name, smiles):
    x, y = xy
    box = FancyBboxPatch((x - .125, y - .205), .25, .41,
                         boxstyle="round,pad=0.012,rounding_size=0.018",
                         linewidth=.65, edgecolor="#CBD5D0", facecolor="white", zorder=1)
    ax.add_patch(box)
    # Keep structures inside their cards at the final 17.2-inch figure width.
    image = OffsetImage(mol_image(smiles), zoom=.37)
    ab = AnnotationBbox(image, (x, y + .035), frameon=False, zorder=2)
    ax.add_artist(ab)
    ax.text(x, y - .15, name, ha="center", va="top", color=INK, fontsize=6.9,
            wrap=True, zorder=3)


def add_edge(ax, src, dst, label, role):
    color = GREEN if role == "RECORDED_CYP" else GREY
    style = "-" if role == "RECORDED_CYP" else "-"
    width = 2.4 if role == "RECORDED_CYP" else 1.15
    dx, dy = dst[0] - src[0], dst[1] - src[1]
    start = (src[0] + .14 * (1 if dx >= 0 else -1), src[1] + .025 * dy)
    end = (dst[0] - .14 * (1 if dx >= 0 else -1), dst[1] - .025 * dy)
    arrow = FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=12,
                            linewidth=width, color=color, linestyle=style, zorder=0,
                            connectionstyle="arc3,rad=0.0")
    ax.add_patch(arrow)
    mx, my = (src[0] + dst[0]) / 2, (src[1] + dst[1]) / 2
    ax.text(mx, my + (0.11 if abs(dy) < .08 else .035), label, ha="center", va="center",
            fontsize=6.4, color=color, fontweight="bold" if role == "RECORDED_CYP" else "normal",
            bbox=dict(boxstyle="round,pad=.12", facecolor="white", edgecolor="none", alpha=.92), zorder=4)


def write_sources(records, tier_map, resolved):
    src = OUT / "source_data"
    src.mkdir(parents=True, exist_ok=True)
    node_rows, edge_rows, ledger = [], [], []
    for module_id, mod in MODULES.items():
        node_smiles = {}
        for source, target, event_id, enzyme, role in mod["edges"]:
            r = records[event_id]
            node_smiles.setdefault(source, r["Substrate_SMILES"])
            node_smiles.setdefault(target, r["Product_SMILES"])
            edge_rows.append({
                "module": module_id, "module_title": mod["title"], "source_node": source,
                "target_node": target, "edge_role": role, "display_label": enzyme,
                "source_event_id": event_id, "pmid": r["PMID"], "source_organism": r["Source_Organism"],
                "evidence_policy_grade": r["Evidence_Policy_Grade"],
                "five_tier_grade": tier_map[event_id]["GOLD_FIVE_TIER"] if event_id in tier_map else "",
                "chemical_validation": r["Chemical_Validation_Status"],
                "frozen_evidence_passed": r["Evidence_Passed"],
                "coverage_status": "NOT_EVALUABLE_NO_EXTERNAL_REFERENCE_DENOMINATOR",
                "note": ("Grey context edge is ALDH1, not a CYP Event; its source Event is retained only to document the excluded CYP71AV1 attribution."
                         if role == "CONTEXT_NON_CYP" else "Recorded PCYPCatDB CYP Event."),
            })
        for node_id, name, _ in mod["nodes"]:
            node_rows.append({"module": module_id, "module_title": mod["title"], "node_id": node_id,
                              "compound_name": name, "smiles": node_smiles[node_id],
                              "smiles_sha256": hashlib.sha256(node_smiles[node_id].encode()).hexdigest()})
        cyp_n = sum(e["edge_role"] == "RECORDED_CYP" for e in edge_rows if e["module"] == module_id)
        context_n = sum(e["edge_role"] == "CONTEXT_NON_CYP" for e in edge_rows if e["module"] == module_id)
        ledger.append({"module": module_id, "module_title": mod["title"], "recorded_cyp_events": cyp_n,
                       "context_non_cyp_edges": context_n, "external_reference_cyp_steps": "N/A",
                       "coverage": "NOT_EVALUABLE", "reason": "No licensed/curated external plant pathway reference panel imported."})
    for filename, rows in [("atlas_nodes.tsv", node_rows), ("atlas_edges.tsv", edge_rows),
                           ("coverage_matrix_NOT_EVALUABLE.tsv", ledger)]:
        with (src / filename).open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
            writer.writeheader(); writer.writerows(rows)
    return node_rows, edge_rows, ledger


def render(records):
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "svg.fonttype": "none"})
    fig, axes = plt.subplots(2, 3, figsize=(17.2, 10.4), facecolor="white")
    fig.subplots_adjust(left=.035, right=.985, top=.91, bottom=.115, wspace=.10, hspace=.24)
    for ax, (module_id, mod) in zip(axes.flat, MODULES.items()):
        ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
        ax.add_patch(FancyBboxPatch((.005, .01), .99, .98, boxstyle="round,pad=.012,rounding_size=.018",
                                    linewidth=.8, edgecolor="#D8E0DC", facecolor=PANEL, zorder=-10))
        ax.text(.035, .945, module_id, fontsize=12, fontweight="bold", color=GREEN_DARK, va="top")
        ax.text(.10, .945, mod["title"], fontsize=10.5, fontweight="bold", color=INK, va="top")
        ax.text(.10, .882, mod["subtitle"], fontsize=6.9, color="#52606B", va="top")
        node_lookup = {node_id: (name, xy) for node_id, name, xy in mod["nodes"]}
        smiles = {}
        for src, dst, eid, _, _ in mod["edges"]:
            smiles.setdefault(src, records[eid]["Substrate_SMILES"])
            smiles.setdefault(dst, records[eid]["Product_SMILES"])
        for src, dst, _, enzyme, role in mod["edges"]:
            add_edge(ax, node_lookup[src][1], node_lookup[dst][1], enzyme, role)
        for node_id, name, xy in mod["nodes"]:
            add_node(ax, xy, name, smiles[node_id])
    fig.suptitle("PCYPCatDB: layered atlas of selected, frozen CYP reaction modules", x=.04, ha="left",
                 y=.975, fontsize=17, fontweight="bold", color=INK)
    fig.text(.04, .94, "Every green arrow is a source-linked Event in the frozen release. Modules are representative reaction maps, not complete pathway reconstructions.",
             fontsize=8.5, color="#44515B")
    legend = [Patch(facecolor=GREEN, edgecolor=GREEN, label="Recorded PCYPCatDB CYP event"),
              Patch(facecolor=GREY, edgecolor=GREY, label="Non-CYP metabolic context"),
              Patch(facecolor=ORANGE, edgecolor=ORANGE, label="Unrecorded reference CYP step (not assessed in this figure)")]
    fig.legend(handles=legend, loc="lower left", bbox_to_anchor=(.04, .04), ncol=3, frameon=False, fontsize=8)
    fig.text(.04, .013, "Coverage and reaction-ablation panels are intentionally not reported: the frozen bundle contains no licensed external pathway denominator for these modules.",
             fontsize=7.5, color="#5A6570")
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf", "svg"):
        fig.savefig(OUT / f"Figure_layered_biosynthetic_atlas.{ext}", dpi=320 if ext == "png" else None,
                    bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main():
    if not MASTER.exists() or not TIERS.exists():
        raise SystemExit("Frozen input table(s) not found.")
    records = read_tsv(MASTER, "Linked_Event_IDs")
    tier_map = read_tsv(TIERS, "Linked_Event_ID")
    expected = {e[2] for m in MODULES.values() for e in m["edges"]}
    missing = expected - records.keys()
    if missing:
        raise SystemExit(f"Selected Event IDs absent from frozen master: {sorted(missing)}")
    for eid in expected:
        for side in ("Substrate_SMILES", "Product_SMILES"):
            if not records[eid][side] or Chem.MolFromSmiles(records[eid][side]) is None:
                raise SystemExit(f"{eid}: invalid or missing {side}")
    _, edges, ledger = write_sources(records, tier_map, {})
    render(records)
    documented = [e for e in edges if e["edge_role"] == "RECORDED_CYP"]
    metadata = {
        "figure_type": "representative source-linked CYP reaction atlas",
        "frozen_master": str(MASTER.relative_to(ROOT)), "frozen_master_sha256": sha256(MASTER),
        "frozen_five_tier": str(TIERS.relative_to(ROOT)), "frozen_five_tier_sha256": sha256(TIERS),
        "recorded_cyp_edges": len(documented), "context_non_cyp_edges": len(edges) - len(documented),
        "external_reference_coverage": "NOT_EVALUABLE_NO_EXTERNAL_REFERENCE_DENOMINATOR",
        "reaction_ablation": "NOT_REPORTED_NO_COMPLETE_DIRECTED_REFERENCE_NETWORK",
    }
    (OUT / "FIGURE_METADATA.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (OUT / "README.md").write_text(
        "# Layered biosynthetic reaction-module atlas\n\n"
        "This package renders six representative, source-linked CYP reaction modules from the frozen PCYPCatDB release. "
        "It is **not** a complete pathway atlas and reports neither pathway coverage nor reaction-ablation effects. "
        "Those two analyses require an imported, licensed or otherwise curated external pathway-reference denominator.\n\n"
        "Green arrows are recorded PCYPCatDB CYP Events; the sole grey arrow is labelled non-CYP metabolic context. "
        "`source_data/atlas_edges.tsv` is the full figure provenance ledger.\n\n"
        "To reproduce: `MPLCONFIGDIR=/tmp/mpl venv/bin/python scripts/plot_layered_biosynthetic_atlas.py`.\n",
        encoding="utf-8")
    print(json.dumps(metadata, ensure_ascii=False))


if __name__ == "__main__":
    main()
