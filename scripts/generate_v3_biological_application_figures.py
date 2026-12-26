#!/usr/bin/env python3
"""Create evidence-bounded manuscript figures for the V3 application layer.

The program reads the frozen master and V3 stratification only.  Figure A
contains independent Layer I transformations; it intentionally does *not* draw
unverified inter-fragment pathway links.  Figure B is a count chart (9/8/2).
Figure C is a conceptual scope diagram and does not represent a microbial
reaction as accepted PCYPCatDB data.
"""
from __future__ import annotations

import csv
import hashlib
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor


ROOT = Path(__file__).resolve().parents[1]
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
V3 = ROOT / "outputs/core_biosynthetic_pathway_panel_v3_20261203"
OUT = ROOT / "outputs/v3_biological_application_figures_20261203"

EVENT_IDS = [
    "PCYP_EVT_43d09ec5c89df69f", "PCYP_EVT_6b81cdef09280498",
    "PCYP_EVT_47d556e5dcd015b8", "PCYP_EVT_3fce6fd4f49d93d0",
    "PCYP_EVT_23cdfd8a0285cb69", "PCYP_EVT_9cadbac66f8b52c8",
    "PCYP_EVT_7d63aff8ed8537f8",
    "PCYP_EVT_0f015993612fa0ec", "PCYP_EVT_4c42acdcd645d551",
]
CONTEXT = {
    "PCYP_EVT_43d09ec5c89df69f": "Sesamin context",
    "PCYP_EVT_6b81cdef09280498": "Sesamin context",
    "PCYP_EVT_47d556e5dcd015b8": "Glycyrrhizin context",
    "PCYP_EVT_3fce6fd4f49d93d0": "Glycyrrhizin context",
    "PCYP_EVT_23cdfd8a0285cb69": "Artemisinin context",
    "PCYP_EVT_9cadbac66f8b52c8": "Artemisinin context",
    "PCYP_EVT_7d63aff8ed8537f8": "Vindoline context",
    "PCYP_EVT_0f015993612fa0ec": "Glucobrassicin context",
    "PCYP_EVT_4c42acdcd645d551": "Glucobrassicin context",
}

# Wong / colour-blind-aware roles. Teal is evidence-anchored Layer I; amber is
# source-supported but unclosed; neutral gray is unresolved/design-only.
TEAL = "#007C73"
AMBER = "#D98E04"
GRAY = "#727272"
INK = "#202124"
PALE_TEAL = "#E7F3F1"
PALE_AMBER = "#FFF4DA"
PALE_GRAY = "#F1F1F1"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def configure() -> None:
    plt.rcParams.update({
        "font.family": "Arial",
        "font.size": 7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.unicode_minus": False,
        "figure.facecolor": "white",
    })


def exports(fig: plt.Figure, stem: str) -> None:
    fig.savefig(OUT / f"{stem}.svg", bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / f"{stem}.png", dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / f"{stem}_preview.png", dpi=180, bbox_inches="tight", facecolor="white")


def molecule_image(smiles: str, key: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"invalid frozen SMILES for {key}")
    rdDepictor.Compute2DCoords(mol)
    drawer = Draw.MolDraw2DSVG(520, 270)
    drawer.drawOptions().bondLineWidth = 1.5
    drawer.drawOptions().addStereoAnnotation = False
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    (OUT / "molecule_svgs" / f"{key}.svg").write_text(drawer.GetDrawingText(), encoding="utf-8")
    return Draw.MolToImage(mol, size=(520, 270), kekulize=True)


def short_species(name: str) -> str:
    bits = name.split()
    return f"{bits[0][0]}. {' '.join(bits[1:])}" if len(bits) > 1 else name


def reaction_axis(ax, row: dict[str, str], molecule_cache: dict[str, object]) -> None:
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    context = row["Biosynthetic_Context"]
    ax.text(0.035, 0.98, context, color=TEAL, weight="bold", va="top", fontsize=7)
    # Structure images are generated directly from frozen SMILES and cached.
    ax.imshow(molecule_cache[row["Substrate_SMILES"]], extent=(0.02, 0.39, 0.25, 0.82), aspect="auto", zorder=1)
    ax.imshow(molecule_cache[row["Product_SMILES"]], extent=(0.61, 0.98, 0.25, 0.82), aspect="auto", zorder=1)
    ax.add_patch(FancyArrowPatch((0.41, 0.55), (0.59, 0.55), arrowstyle="-|>", mutation_scale=12, lw=1.8, color=TEAL))
    ax.text(0.50, 0.74, row["Enzyme_Standard_Name"], ha="center", va="bottom", fontsize=6.6, weight="bold", color=INK)
    ax.text(0.50, 0.67, short_species(row["Source_Organism"]), ha="center", va="bottom", fontsize=5.7, style="italic", color=INK)
    ax.text(0.50, 0.16, row["Linked_Event_IDs"].replace("PCYP_EVT_", "Event "), ha="center", va="center", fontsize=5.4, color=GRAY)
    ax.text(0.205, 0.19, textwrap.fill(row["Substrate_Name"], width=22), ha="center", va="top", fontsize=5.6, color=INK)
    ax.text(0.795, 0.19, textwrap.fill(row["Product_Name"], width=22), ha="center", va="top", fontsize=5.6, color=INK)


def make_figure_a(rows: list[dict[str, str]]) -> None:
    # 2-column, 5-row grid preserves chemical legibility at double-column width.
    fig, axes = plt.subplots(5, 2, figsize=(7.2, 8.25), constrained_layout=True)
    axes_flat = axes.ravel()
    cache = {}
    for row in rows:
        for smiles in (row["Substrate_SMILES"], row["Product_SMILES"]):
            if smiles not in cache:
                cache[smiles] = molecule_image(smiles, hashlib.sha1(smiles.encode()).hexdigest()[:12])
    for index, row in enumerate(rows):
        reaction_axis(axes_flat[index], row, cache)
    axes_flat[-1].set_axis_off()
    axes_flat[-1].text(0.05, 0.72, "Layer I", color=TEAL, fontweight="bold", fontsize=8, transform=axes_flat[-1].transAxes)
    axes_flat[-1].text(0.05, 0.53, "Confirmed frozen-Event\nCYP transformations", fontsize=7, color=INK, transform=axes_flat[-1].transAxes)
    axes_flat[-1].text(0.05, 0.27, "Each row is an independent\nevidence-anchored fragment.\nNo unverified pathway links shown.", fontsize=6, color=GRAY, transform=axes_flat[-1].transAxes)
    fig.text(0.005, 0.99, "a", fontsize=9, fontweight="bold", va="top")
    exports(fig, "Figure_A_layer_I_chemical_transformations")
    plt.close(fig)


def make_figure_b() -> None:
    labels = ["Layer I\nconfirmed mapped\nCYP events", "Layer II\nsource-supported,\nnot edge-accepted", "Layer III\nunresolved or\nunmapped"]
    values = [9, 8, 2]
    colors = [TEAL, AMBER, GRAY]
    hatches = ["", "///", "xx"]
    fig, ax = plt.subplots(figsize=(3.5, 3.1), constrained_layout=True)
    bars = ax.bar(range(3), values, color=colors, edgecolor=INK, linewidth=0.8)
    for bar, hatch, value in zip(bars, hatches, values):
        bar.set_hatch(hatch)
        ax.text(bar.get_x() + bar.get_width() / 2, value + 0.35, str(value), ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax.set_ylim(0, 10.8)
    ax.set_ylabel("Items (n)")
    ax.set_xticks(range(3), labels, fontsize=6)
    ax.set_yticks([0, 2, 4, 6, 8, 10])
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=3, width=0.8)
    ax.text(-0.14, 1.03, "b", fontsize=9, fontweight="bold", transform=ax.transAxes)
    ax.text(0.02, 0.97, "V3 plant biosynthetic-context evidence", fontsize=6.5, va="top", transform=ax.transAxes, color=GRAY)
    exports(fig, "Figure_B_evidence_stratification")
    plt.close(fig)


def box(ax, xy, size, title, body, face, edge, dashed=False, fontsize=7):
    x, y = xy
    w, h = size
    patch = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.025", facecolor=face, edgecolor=edge, linewidth=1.2, linestyle="--" if dashed else "-")
    ax.add_patch(patch)
    ax.text(x + w / 2, y + h * .68, title, ha="center", va="center", fontsize=fontsize, weight="bold", color=INK)
    ax.text(x + w / 2, y + h * .35, body, ha="center", va="center", fontsize=fontsize - .5, color=INK, linespacing=1.3)


def arrow(ax, a, b, color=INK, dashed=False):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=12, lw=1.2, color=color, linestyle="--" if dashed else "-"))


def make_figure_c() -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.0), constrained_layout=True)
    ax.set_axis_off(); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0.01, 0.98, "c", fontsize=9, fontweight="bold", va="top")
    # Empirical lane
    ax.text(0.02, 0.89, "Current manuscript evidence", color=TEAL, fontsize=8, fontweight="bold")
    box(ax, (0.03, 0.55), (0.22, 0.23), "Frozen master", "PCYPCatDB\nread-only input", PALE_TEAL, TEAL)
    box(ax, (0.39, 0.55), (0.23, 0.23), "Evidence stratification", "Layer I  9\nLayer II  8\nLayer III  2", PALE_TEAL, TEAL)
    box(ax, (0.76, 0.55), (0.21, 0.23), "Biological application", "Plant CYP\nreaction fragments", PALE_TEAL, TEAL)
    arrow(ax, (0.25, .665), (0.39, .665), TEAL)
    arrow(ax, (0.62, .665), (0.76, .665), TEAL)
    ax.text(0.71, .70, "only Layer I\nempirical fragments", ha="center", fontsize=5.5, color=GRAY)
    # design scope lane
    ax.plot([.03, .97], [.41, .41], color="#B5B5B5", lw=.8)
    ax.text(0.02, 0.34, "Database design scope / future extension", color=GRAY, fontsize=8, fontweight="bold")
    box(ax, (0.03, 0.08), (0.25, 0.18), "Plant and microbial CYP", "intended organismal\nscope", PALE_GRAY, GRAY, dashed=True)
    box(ax, (0.40, 0.08), (0.25, 0.18), "Future verification", "species · CYP identity\nstructure · original evidence\nchemical QC · Event admission", PALE_GRAY, GRAY, dashed=True, fontsize=6.7)
    box(ax, (0.77, 0.08), (0.20, 0.18), "Not used here", "no microbial reaction\ncoverage or ablation", PALE_GRAY, GRAY, dashed=True)
    arrow(ax, (0.28, .17), (0.40, .17), GRAY, dashed=True)
    arrow(ax, (0.65, .17), (0.77, .17), GRAY, dashed=True)
    ax.text(.5, .465, "Solid teal = current empirical evidence; dashed gray = scope only, not a current result", ha="center", fontsize=6, color=GRAY)
    exports(fig, "Figure_C_cross_kingdom_scope_framework")
    plt.close(fig)


def write_docs(rows: list[dict[str, str]]) -> None:
    write_tsv(OUT / "FIGURE_A_LAYER_I_SOURCE_DATA.tsv", rows)
    write_tsv(OUT / "FIGURE_B_SOURCE_DATA.tsv", [
        {"Evidence_Layer": "Layer I", "Count": "9", "Definition": "Confirmed, frozen-Event-mapped CYP transformations"},
        {"Evidence_Layer": "Layer II", "Count": "8", "Definition": "Source-supported relationship, not accepted as an edge"},
        {"Evidence_Layer": "Layer III", "Count": "2", "Definition": "Unresolved or unmapped"},
    ])
    (OUT / "FIGURE_ARGUMENT_CONTRACT.md").write_text("""# V3 biological application figures — argument contract

## Main claim

PCYPCatDB captures experimentally supported CYP-catalyzed transformations across diverse **plant** biosynthetic contexts, while the evidence boundary remains explicit.

| Panel | Claim | Data source | Method | Explicitly excluded |
|---|---|---|---|---|
| Figure A | Nine confirmed Layer I CYP transformations can be organized by biosynthetic context without asserting complete pathways. | `FIGURE_A_LAYER_I_SOURCE_DATA.tsv` from frozen master | RDKit 2D structures; independent reaction rows | Unverified inter-fragment links and complete pathways |
| Figure B | The application evidence has three distinct strata: 9/8/2. | `FIGURE_B_SOURCE_DATA.tsv` | Categorical bar chart | Any rate, coverage denominator, or performance statistic |
| Figure C | Cross-kingdom scope is a database-design concept; only plant evidence is an empirical current result. | `BIOLOGICAL_APPLICATION_SCOPE_FREEZE.json` | Vector schematic | Microbial reaction acceptance or comparison |

## Material passports

- Frozen master: `deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv`\n- Required master SHA256: `d147db1b1f4188b18b9ee57a5adc9a62765a25083ed7e7d6f27527b1b8f17236`\n- V3 evidence strata: `outputs/core_biosynthetic_pathway_panel_v3_20261203/V3_FINAL_EVIDENCE_STRATIFICATION.tsv`\n- Scope boundary: `outputs/core_biosynthetic_pathway_panel_v3_20261203/BIOLOGICAL_APPLICATION_SCOPE_FREEZE.json`

## Palette semantics

- teal, solid: Layer I/current empirical evidence;
- amber, hatched: Layer II/source-supported but unclosed;
- gray, crosshatched or dashed: Layer III or design-only scope.
""", encoding="utf-8")
    (OUT / "CAPTIONS.md").write_text("""# Draft captions

**Figure A. Evidence-anchored CYP transformations across plant biosynthetic contexts.** Nine Layer I transformations are drawn from their frozen substrate and product SMILES. Each horizontal arrow is an independent accepted frozen Event and displays the CYP, organism, and Event identifier. The arrangement groups reactions by biosynthetic context only; it does not assert an unbroken pathway between fragments.

**Figure B. Evidence stratification of the V3 biological application layer.** Layer I comprises nine confirmed frozen-Event-mapped CYP transformations. Layer II comprises eight source-supported relationships that lack one or more requirements for edge acceptance. Layer III comprises two unresolved or unmapped items. Counts are categories, not a pathway-coverage denominator.

**Figure C. Boundary between current empirical application and cross-kingdom database scope.** The current manuscript uses only the evidence-stratified plant CYP reaction layer as empirical material. Plant and microbial CYP form the intended database design scope, but microbial reactions are not represented as accepted events or used in coverage, comparison, or ablation analyses until independent verification and formal Event admission are completed.
""", encoding="utf-8")
    (OUT / "README.md").write_text("""# V3 biological application figures

Generated from frozen, local PCYPCatDB inputs only. See `FIGURE_ARGUMENT_CONTRACT.md` for claims, sources, palette meanings, and exclusions. SVG/PDF retain editable vector text; the Figure A molecule depictions are additionally saved as individual RDKit SVG source files in `molecule_svgs/`.

These are evidence-bounded manuscript figures. They are not complete pathway maps, coverage figures, or reaction-ablation results.
""", encoding="utf-8")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "molecule_svgs").mkdir(exist_ok=True)
    configure()
    master_by_id = {r["Linked_Event_IDs"]: r for r in read_tsv(MASTER)}
    rows = []
    for event_id in EVENT_IDS:
        row = dict(master_by_id[event_id])
        if row["Evidence_Passed"] != "Y" or row["Chemical_Validation_Status"] != "PASS":
            raise ValueError(f"Layer I invariant failed for {event_id}")
        row["Biosynthetic_Context"] = CONTEXT[event_id]
        rows.append(row)
    write_docs(rows)
    make_figure_a(rows)
    make_figure_b()
    make_figure_c()
    (OUT / "MANIFEST.json").write_text(__import__("json").dumps({
        "frozen_master_sha256": sha256(MASTER),
        "layer_i_event_count": len(rows),
        "layer_i_event_ids": EVENT_IDS,
        "outputs": ["Figure_A_layer_I_chemical_transformations", "Figure_B_evidence_stratification", "Figure_C_cross_kingdom_scope_framework"],
        "interpretation_boundary": "No complete pathway or microbial empirical analysis is represented.",
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(f"generated={OUT} layer_i={len(rows)} master_sha256={sha256(MASTER)}")


if __name__ == "__main__":
    main()
