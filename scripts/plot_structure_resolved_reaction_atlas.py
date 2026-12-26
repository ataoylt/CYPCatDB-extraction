#!/usr/bin/env python3
"""Draw structure-resolved CYP reaction modules from the frozen PCYPCatDB release.

This is intentionally a cross-species reaction atlas, not a reconstructed
organismal pathway.  Every arrow is drawn from a single frozen master-table
record and retains its source organism and PMID.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import FancyArrowPatch, Patch
from rdkit import Chem
from rdkit.Chem import Draw

ROOT = Path(__file__).resolve().parents[1]
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
RELEASE = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_FIVE_TIER_RELEASE_2949.tsv"
OUT = ROOT / "outputs/structure_resolved_reaction_atlas_20261202"

GRADE_COLOR = {"GOLD": "#C65F00", "SILVER": "#E6A000", "BRONZE": "#2B7DBB"}


@dataclass(frozen=True)
class Selector:
    key: str
    pmid: str
    enzyme: str
    substrate: str
    product: str
    organism: str
    expected_grade: str


SELECTORS = [
    # Flavonoid module: arrows are separately evidenced; source species appear on arrows.
    Selector("flav_nar_api", "38069376", "CYP93G1", "naringenin", "apigenin", "Oryza sativa", "GOLD"),
    Selector("flav_nar_eri", "35595763", "CYP75B", "naringenin", "eriodictyol", "Dahlia variabilis", "GOLD"),
    Selector("flav_api_lut", "35595763", "CYP75B", "apigenin", "luteolin", "Dahlia variabilis", "GOLD"),
    # Diterpenoid module.
    Selector("dit_mil_fer", "23812755", "CYP76AH1", "miltiradiene", "ferruginol", "Salvia miltiorrhiza", "GOLD"),
    Selector("dit_fer_11oh", "27703160", "CYP76AH1", "ferruginol", "11-hydroxy ferruginol", "Salvia miltiorrhiza", "GOLD"),
    Selector("dit_11oh_car", "27703160", "CYP76AK8", "11-hydroxyferruginol", "carnosic acid", "Salvia rosmarinus", "GOLD"),
    # Triterpenoid module.
    Selector("tri_beta_ole", "24092881", "CYP716A52V2", "beta-amyrin", "oleanolic acid", "Panax ginseng", "GOLD"),
    Selector("tri_ole_hed", "26079384", "CYP72A68", "oleanolic acid", "hederagenin", "Medicago truncatula", "GOLD"),
    Selector("tri_hed_arj", "39072959", "CYP716C89", "hederagenin", "arjunolic acid", "Terminalia arjuna", "GOLD"),
    # Independently evidenced lower-tier examples. These are deliberately not joined.
    Selector("silver_lup_bet", "40435688", "CYP716A296", "Lupeol", "Betulin", "Aralia elata", "SILVER"),
    Selector("silver_cas_hcas", "25502595", "CYP726A14", "Casbene", "5-Hydroxy-casbene", "Ricinus communis", "SILVER"),
    Selector("bronze_shik", "39363925", "CYP98A2", "4-coumaroyl shikimate", "caffeoyl shikimate", "Petunia inflata", "BRONZE"),
    Selector("bronze_santal", "36117763", "CYP736A167", "β-santalene", "(Z)-β-santalol", "Santalum album", "BRONZE"),
]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def sole_event_id(row: dict[str, str]) -> str:
    parts = [x.strip() for x in row["Linked_Event_IDs"].split(";") if x.strip()]
    if len(parts) != 1:
        return ""
    return parts[0]


def norm(value: str) -> str:
    # Frozen names retain harmless typography differences (e.g. `11-hydroxy
    # ferruginol` versus `11-hydroxyferruginol`); identity is still anchored by
    # the row's exact SMILES, enzyme, organism and PMID.
    return "".join(ch for ch in value.casefold() if ch.isalnum())


def select_records(master: list[dict[str, str]], grade_by_event: dict[str, str]) -> dict[str, dict[str, str]]:
    selected: dict[str, dict[str, str]] = {}
    for spec in SELECTORS:
        hits = []
        for row in master:
            event_id = sole_event_id(row)
            if not event_id:
                continue
            if all((
                row["PMID"] == spec.pmid,
                row["Enzyme_Standard_Name"] == spec.enzyme,
                norm(row["Substrate_Name"]) == norm(spec.substrate),
                norm(row["Product_Name"]) == norm(spec.product),
                norm(row["Source_Organism"]) == norm(spec.organism),
            )):
                hits.append(row)
        if not hits:
            raise RuntimeError(f"{spec.key}: no matching frozen record")
        # Some frozen rows are fully duplicated Event records.  The display
        # therefore selects the lexicographically first immutable Event ID,
        # while the trace table records every equivalent ID.
        hits = sorted(hits, key=sole_event_id)
        row = dict(hits[0])
        row["Equivalent_Frozen_Event_IDs"] = ";".join(sole_event_id(h) for h in hits)
        row["grade"] = grade_by_event.get(sole_event_id(row), "")
        if row["grade"] != spec.expected_grade:
            raise RuntimeError(f"{spec.key}: expected {spec.expected_grade}, got {row['grade']}")
        if not row["Substrate_SMILES"] or not row["Product_SMILES"]:
            raise RuntimeError(f"{spec.key}: requires dual structures")
        selected[spec.key] = row
    return selected


def mol_image(smiles: str, size: tuple[int, int] = (270, 170)):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    return Draw.MolToImage(mol, size=size, kekulize=True, wedgeBonds=True, bgColor="white")


def show_molecule(ax, smiles: str, name: str, xy: tuple[float, float], zoom: float = 0.40) -> None:
    image = OffsetImage(mol_image(smiles), zoom=zoom)
    ax.add_artist(AnnotationBbox(image, xy, frameon=True, pad=0.16, bboxprops={"edgecolor": "#4A5560", "linewidth": 0.55, "facecolor": "white"}))
    ax.text(xy[0], xy[1] - 2.35 * zoom, name, ha="center", va="top", fontsize=6.5, style="italic")


def abbreviated_species(name: str) -> str:
    bits = name.split()
    return f"{bits[0][0]}. {' '.join(bits[1:])}" if len(bits) > 1 else name


def arrow(ax, start: tuple[float, float], end: tuple[float, float], row: dict[str, str], label_offset: float = 0.18, label_xy: tuple[float, float] | None = None) -> None:
    color = GRADE_COLOR[row["grade"]]
    p = FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=12, linewidth=2.05, color=color, connectionstyle="arc3,rad=0")
    ax.add_patch(p)
    midx, midy = (start[0] + end[0]) / 2, (start[1] + end[1]) / 2
    x, y = label_xy or (midx, midy + label_offset)
    reaction_type = row["Reaction_Type"].strip()
    label = f"{row['Enzyme_Standard_Name']} · {abbreviated_species(row['Source_Organism'])}" + (f"\n{reaction_type}" if reaction_type else "")
    ax.text(x, y, label, ha="center", va="bottom", fontsize=5.05, color="#28323C", linespacing=1.04)


def module(ax, title: str, reaction_keys: list[str], nodes: dict[str, tuple[float, float]], selected: dict[str, dict[str, str]], *, panel: str, note: str, label_positions: dict[str, tuple[float, float]]) -> None:
    ax.set_xlim(0, 10); ax.set_ylim(0, 5); ax.axis("off")
    ax.text(-0.06, 1.06, panel, transform=ax.transAxes, fontweight="bold", fontsize=12)
    ax.text(0, 4.86, title, fontweight="bold", fontsize=9)
    ax.text(0, 4.46, note, fontsize=5.7, color="#58616B")
    node_positions = {norm(name): pos for name, pos in nodes.items()}
    shown: dict[str, tuple[str, str]] = {}
    for key in reaction_keys:
        row = selected[key]
        shown.setdefault(norm(row["Substrate_Name"]), (row["Substrate_Name"], row["Substrate_SMILES"]))
        shown.setdefault(norm(row["Product_Name"]), (row["Product_Name"], row["Product_SMILES"]))
    for name_key, (name, smiles) in shown.items():
        show_molecule(ax, smiles, name, node_positions[name_key])
    for key in reaction_keys:
        row = selected[key]
        arrow(ax, node_positions[norm(row["Substrate_Name"])], node_positions[norm(row["Product_Name"])], row, label_xy=label_positions[key])


def grade_examples(ax, selected: dict[str, dict[str, str]]) -> None:
    ax.set_xlim(0, 10); ax.set_ylim(0, 5); ax.axis("off")
    ax.text(-0.06, 1.06, "D", transform=ax.transAxes, fontweight="bold", fontsize=12)
    ax.text(0, 4.86, "Evidence-tier examples with structure-resolved endpoints", fontweight="bold", fontsize=9)
    ax.text(0, 4.46, "Individual reactions are not merged into a pathway; arrow colour represents the frozen five-tier grade.", fontsize=5.7, color="#58616B")
    specs = [
        ("silver_lup_bet", (1.6, 3.25), (4.0, 3.25)),
        ("silver_cas_hcas", (6.0, 3.25), (8.4, 3.25)),
        ("bronze_shik", (1.6, 1.25), (4.0, 1.25)),
        ("bronze_santal", (6.0, 1.25), (8.4, 1.25)),
    ]
    for key, start, end in specs:
        row = selected[key]
        show_molecule(ax, row["Substrate_SMILES"], row["Substrate_Name"], start, zoom=0.31)
        show_molecule(ax, row["Product_SMILES"], row["Product_Name"], end, zoom=0.31)
        label_xy = ((start[0] + end[0]) / 2, 4.0 if start[1] > 2 else 2.0)
        arrow(ax, start, end, row, label_xy=label_xy)
    handles = [Patch(facecolor=c, edgecolor="none", label=g) for g, c in GRADE_COLOR.items()]
    ax.legend(handles=handles, loc="lower left", ncol=3, frameon=False, fontsize=6.2, handlelength=1.2, columnspacing=1.3)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    master, release = read_tsv(MASTER), read_tsv(RELEASE)
    grade_by_event = {r["Linked_Event_ID"]: r["GOLD_FIVE_TIER"] for r in release}
    selected = select_records(master, grade_by_event)
    print(f"Selected {len(selected)} frozen records with dual structures.", flush=True)

    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, axes = plt.subplots(4, 1, figsize=(183 / 25.4, 245 / 25.4), constrained_layout=True)
    fig.suptitle("Structure-resolved CYP reaction atlas from the frozen PCYPCatDB release", y=1.005, fontsize=10.5, fontweight="bold")
    module(
        axes[0], "Flavonoid chemistry", ["flav_nar_api", "flav_nar_eri", "flav_api_lut"],
        {"naringenin": (1.4, 2.55), "apigenin": (4.5, 3.35), "eriodictyol": (4.5, 1.45), "luteolin": (7.7, 3.35)}, selected,
        panel="A", note="Shared substrates are merged chemically; species labels on arrows prevent an in vivo pathway interpretation.",
        label_positions={"flav_nar_api": (2.35, 3.80), "flav_nar_eri": (2.35, 0.78), "flav_api_lut": (6.05, 4.02)}
    )
    module(
        axes[1], "Diterpenoid chemistry", ["dit_mil_fer", "dit_fer_11oh", "dit_11oh_car"],
        {"miltiradiene": (1.25, 2.45), "ferruginol": (4.0, 2.45), "11-hydroxy ferruginol": (6.75, 2.45), "carnosic acid": (9.35, 2.45)}, selected,
        panel="B", note="The final conversion is reported in a different Salvia species; this panel is a cross-species reaction atlas.",
        label_positions={"dit_mil_fer": (2.60, 3.45), "dit_fer_11oh": (5.35, 3.45), "dit_11oh_car": (8.05, 3.45)}
    )
    module(
        axes[2], "Triterpenoid chemistry", ["tri_beta_ole", "tri_ole_hed", "tri_hed_arj"],
        {"beta-amyrin": (1.25, 2.45), "oleanolic acid": (4.0, 2.45), "hederagenin": (6.75, 2.45), "arjunolic acid": (9.35, 2.45)}, selected,
        panel="C", note="Each reaction is independently supported in the named source organism; edges do not imply a single-species route.",
        label_positions={"tri_beta_ole": (2.60, 3.45), "tri_ole_hed": (5.35, 3.45), "tri_hed_arj": (8.05, 3.45)}
    )
    grade_examples(axes[3], selected)

    base = OUT / "Figure_structure_resolved_reaction_atlas"
    for ext in ("svg", "pdf", "png"):
        fig.savefig(base.with_suffix(f".{ext}"), dpi=600 if ext == "png" else None, bbox_inches="tight")
    fig.savefig(OUT / "Figure_structure_resolved_reaction_atlas_preview.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    with (OUT / "selected_frozen_reactions.tsv").open("w", encoding="utf-8", newline="") as fh:
        cols = ["selection_key", "Linked_Event_IDs", "Equivalent_Frozen_Event_IDs", "grade", "PMID", "Enzyme_Standard_Name", "Source_Organism", "Substrate_Name", "Product_Name", "Reaction_Type", "Substrate_SMILES", "Product_SMILES", "Original_Evidence_Quote", "Evidence_Locator", "Evidence_Page"]
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        for key, row in selected.items():
            writer.writerow({"selection_key": key, **{c: row.get(c, "") for c in cols if c != "selection_key"}})
    with (OUT / "FIGURE_METHODS.md").open("w", encoding="utf-8") as fh:
        fh.write("# Structure-resolved reaction atlas\n\n")
        fh.write("This figure is generated solely from the frozen 2,949-record master table and its frozen five-tier release table. It uses RDKit depictions of the exact frozen SMILES stored for 13 selected dual-structure Event records. Each arrow is a single frozen table record, and its CYP, source organism and PMID are printed in the figure. Shared chemical nodes are merged only within panels; panels are explicitly cross-species reaction atlases, not reconstructed organismal biosynthetic pathways. The figure does not report pathway coverage, ablation, or indispensability because no independent curated 109-pathway reference network/denominator is present in the frozen release.\n")
    print(f"Wrote {OUT}", flush=True)


if __name__ == "__main__":
    main()
