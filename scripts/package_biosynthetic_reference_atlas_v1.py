#!/usr/bin/env python3
"""Package the current independent reference biosynthesis data without touching V3.

The atlas preview is a visual index made from the existing pathway figures.  It
is not a new pathway reconstruction and never substitutes decorative or
invented Event IDs for the source ledgers.
"""
from __future__ import annotations

import csv
import hashlib
import shutil
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "outputs/reference_biosynthetic_pathway_panel_v1_20261203"
OUT = ROOT / "deliverables/PCYPCatDB_BIOSYNTHETIC_REFERENCE_ATLAS_V1_20261206"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
MASTER_SHA = "d147db1b1f4188b18b9ee57a5adc9a62765a25083ed7e7d6f27527b1b8f17236"

ROUTES = [
    ("01_Artemisinin", "artemisinin_reference_pathway_v1", "Artemisinin", "Sesquiterpene lactone", 12, 11, 2),
    ("02_Glycyrrhizin", "glycyrrhizin_reference_pathway_v1", "Glycyrrhizin", "Triterpene saponin", 6, 5, 2),
    ("03_Sesamin", "sesamin_reference_pathway_v1", "Sesamin", "Lignan", 4, 3, 2),
    ("04_Glucobrassicin", "glucobrassicin_reference_pathway_v1", "Glucobrassicin", "Indole glucosinolate", 7, 6, 2),
    ("05_Natural_Berberine", "natural_berberine_reference_pathway_v1", "Natural berberine", "Benzylisoquinoline alkaloid", 12, 12, 0),
    ("06_MIA_Vindoline", "mia_vindoline_reference_pathway_v1", "MIA / Vindoline", "Monoterpene indole alkaloid", 8, 7, 1),
]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def route_image(source_dir: Path) -> Path:
    candidates = sorted(source_dir.glob("*preview.png")) + sorted(source_dir.glob("PATHWAY.png")) + sorted(source_dir.glob("*.png"))
    if not candidates:
        raise FileNotFoundError(source_dir)
    return candidates[0]


def make_atlas(atlas_dir: Path) -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
    fig = plt.figure(figsize=(26, 20), facecolor="#fbfcfa")
    grid = fig.add_gridspec(3, 2, left=.018, right=.982, bottom=.07, top=.91, hspace=.095, wspace=.03)
    fig.text(.03, .972, "Representative plant biosynthetic pathways and PCYPCatDB-linked CYP steps", fontsize=27, weight="bold", color="#15382f", va="top")
    fig.text(.03, .944, "Six evidence-bounded reference pathways. Frozen PCYPCatDB Event IDs, where present, are retained only as read-only annotations.", fontsize=13.2, color="#50635c", va="top")
    for idx, (package_name, dirname, title, chem_class, nodes, edges, overlay) in enumerate(ROUTES):
        ax = fig.add_subplot(grid[idx // 2, idx % 2])
        image = mpimg.imread(route_image(SOURCE / dirname))
        ax.imshow(image)
        ax.set_xticks([]); ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_color("#4f7664"); spine.set_linewidth(1.1)
        ax.add_patch(Rectangle((0, .922), 1, .078, transform=ax.transAxes, facecolor="#eef5ef", edgecolor="none", zorder=3, alpha=.95))
        ax.text(.018, .972, f"{idx+1}. {title}", transform=ax.transAxes, fontsize=13.2, weight="bold", color="#15382f", va="top", zorder=4)
        ax.text(.018, .942, f"{chem_class}  |  {nodes} reference nodes · {edges} reference edges · {overlay} frozen Event annotations", transform=ax.transAxes, fontsize=8.2, color="#395247", va="top", zorder=4)
    fig.text(.03, .024, "Green in source panels denotes a pre-existing frozen Event annotation; amber denotes a literature-supported CYP/enzymatic step without a closed frozen mapping; gray denotes non-CYP route context; purple denotes an explicit unresolved placeholder. This atlas is an independent reference layer, not a database-coverage analysis.", fontsize=9.5, color="#50635c", va="bottom", wrap=True)
    fig.savefig(atlas_dir / "BIOSYNTHETIC_REFERENCE_ATLAS_V1.svg", bbox_inches="tight")
    fig.savefig(atlas_dir / "BIOSYNTHETIC_REFERENCE_ATLAS_V1.pdf", bbox_inches="tight")
    fig.savefig(atlas_dir / "BIOSYNTHETIC_REFERENCE_ATLAS_V1.png", bbox_inches="tight", dpi=450)
    plt.close(fig)


def ignored(_directory: str, names: list[str]) -> set[str]:
    return {n for n in names if n in {".DS_Store", "__pycache__"} or n.endswith(".pyc")}


def main() -> None:
    if OUT.exists():
        raise FileExistsError(f"Refusing to overwrite existing package: {OUT}")
    actual = sha256(MASTER)
    if actual != MASTER_SHA:
        raise RuntimeError(f"Frozen master SHA mismatch: {actual}")
    pathways_dir = OUT / "01_REFERENCE_PATHWAYS"
    integration_dir = OUT / "02_CROSS_PATHWAY_INTEGRATION"
    atlas_dir = OUT / "03_SUMMARY_ATLAS"
    scripts_dir = OUT / "04_REPRODUCIBLE_SCRIPTS"
    docs_dir = OUT / "05_SCOPE_AND_PROVENANCE"
    for d in [pathways_dir, integration_dir, atlas_dir, scripts_dir, docs_dir]:
        d.mkdir(parents=True, exist_ok=True)
    for package_name, dirname, *_ in ROUTES:
        shutil.copytree(SOURCE / dirname, pathways_dir / package_name, ignore=ignored)
    shutil.copytree(SOURCE / "cross_pathway_integration_v1", integration_dir / "CROSS_PATHWAY_INTEGRATION_V1", ignore=ignored)
    for name in [
        "build_artemisinin_reference_pathway_v1.py", "build_glycyrrhizin_reference_pathway_v1.py",
        "build_sesamin_reference_pathway_v1.py", "build_glucobrassicin_reference_pathway_v1.py",
        "build_berberine_vindoline_reference_pathways_v1.py", "build_cross_pathway_integration_v1.py",
        "package_biosynthetic_reference_atlas_v1.py",
    ]:
        shutil.copy2(ROOT / "scripts" / name, scripts_dir / name)
    make_atlas(atlas_dir)
    with (atlas_dir / "ATLAS_SUMMARY.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["Pathway", "Natural_Product_Class", "Reference_Nodes", "Reference_Edges", "Frozen_Event_Annotations", "Independent_Panel_Status"])
        for _, _, title, chem_class, nodes, edges, overlay in ROUTES:
            w.writerow([title, chem_class, nodes, edges, overlay, "PARTIAL / evidence-bounded"])
    (atlas_dir / "ATLAS_CAPTION.md").write_text("""# Atlas caption\n\n**Figure X. Six evidence-bounded plant reference biosynthetic pathways with a read-only PCYPCatDB Event overlay.** Each panel reproduces its independently archived pathway figure, including chemical structures, source-linked reference edges and explicit unresolved intermediates where applicable. Green edges/labels in the source panels denote pre-existing frozen Event annotations. The atlas neither creates database Events nor treats mapped reference edges as a common coverage denominator.\n""", encoding="utf-8")
    (docs_dir / "FROZEN_MASTER_POINTER.md").write_text(f"""# Frozen PCYPCatDB boundary\n\nThis delivery is independent from PCYPCatDB V3. The master table was not copied, edited or used as a new source of pathway edges. It was checked read-only at:\n\n`{MASTER.relative_to(ROOT)}`\n\nSHA256: `{actual}`\n\nFrozen Event IDs in the copied pathway ledgers are annotations only. They do not assert pathway completeness, database coverage, Event admission or evidence-grade changes.\n""", encoding="utf-8")
    (docs_dir / "SCOPE_AND_LIMITS.md").write_text("""# Scope and limits\n\n## Included\n\n- Six independent plant reference-pathway V1 deliveries, including RDKit structures, raw PubChem responses when present, reaction-edge ledgers, source ledgers, Event-mapping ledgers and pathway-specific limitations.\n- One cross-pathway integration layer with a CYP-position ledger, evidence-boundary summary and a read-only Event overlay.\n- Reproducible local builders.\n\n## Excluded by design\n\n- PCYPCatDB V3 master, SQLite databases, Event/Claim changes, coverage estimates and reaction-ablation results.\n- Microbial pathway analysis.\n\nA reference edge without a frozen Event annotation is not proof that no corresponding PCYPCatDB Event exists. An unresolved placeholder remains unresolved in this package.\n""", encoding="utf-8")
    (OUT / "README.md").write_text("""# PCYPCatDB Biosynthetic Reference Atlas V1\n\nThis folder is the consolidated, portable delivery of the current **independent reference biosynthetic pathway layer**. It contains the six completed plant reference pathways, their chemical/edge/source/mapping ledgers, the cross-pathway integration results and the reproducible builders.\n\n## Navigation\n\n1. `01_REFERENCE_PATHWAYS/` — one self-contained folder per pathway, including figures, nodes, edges, sources, mapping and limitations.\n2. `02_CROSS_PATHWAY_INTEGRATION/` — 49 reference nodes, 44 reference edges and a 13-edge CYP-position analysis.\n3. `03_SUMMARY_ATLAS/` — one six-panel visual index created from the actual pathway panels; `ATLAS_SUMMARY.tsv` is the accompanying numerical index.\n4. `04_REPRODUCIBLE_SCRIPTS/` — source builders.\n5. `05_SCOPE_AND_PROVENANCE/` — frozen-data boundary and interpretation limits.\n\n## Important boundary\n\nThis is not a PCYPCatDB database release and is not a coverage study. Frozen Event IDs are read-only annotations. See `05_SCOPE_AND_PROVENANCE/` before interpreting the figures.\n""", encoding="utf-8")
    contents = []
    for p in sorted(OUT.rglob("*")):
        if p.is_file() and p.name not in {"MANIFEST.tsv", "SHA256SUMS"}:
            contents.append((str(p.relative_to(OUT)), sha256(p), p.stat().st_size))
    with (OUT / "MANIFEST.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["relative_path", "sha256", "bytes"])
        w.writerows(contents)
    (OUT / "SHA256SUMS").write_text("".join(f"{digest}  {path}\n" for path, digest, _ in contents), encoding="utf-8")
    print(f"Created {OUT} with {len(contents)} files; master={actual}")


if __name__ == "__main__":
    main()
