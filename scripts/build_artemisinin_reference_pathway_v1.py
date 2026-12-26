#!/usr/bin/env python3
"""Build an evidence-bounded, independent artemisinin reference pathway panel.

This is deliberately separate from the frozen PCYPCatDB V3 application layer.
It archives PubChem structure responses, records external reference edges, and
only overlays the two already-frozen CYP71AV1 Event identifiers.  It never
writes to the frozen master, V3 ledgers, or SQLite database.
"""
from __future__ import annotations

import csv
import hashlib
import json
import textwrap
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import urlopen

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/reference_biosynthetic_pathway_panel_v1_20261203/artemisinin_reference_pathway_v1"
RAW = OUT / "raw_pubchem"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
MASTER_SHA256 = "d147db1b1f4188b18b9ee57a5adc9a62765a25083ed7e7d6f27527b1b8f17236"

INK, GRAY, TEAL, AMBER, PURPLE = "#1E3442", "#75808A", "#008675", "#C87910", "#75628D"
BANDS = ["#EDF3F1", "#F5F3EF", "#EDF2F6"]
plt.rcParams.update({"font.family": "Arial", "svg.fonttype": "none", "pdf.fonttype": 42, "ps.fonttype": 42})

NODES = [
    ("N01", "Farnesyl diphosphate", "farnesyl pyrophosphate"),
    ("N02", "Amorpha-4,11-diene", "amorpha-4,11-diene"),
    ("N03", "Artemisinic alcohol", "artemisinic alcohol"),
    ("N04", "Artemisinic aldehyde", "artemisinic aldehyde"),
    ("N05", "(11R)-Dihydroartemisinic aldehyde", "dihydroartemisinic aldehyde"),
    ("N06", "Dihydroartemisinic acid", "dihydroartemisinic acid"),
    ("N07", "DHAA hydroperoxide*", "dihydroartemisinic acid hydroperoxide"),
    ("N08", "Artemisinin", "artemisinin"),
    ("N09", "Artemisinic acid", "artemisinic acid"),
    ("N10", "Arteannuin B", "arteannuin B"),
    ("N11", "(11R)-Dihydroartemisinic alcohol", "dihydroartemisinic alcohol"),
    ("N12", "Deoxyartemisinin", "deoxyartemisinin"),
]

SOURCES = {
    "S01": ("11032404", "10.1006/abbi.2000.1962", "Primary enzyme experiment", "Recombinant ADS converts farnesyl diphosphate predominantly to amorpha-4,11-diene."),
    "S02": ("16458889", "10.1007/s00425-005-0191-1", "Primary CYP experiment", "Heterologous CYP71AV1 oxidizes amorpha-4,11-diene, artemisinic alcohol and artemisinic aldehyde."),
    "S03": ("18495659", "10.1016/j.plaphy.2008.05.007", "Primary enzyme experiment", "DBR2 is the artemisinic aldehyde Delta11(13) reductase and supports flux to dihydroartemisinic intermediates."),
    "S04": ("42107802", "", "Primary route context", "ALDH1 has been reported to oxidize artemisinic and dihydroartemisinic aldehydes; exact source statement requires page-level recovery before a direct-edge claim."),
    "S05": ("20486073", "10.1016/j.plaphy.2010.03.008", "Primary enzyme experiment", "Red1 is a dihydroartemisinic aldehyde reductase competing with artemisinin biosynthesis."),
    "S06": ("21030913", "10.1039/c0np00078a", "Review / route context", "Describes a tertiary allylic hydroperoxide and nonenzymatic rearrangement as the late artemisinin route; not used as a direct enzyme claim."),
    "S07": ("34137611", "10.1021/acs.joc.1c00929", "Mechanistic experiment", "Reports nonenzymatic endoperoxide formation from dihydroartemisinic acid to artemisinin under experimental conditions."),
    "S08": ("29868094", "10.3389/fpls.2018.00984", "Phytochemical route context", "Reports parallel nonenzymatic conversions associated with artemisinic acid/arteannuin B and DHAA-derived products."),
}

EDGES = [
    ("E01", "N01", "N02", "ADS", "NON_CYP_ENZYME", "S01", "PRIMARY_DIRECT", "NO_V3_EVENT", "solid_gray", "Accepted enzymatic scaffold formation."),
    ("E02", "N02", "N03", "CYP71AV1", "CYP", "S02", "PRIMARY_DIRECT", "PCYP_EVT_23cdfd8a0285cb69", "solid_teal", "Frozen V3 mapping reproduced as annotation only."),
    ("E03", "N03", "N04", "CYP71AV1", "CYP", "S02", "PRIMARY_DIRECT", "PCYP_EVT_9cadbac66f8b52c8", "solid_teal", "ADH1 is not asserted as an alternate direct catalyst in this V1 edge."),
    ("E04", "N04", "N05", "DBR2", "NON_CYP_ENZYME", "S03", "PRIMARY_DIRECT", "NO_V3_EVENT", "solid_gray", "Accepted reductive branch to a dihydro intermediate."),
    ("E05", "N05", "N06", "ALDH1", "NON_CYP_ENZYME", "S04", "PRIMARY_ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "Reference route retained; source is deliberately below direct-edge confidence."),
    ("E06", "N06", "N07", "O2 / oxidation", "NONENZYMATIC", "S06;S07", "MECHANISTIC_CONTEXT", "NO_V3_EVENT", "solid_purple", "Hydroperoxide is a mechanistic/reference node; stereochemical detail remains limited."),
    ("E07", "N07", "N08", "Rearrangement / oxidation", "NONENZYMATIC", "S06;S07", "MECHANISTIC_CONTEXT", "NO_V3_EVENT", "solid_purple", "Net late-stage nonenzymatic chemistry; not a new Event."),
    ("E08", "N04", "N09", "CYP71AV1 / ALDH1", "CYP_OR_NONCYP", "S02;S04", "ROUTE_CONTEXT", "CYP_MAPPING_NOT_ESTABLISHED", "dashed_amber", "Reference branch shown; no frozen CYP Event is asserted."),
    ("E09", "N09", "N10", "Oxidative conversion", "NONENZYMATIC_NET", "S08", "ROUTE_CONTEXT", "NO_V3_EVENT", "dashed_purple", "Competitive net branch; mechanism is not drawn as resolved."),
    ("E10", "N05", "N11", "RED1", "NON_CYP_ENZYME", "S05", "PRIMARY_DIRECT", "NO_V3_EVENT", "solid_gray", "Competing reductive sink."),
    ("E11", "N07", "N12", "Proposed oxidative branch", "NONENZYMATIC_NET", "S08", "UNRESOLVED", "NO_V3_EVENT", "dashed_purple", "Kept as an explicit unresolved proposed branch, not an admitted route."),
]

POSITIONS = {
    "N01": (0.09, 0.76), "N02": (0.30, 0.76), "N03": (0.51, 0.76), "N04": (0.76, 0.76),
    "N05": (0.61, 0.48), "N06": (0.40, 0.48), "N07": (0.15, 0.48), "N09": (0.90, 0.48),
    "N08": (0.13, 0.19), "N12": (0.39, 0.19), "N11": (0.63, 0.19), "N10": (0.90, 0.19),
}

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader(); writer.writerows(rows)

def fetch_pubchem(node_id: str, display_name: str, query: str) -> dict[str, str]:
    """Archive the exact PUG response; fail visibly rather than substituting a structure."""
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + quote(query) + "/property/IsomericSMILES,InChIKey/JSON"
    target = RAW / f"{node_id}_{query.replace(' ', '_').replace(',', '')}.json"
    try:
        with urlopen(url, timeout=45) as r:
            content = r.read()
        target.write_bytes(content)
        data = json.loads(content)
        props = data["PropertyTable"]["Properties"]
        if len(props) != 1:
            raise ValueError(f"expected exactly one PubChem property record, got {len(props)}")
        p = props[0]
        return {"Structure_Status": "PUBCHEM_UNIQUE_QUERY", "PubChem_CID": str(p["CID"]), "Isomeric_SMILES": p["SMILES"], "InChIKey": p["InChIKey"], "Raw_File": str(target.relative_to(OUT)), "Raw_SHA256": sha256(target), "Query_URL": url}
    except (HTTPError, URLError, KeyError, ValueError, json.JSONDecodeError) as e:
        error = {"query": query, "url": url, "error": str(e), "retrieved_utc": datetime.now(timezone.utc).isoformat()}
        target.with_suffix(".error.json").write_text(json.dumps(error, indent=2), encoding="utf-8")
        return {"Structure_Status": "PUBCHEM_UNRESOLVED", "PubChem_CID": "", "Isomeric_SMILES": "", "InChIKey": "", "Raw_File": str(target.with_suffix('.error.json').relative_to(OUT)), "Raw_SHA256": sha256(target.with_suffix('.error.json')), "Query_URL": url}

def draw_molecule(smiles: str, stem: str):
    mol = Chem.MolFromSmiles(smiles)
    if not mol:
        raise ValueError(f"RDKit could not parse {stem}")
    rdDepictor.Compute2DCoords(mol)
    drawer = Draw.MolDraw2DSVG(520, 260)
    drawer.drawOptions().bondLineWidth = 1.35
    drawer.drawOptions().addStereoAnnotation = False
    drawer.DrawMolecule(mol); drawer.FinishDrawing()
    (OUT / "molecule_svgs" / f"{stem}.svg").write_text(drawer.GetDrawingText(), encoding="utf-8")
    return Draw.MolToImage(mol, size=(520, 260), kekulize=True)

def edge_arrow(fig, source, target, edge):
    sx, sy = POSITIONS[source]; tx, ty = POSITIONS[target]
    color = {"solid_teal": TEAL, "solid_gray": GRAY, "solid_purple": PURPLE, "dashed_amber": AMBER, "dashed_purple": PURPLE}[edge[8]]
    linestyle = "--" if edge[8].startswith("dashed") else "-"
    # Arrow starts/ends outside node cards; coordinate transform is figure-relative.
    dx, dy = tx - sx, ty - sy
    scale = max((dx * dx + dy * dy) ** .5, .001)
    start = (sx + .075 * dx / scale, sy + .07 * dy / scale)
    end = (tx - .075 * dx / scale, ty - .07 * dy / scale)
    arrow = FancyArrowPatch(start, end, transform=fig.transFigure, arrowstyle="-|>", mutation_scale=14, lw=1.8, color=color, linestyle=linestyle, zorder=2)
    fig.patches.append(arrow)
    mid = ((start[0] + end[0]) / 2, (start[1] + end[1]) / 2)
    fig.text(mid[0], mid[1] + .012, edge[3], ha="center", va="bottom", fontsize=7, color=color, weight="bold")
    fig.text(mid[0], mid[1] - .010, edge[0] + " · " + edge[6], ha="center", va="top", fontsize=5.8, color=color)

def make_figure(nodes: list[dict[str, str]]) -> None:
    lookup = {x["Node_ID"]: x for x in nodes}
    fig = plt.figure(figsize=(14.4, 9.4), facecolor="white")
    fig.text(.035, .965, "Artemisinin biosynthesis | Independent reference pathway", fontsize=24, weight="bold", color=INK, va="top")
    fig.text(.035, .925, "Artemisia annua  •  FPP to artemisinin  •  reference topology with evidence boundaries", fontsize=12, style="italic", color=INK, va="top")
    fig.text(.035, .895, "MVA / MEP → IPP + DMAPP → FPP (upstream context not expanded)", fontsize=10, color=GRAY, va="top")
    for y, title, face in [(0.65, "01  Scaffold formation & CYP oxidation", BANDS[0]), (0.36, "02  Branch selection & late precursor formation", BANDS[1]), (0.07, "03  Product and competing sinks", BANDS[2])]:
        fig.patches.append(FancyBboxPatch((.03, y), .94, .23, transform=fig.transFigure, boxstyle="round,pad=0.008,rounding_size=0.012", facecolor=face, edgecolor="none", zorder=0))
        fig.text(.045, y + .215, title, fontsize=10, weight="bold", color="#586B72", va="top")
    for edge in EDGES:
        edge_arrow(fig, edge[1], edge[2], edge)
    for node_id, x, y in [(k, *v) for k, v in POSITIONS.items()]:
        row = lookup[node_id]
        ax = fig.add_axes([x-.075, y-.063, .15, .115], zorder=3)
        ax.set_axis_off()
        if row["Isomeric_SMILES"]:
            ax.imshow(draw_molecule(row["Isomeric_SMILES"], node_id), aspect="auto")
        else:
            ax.add_patch(FancyBboxPatch((.05, .20), .90, .60, boxstyle="round,pad=.02", edgecolor=PURPLE, facecolor="white", linestyle="--"))
            ax.text(.5, .5, "structure\nunresolved", ha="center", va="center", fontsize=7, color=PURPLE)
        fig.text(x, y-.072, textwrap.fill(row["Node_Name"], 27), ha="center", va="top", fontsize=8.3, color=INK, weight="bold" if node_id == "N08" else "normal")
    # Compact, non-overclaiming legend.
    legend = [(TEAL, "-", "Frozen V3 CYP mapping (annotation only)"), (AMBER, "--", "Reference CYP branch; V3 mapping not established"), (GRAY, "-", "Non-CYP enzyme"), (PURPLE, "-", "Nonenzymatic / net chemistry"), (PURPLE, "--", "Unresolved proposed branch")]
    for i, (color, style, label) in enumerate(legend):
        row, col = divmod(i, 3)
        yy = .049 - row * .021
        xx = .04 + col*.31
        fig.add_artist(plt.Line2D([xx, xx+.028], [yy, yy], transform=fig.transFigure, color=color, lw=2, linestyle=style))
        fig.text(xx+.034, yy, label, fontsize=7.2, color=INK, va="center")
    fig.text(.035, .002, "* Hydroperoxide is retained as a mechanistic reference node; the PubChem record is an anionic form and newly formed stereochemistry is not fully specified.\nIndependent reference figure only: it neither changes V3 nor reports coverage or reaction-ablation values. See edge ledger for source tiers and limits.", fontsize=6.7, color=GRAY, va="bottom")
    for ext in ("svg", "pdf"):
        fig.savefig(OUT / f"Artemisinin_reference_pathway_V1.{ext}", bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / "Artemisinin_reference_pathway_V1.png", dpi=500, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / "Artemisinin_reference_pathway_V1_preview.png", dpi=160, bbox_inches="tight", facecolor="white")
    plt.close(fig)

def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True); RAW.mkdir(exist_ok=True); (OUT / "molecule_svgs").mkdir(exist_ok=True)
    actual = sha256(MASTER)
    if actual != MASTER_SHA256:
        raise RuntimeError(f"Frozen master SHA256 drift: {actual}")
    node_rows = []
    for node_id, name, query in NODES:
        result = fetch_pubchem(node_id, name, query)
        node_rows.append({"Node_ID": node_id, "Node_Name": name, "PubChem_Query": query, **result})
    write_tsv(OUT / "ARTEMISININ_REFERENCE_NODE_LEDGER.tsv", node_rows)
    node_lookup = {r["Node_ID"]: r for r in node_rows}
    edge_rows = []
    for e in EDGES:
        edge_rows.append({"Reference_Edge_ID":e[0], "Substrate_Node_ID":e[1], "Substrate":node_lookup[e[1]]["Node_Name"], "Product_Node_ID":e[2], "Product":node_lookup[e[2]]["Node_Name"], "Catalyst_or_Process":e[3], "Catalyst_Class":e[4], "Source_IDs":e[5], "Evidence_Boundary":e[6], "V3_Mapping_Annotation":e[7], "Visual_Semantics":e[8], "Limitation":e[9], "Reference_Species":"Artemisia annua"})
    write_tsv(OUT / "ARTEMISININ_REFERENCE_EDGE_LEDGER.tsv", edge_rows)
    source_rows = [{"Source_ID":k, "PMID":v[0], "DOI":v[1], "Evidence_Type":v[2], "Evidence_Summary":v[3], "PubMed_URL":f"https://pubmed.ncbi.nlm.nih.gov/{v[0]}/"} for k,v in SOURCES.items()]
    write_tsv(OUT / "ARTEMISININ_REFERENCE_SOURCE_LEDGER.tsv", source_rows)
    limitations = [
        {"Item":"E05", "Status":"ROUTE_CONTEXT", "Limitation":"ALDH1 edge retained in topology but source tier is below direct-edge evidence pending page-level primary-source recovery."},
        {"Item":"E06/E07", "Status":"MECHANISTIC_REFERENCE", "Limitation":"Late DHAA oxidation/rearrangement is shown as nonenzymatic/net chemistry, not a discrete enzyme Event."},
        {"Item":"E08", "Status":"CYP_MAPPING_NOT_ESTABLISHED", "Limitation":"Reference CYP/non-CYP branch has no asserted frozen PCYPCatDB Event mapping."},
        {"Item":"E09", "Status":"NET_BRANCH", "Limitation":"Arteannuin B branch is a nonenzymatic/net reference conversion; detailed mechanism is not claimed."},
        {"Item":"E11", "Status":"UNRESOLVED", "Limitation":"Deoxyartemisinin branch is intentionally dashed and not accepted as an admitted route in this panel."},
        {"Item":"All", "Status":"SCOPE", "Limitation":"Independent reference layer; not a V3 result, not a coverage denominator, and not an ablation network."},
    ]
    write_tsv(OUT / "ARTEMISININ_REFERENCE_LIMITATIONS.tsv", limitations)
    make_figure(node_rows)
    manifest_files = sorted(p for p in OUT.rglob("*") if p.is_file() and p.name != "MANIFEST.tsv")
    (OUT / "MANIFEST.tsv").write_text("path\tsha256\n" + "".join(f"{p.relative_to(OUT)}\t{sha256(p)}\n" for p in manifest_files), encoding="utf-8")
    report = f"""# Artemisinin Reference Pathway V1\n\nThis independent reference panel is separate from the frozen PCYPCatDB V3 application layer. It uses PubChem PUG responses archived in `raw_pubchem/` for the chemical nodes and records external literature context in a source ledger.\n\n## Scope\n\n- Species: *Artemisia annua*\n- Boundary: farnesyl diphosphate to artemisinin, with documented competitive branches.\n- Frozen-master SHA256 checked (read-only): `{actual}`.\n- V3 overlay: E02 = `PCYP_EVT_23cdfd8a0285cb69`; E03 = `PCYP_EVT_9cadbac66f8b52c8`. They are annotations only.\n\n## Evidence boundary\n\nThe figure distinguishes direct enzyme studies, route-context evidence, nonenzymatic/net chemistry, and explicit unresolved branches. It does not convert a reference edge into a PCYPCatDB Event and it does not compute coverage or ablation. In particular, E05, E08, E09, and E11 retain the qualifications listed in `ARTEMISININ_REFERENCE_LIMITATIONS.tsv`.\n\n## Reproduction\n\n```bash\n/opt/anaconda3/bin/python3 scripts/build_artemisinin_reference_pathway_v1.py\n```\n\nThe builder downloads public PubChem PUG property responses when network access is available, redraws structures with RDKit, and regenerates this directory.\n"""
    (OUT / "README.md").write_text(report, encoding="utf-8")
    print(f"Created {OUT}")

if __name__ == "__main__":
    main()
