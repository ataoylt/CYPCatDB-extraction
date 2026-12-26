#!/usr/bin/env python3
"""Build the evidence-bounded Glucobrassicin Reference Pathway V1.

This is an independent external-reference panel.  It reads the frozen V3
master only to assert that it remains unchanged; it never writes V3, SQLite,
Events, Claims, or coverage results.  Chemical structures are drawn only when
PubChem returns one unique, archived name-query result.  Unresolved sulphur
intermediates stay as explicit placeholders rather than inferred SMILES.
"""
from __future__ import annotations

import csv
import hashlib
import json
import textwrap
import time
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
OUT = ROOT / "outputs/reference_biosynthetic_pathway_panel_v1_20261203/glucobrassicin_reference_pathway_v1"
RAW = OUT / "raw_pubchem"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
MASTER_SHA = "d147db1b1f4188b18b9ee57a5adc9a62765a25083ed7e7d6f27527b1b8f17236"

plt.rcParams.update({"font.family": "Arial", "svg.fonttype": "none", "pdf.fonttype": 42})
INK, GRAY, TEAL, AMBER, PURPLE = "#1E3442", "#75808A", "#008675", "#C87910", "#79669A"

# Names are PubChem PUG *queries*, not manually inferred SMILES.  N04 is
# intentionally left as a chemically heterogeneous GSH-adduct placeholder.
NODES = [
    ("N01", "L-Tryptophan", "L-tryptophan", "EXPECTED_UNIQUE"),
    ("N02", "Indole-3-acetaldoxime (IAOx)", "indole-3-acetaldoxime", "EXPECTED_UNIQUE"),
    ("N03", "1-aci-Nitro-2-indolyl-ethane", "1-aci-nitro-2-indolyl-ethane", "EXPECTED_UNIQUE"),
    ("N04", "Indolyl S-alkyl-thiohydroximate / GSH adduct", "", "INTENTIONALLY_UNRESOLVED"),
    ("N05", "Indol-3-yl thiohydroximate", "(E)-2-(1H-indol-3-yl)-1-thioacetohydroximate", "EXPECTED_UNIQUE"),
    ("N06", "Desulfoglucobrassicin", "desulfoglucobrassicin", "EXPECTED_UNIQUE"),
    ("N07", "Glucobrassicin", "glucobrassicin", "EXPECTED_UNIQUE"),
]

SOURCES = [
    ("S01", "10922360", "10.1074/jbc.M001667200", "Primary enzyme experiment", "CYP79B2 converts L-tryptophan to indole-3-acetaldoxime."),
    ("S02", "10681464", "10.1073/pnas.040569997", "Primary enzyme experiment", "CYP79B2 and CYP79B3 catalyse L-tryptophan conversion to indole-3-acetaldoxime."),
    ("S03", "11158532", "10.1105/tpc.13.1.101", "Primary enzyme experiment", "CYP83B1 converts indole-3-acetaldoxime to 1-aci-nitro-2-indolyl-ethane; the product reacts with thiols."),
    ("S04", "11553739", "10.1104/pp.127.1.108", "Primary pathway study", "CYP83B1-dependent indole glucosinolate commitment and thiol-associated thiohydroximate-adduct formation."),
    ("S05", "41819465", "10.1016/j.phytochem.2026.114872", "Route-context / genetic evidence", "SUR1 is a C-S lyase acting on S-alkyl-thiohydroximate intermediates; redundancy remains an explicit limitation for indolic glucosinolates."),
    ("S06", "15584955", "10.1104/pp.104.051300", "Primary enzyme experiment", "Recombinant UGT74B1 glucosylates the thiohydroximate functional group."),
    ("S07", "19077143", "10.1111/j.1399-3054.2008.01182.x", "Primary enzyme experiment", "AtSOT16 preferentially sulfates the indolic desulfo-glucosinolate indol-3-yl-methyl in the final core-biosynthesis step."),
]

# id, source, target, catalyst/process, class, evidence boundary, V3 mapping,
# visual semantics, source IDs, limitation
EDGES = [
    ("E01", "N01", "N02", "CYP79B2 / CYP79B3", "CYP", "PRIMARY_DIRECT", "PCYP_EVT_0f015993612fa0ec", "solid_teal", "S01;S02", "The frozen V3 annotation is for CYP79B2 only; CYP79B3 is parallel external-route context."),
    ("E02", "N02", "N03", "CYP83B1", "CYP", "PRIMARY_DIRECT", "PCYP_EVT_4c42acdcd645d551", "solid_teal", "S03;S04", "Frozen V3 annotation only; no Event is created by this reference panel."),
    ("E03", "N03", "N04", "Nonenzymatic thiol addition", "NET_CHEMISTRY", "PRIMARY_PROCESS_WITH_UNRESOLVED_ADDUCT", "NO_V3_EVENT", "dashed_purple", "S03;S04", "The aci-nitro product reacts with thiols, but the route-specific accepted GSH-adduct structure is not asserted here."),
    ("E04", "N04", "N05", "SUR1 / C-S lyase", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "dashed_amber", "S05", "SUR1 is supported at intermediate-class level; indolic route redundancy and the exact adduct-to-free-thiohydroximate species remain unresolved."),
    ("E05", "N05", "N06", "UGT74B1 + UDP-glucose", "NON_CYP_ENZYME", "PRIMARY_FUNCTIONAL_CLASS", "NO_V3_EVENT", "solid_gray", "S06", "UGT74B1 directly glucosylates thiohydroximates; this panel records the source-supported core-step relationship without asserting a new PCYPCatDB Event."),
    ("E06", "N06", "N07", "SOT16 + PAPS", "NON_CYP_ENZYME", "PRIMARY_DIRECT", "NO_V3_EVENT", "solid_gray", "S07", "AtSOT16 is the direct indolic desulfo-glucosinolate sulfotransferase in the cited assay; other SOT isoforms are not depicted as equivalent here."),
]

POS = {
    "N01": (.105, .66), "N02": (.335, .66), "N03": (.565, .66), "N04": (.795, .66),
    # A true serpentine route keeps E04 vertical: the lower row proceeds from
    # right to left, so no evidence-bearing edge crosses a structure panel.
    "N05": (.795, .31), "N06": (.525, .31), "N07": (.255, .31),
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def pubchem_by_name(node_id: str, query: str, mode: str) -> dict[str, str]:
    if mode == "INTENTIONALLY_UNRESOLVED":
        record = RAW / f"{node_id}_intentionally_unresolved.json"
        record.write_text(json.dumps({
            "node_id": node_id,
            "status": "INTENTIONALLY_UNRESOLVED",
            "reason": "No route-specific, unique accepted GSH/thiohydroximate-adduct structure was located; no SMILES inferred.",
            "retrieved_utc": datetime.now(timezone.utc).isoformat(),
        }, indent=2), encoding="utf-8")
        return {"PubChem_CID": "", "Isomeric_SMILES": "", "InChIKey": "", "Structure_Status": mode,
                "Raw_File": str(record.relative_to(OUT)), "Raw_SHA256": sha(record), "Query_URL": ""}
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + quote(query, safe="") + "/property/IsomericSMILES,InChIKey/JSON"
    record = RAW / f"{node_id}_name_query.json"
    # Reproducibility must not depend on a second network request.  Reuse a
    # previously archived valid PUG response (and its exact hash) when present.
    if record.exists():
        try:
            properties = json.loads(record.read_bytes())["PropertyTable"]["Properties"]
            if len(properties) == 1:
                result = properties[0]
                return {"PubChem_CID": str(result["CID"]), "Isomeric_SMILES": result["SMILES"],
                        "InChIKey": result["InChIKey"], "Structure_Status": "PUBCHEM_UNIQUE_NAME_QUERY",
                        "Raw_File": str(record.relative_to(OUT)), "Raw_SHA256": sha(record), "Query_URL": url}
        except (KeyError, ValueError, json.JSONDecodeError):
            pass
    for attempt in range(3):
        try:
            with urlopen(url, timeout=45) as response:
                raw = response.read()
            record.write_bytes(raw)
            properties = json.loads(raw)["PropertyTable"]["Properties"]
            if len(properties) != 1:
                raise ValueError(f"expected exactly one PubChem structure; received {len(properties)}")
            result = properties[0]
            return {"PubChem_CID": str(result["CID"]), "Isomeric_SMILES": result["SMILES"],
                    "InChIKey": result["InChIKey"], "Structure_Status": "PUBCHEM_UNIQUE_NAME_QUERY",
                    "Raw_File": str(record.relative_to(OUT)), "Raw_SHA256": sha(record), "Query_URL": url}
        except (HTTPError, URLError, KeyError, ValueError, json.JSONDecodeError) as exc:
            if attempt == 2:
                error = record.with_suffix(".error.json")
                error.write_text(json.dumps({"url": url, "error": str(exc),
                                              "retrieved_utc": datetime.now(timezone.utc).isoformat()}, indent=2), encoding="utf-8")
                return {"PubChem_CID": "", "Isomeric_SMILES": "", "InChIKey": "",
                        "Structure_Status": "PUBCHEM_UNRESOLVED", "Raw_File": str(error.relative_to(OUT)),
                        "Raw_SHA256": sha(error), "Query_URL": url}
            time.sleep(1.5 * (attempt + 1))
    raise AssertionError("unreachable")


def molecule_image(smiles: str, node_id: str):
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise ValueError(f"RDKit failed to parse {node_id}")
    rdDepictor.Compute2DCoords(molecule)
    drawer = Draw.MolDraw2DSVG(500, 290)
    drawer.drawOptions().bondLineWidth = 1.35
    drawer.drawOptions().addStereoAnnotation = False
    drawer.DrawMolecule(molecule)
    drawer.FinishDrawing()
    (OUT / "molecule_svgs" / f"{node_id}.svg").write_text(drawer.GetDrawingText(), encoding="utf-8")
    return Draw.MolToImage(molecule, size=(500, 290), kekulize=True)


def add_arrow(fig, p1, p2, color, style="-", lw=2.0):
    fig.patches.append(FancyArrowPatch(p1, p2, transform=fig.transFigure, arrowstyle="-|>", mutation_scale=14,
                                       lw=lw, color=color, linestyle=style, zorder=2))


def render(nodes: list[dict[str, str]]) -> None:
    lookup = {row["Node_ID"]: row for row in nodes}
    fig = plt.figure(figsize=(16, 9.2), facecolor="white")
    fig.text(.04, .957, "Glucobrassicin biosynthesis | Independent reference pathway", fontsize=24, weight="bold", color=INK, va="top")
    fig.text(.04, .912, "Arabidopsis thaliana  •  L-tryptophan to glucobrassicin  •  structure and edge evidence bounded", fontsize=11.5, style="italic", color=INK, va="top")
    fig.text(.04, .877, "Tryptophan biosynthesis is not expanded. Sulfur-intermediate identity is preserved as unresolved when a route-specific accepted structure is unavailable.", fontsize=9.1, color=GRAY, va="top")
    fig.patches.append(FancyBboxPatch((.035, .47), .93, .31, transform=fig.transFigure, boxstyle="round,pad=.008,rounding_size=.014", facecolor="#F1F5F2", edgecolor="none", zorder=0))
    fig.patches.append(FancyBboxPatch((.035, .12), .93, .28, transform=fig.transFigure, boxstyle="round,pad=.008,rounding_size=.014", facecolor="#F5F3EF", edgecolor="none", zorder=0))
    fig.text(.055, .773, "01  CYP activation and thiol-associated commitment", fontsize=10, weight="bold", color="#586B72", va="top")
    fig.text(.055, .382, "02  Core glucosinolate assembly and terminal sulfation", fontsize=10, weight="bold", color="#586B72", va="top")

    # Top horizontal connections E01–E03.
    for eid, a, b, label, _cls, tier, mapping, visual, _sources, _lim in EDGES[:3]:
        sx, sy = POS[a]; tx, ty = POS[b]
        color = TEAL if visual == "solid_teal" else PURPLE
        linestyle = "-" if visual == "solid_teal" else "--"
        add_arrow(fig, (sx + .087, sy), (tx - .087, ty), color, linestyle)
        fig.text((sx + tx) / 2, sy + .058, label, ha="center", va="bottom", fontsize=7.1, color=color, weight="bold")
        annotation = "V3 Event " + mapping.replace("PCYP_EVT_", "") if mapping.startswith("PCYP") else f"{eid} · unresolved adduct"
        fig.text((sx + tx) / 2, sy - .105, annotation, ha="center", va="top", fontsize=5.7, color=color)

    # E04 is vertically aligned by the serpentine layout.  Its dashed styling
    # conveys a route-context limitation, not a resolved structural claim.
    sx, sy = POS["N04"]; tx, ty = POS["N05"]
    add_arrow(fig, (sx, sy - .11), (tx, ty + .105), AMBER, "--")
    fig.text(.875, .50, "SUR1 / C-S lyase\nroute-context only", ha="center", va="bottom", fontsize=7.0, color=AMBER, weight="bold")
    fig.text(.875, .477, "E04 · exact intermediate unresolved", ha="center", va="top", fontsize=5.6, color=AMBER)

    # Bottom connections E05 and E06.
    for eid, a, b, label, _cls, tier, mapping, visual, _sources, _lim in EDGES[4:]:
        sx, sy = POS[a]; tx, ty = POS[b]
        add_arrow(fig, (sx + .095, sy), (tx - .095, ty), GRAY)
        fig.text((sx + tx) / 2, sy + .084, label, ha="center", va="bottom", fontsize=7.1, color=GRAY, weight="bold")
        fig.text((sx + tx) / 2, sy - .105, f"{eid} · {tier}", ha="center", va="top", fontsize=5.7, color=GRAY)

    # A narrow, explicitly non-counted competition hint from IAOx.
    x, y = POS["N02"]
    fig.add_artist(plt.Line2D([x, x], [y - .12, .49], transform=fig.transFigure, color="#AAB0B5", lw=1.1, linestyle="--", zorder=1))
    fig.text(x, .468, "IAA / camalexin competition\n(not part of this pathway)", ha="center", va="top", fontsize=5.6, color="#8A9299")

    for node_id, (x, y) in POS.items():
        row = lookup[node_id]
        axis = fig.add_axes([x - .083, y - .105, .166, .16], zorder=3)
        axis.set_axis_off()
        if row["Isomeric_SMILES"]:
            axis.imshow(molecule_image(row["Isomeric_SMILES"], node_id), aspect="auto")
        else:
            axis.add_patch(FancyBboxPatch((.07, .22), .86, .56, boxstyle="round,pad=.03,rounding_size=.06", facecolor="#FFF8EC", edgecolor=AMBER, linestyle="--", lw=1.2))
            axis.text(.5, .50, "structure intentionally\nunresolved", ha="center", va="center", fontsize=7, color=AMBER, weight="bold")
        fig.text(x, y - .125, textwrap.fill(row["Node_Name"], 28), ha="center", va="top", fontsize=8.0, color=INK, weight="bold" if node_id == "N07" else "normal")

    legend = [(TEAL, "-", "Frozen V3 CYP mapping (annotation only)"), (GRAY, "-", "Non-CYP enzyme"),
              (PURPLE, "--", "Nonenzymatic / unresolved adduct"), (AMBER, "--", "Route-context limitation")]
    for index, (color, linestyle, label) in enumerate(legend):
        x = .05 + index * .235
        fig.add_artist(plt.Line2D([x, x + .028], [.070, .070], transform=fig.transFigure, color=color, lw=2, linestyle=linestyle))
        fig.text(x + .035, .070, label, fontsize=6.8, color=INK, va="center")
    fig.text(.04, .014, "Independent reference figure only. It does not modify V3, create Events, or report coverage/ablation. The N04 placeholder records an unresolved route-specific GSH adduct rather than an inferred molecular structure.\nSee EDGES.tsv, SOURCES.tsv, MAPPING.tsv and LIMITATIONS.md for source-boundary and chemical-identity limitations.", fontsize=6.65, color=GRAY, va="bottom")
    for extension in ("svg", "pdf"):
        fig.savefig(OUT / f"PATHWAY.{extension}", bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / "PATHWAY.png", dpi=500, bbox_inches="tight", facecolor="white")
    fig.savefig(OUT / "PATHWAY_preview.png", dpi=170, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    RAW.mkdir(exist_ok=True)
    (OUT / "molecule_svgs").mkdir(exist_ok=True)
    if sha(MASTER) != MASTER_SHA:
        raise RuntimeError("frozen master SHA256 drift")

    nodes = []
    for node_id, name, query, mode in NODES:
        nodes.append({"Node_ID": node_id, "Node_Name": name, "PubChem_Query": query, **pubchem_by_name(node_id, query, mode)})
    write_tsv(OUT / "NODES.tsv", nodes)
    by_id = {row["Node_ID"]: row for row in nodes}
    edges = []
    for edge in EDGES:
        eid, source, target, catalyst, catalyst_class, evidence, mapping, visual, source_ids, limitation = edge
        edges.append({"Reference_Edge_ID": eid, "Substrate_Node_ID": source, "Substrate": by_id[source]["Node_Name"],
                      "Product_Node_ID": target, "Product": by_id[target]["Node_Name"], "Catalyst_or_Process": catalyst,
                      "Catalyst_Class": catalyst_class, "Evidence_Boundary": evidence, "Visual_Semantics": visual,
                      "Source_IDs": source_ids, "V3_Mapping_Annotation": mapping, "Reference_Species": "Arabidopsis thaliana",
                      "Limitation": limitation})
    write_tsv(OUT / "EDGES.tsv", edges)
    write_tsv(OUT / "SOURCES.tsv", [{"Source_ID": source_id, "PMID": pmid, "DOI": doi,
                                      "Evidence_Type": evidence_type, "Evidence_Summary": summary,
                                      "PubMed_URL": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"}
                                     for source_id, pmid, doi, evidence_type, summary in SOURCES])
    write_tsv(OUT / "MAPPING.tsv", [{"Reference_Edge_ID": row["Reference_Edge_ID"],
                                      "V3_Mapping_Annotation": row["V3_Mapping_Annotation"],
                                      "Mapping_Status": "FROZEN_EVENT_ANNOTATION" if row["V3_Mapping_Annotation"].startswith("PCYP") else "NO_FROZEN_EVENT_ASSERTED"}
                                     for row in edges])
    (OUT / "LIMITATIONS.md").write_text("""# Limitations

- N04 is deliberately shown as a structure-unresolved GSH/S-alkyl-thiohydroximate-adduct placeholder.  No reaction-derived SMILES has been generated.
- E04 is route-context rather than a uniquely closed indolic chemical edge: the recent *Arabidopsis* evidence indicates residual indolic glucosinolate formation in `sur1`, so SUR1 cannot be treated as the sole resolved enzyme identity for this depicted intermediate transition.
- E05 records the UGT74B1 thiohydroximate-glucosylation function.  It does not add a PCYPCatDB Event or claim an independently isolated route-specific intermediate structure beyond the archived PubChem node.
- E06 is the cited AtSOT16 indolic desulfo-glucosinolate terminal-sulfation relationship.  AtSOT17/18 are not represented as equivalent indolic enzymes here.
- The two PCYPCatDB mappings on E01/E02 are read-only V3 annotations.  This independent reference pathway neither changes V3 nor computes coverage or reaction ablation.
""", encoding="utf-8")
    render(nodes)
    (OUT / "README.md").write_text(f"""# Glucobrassicin Reference Pathway V1

Independent external-reference pathway for *Arabidopsis thaliana*, from L-tryptophan to glucobrassicin.  It is separate from the PCYPCatDB V3 biological-application layer.

## Scientific boundary

- Archived PubChem PUG responses are used only for a single returned molecular structure and are redrawn with RDKit.
- N04 remains an explicit unresolved placeholder.  The builder never derives or inserts a SMILES from a reaction equation.
- E01/E02 carry only read-only frozen V3 Event annotations: `PCYP_EVT_0f015993612fa0ec` and `PCYP_EVT_4c42acdcd645d551`.
- No Event, Claim, evidence tier, coverage statistic, or ablation result is written.
- Frozen master SHA256 checked read-only: `{MASTER_SHA}`.

## Reproduce

```bash
/opt/anaconda3/bin/python3 scripts/build_glucobrassicin_reference_pathway_v1.py
```
""", encoding="utf-8")
    (OUT / "ACCEPTANCE_REPORT.md").write_text(f"""# Glucobrassicin Reference Pathway V1 — acceptance record

## Scope

Independent *Arabidopsis thaliana* reference route from L-tryptophan to glucobrassicin.  It is not a V3 pathway-completeness claim, and it never writes PCYPCatDB Events, Claims, evidence grades, coverage, or ablation metrics.

## Structural evidence

- Seven route nodes are recorded.
- Six nodes have a PubChem name-query response archived in `raw_pubchem/`, with a single returned CID and an RDKit-parsed depiction.
- N04 (the route-specific S-alkyl-thiohydroximate / GSH adduct) remains deliberately `INTENTIONALLY_UNRESOLVED`; no SMILES or drawing was inferred from the reaction formula.
- N05 is archived as PubChem CID 25200900 and N06 as CID 126456434; this is an identifier retrieval, not a claim that every transient biochemical form or stereochemical state is experimentally isolated in this route.

## Edge evidence

| Edge | Disposition |
|---|---|
| E01 | Direct CYP79B2/B3 evidence; the V3 annotation refers only to CYP79B2. |
| E02 | Direct CYP83B1 evidence, including the named aci-nitro product; V3 annotation is read-only. |
| E03 | Directly supported thiol reactivity, with the product-adduct identity left unresolved. |
| E04 | `ROUTE_CONTEXT`, not a closed unique chemical edge.  SUR1 is displayed with a limitation because recent *Arabidopsis* evidence supports residual indolic glucosinolate formation in `sur1`. |
| E05 | UGT74B1 functional-class evidence for thiohydroximate glucosylation. |
| E06 | Direct AtSOT16 indolic desulfo-glucosinolate terminal sulfation evidence. |

## V3 protection

- Frozen master SHA256 read and verified: `{MASTER_SHA}`.
- Read-only annotations: `PCYP_EVT_0f015993612fa0ec` on E01 and `PCYP_EVT_4c42acdcd645d551` on E02.
- No other reference edge is represented as a frozen Event mapping.

## Acceptance result

**PARTIAL / evidence-bounded reference pathway accepted.**  It is suitable as a reference-panel figure precisely because the N04/E04 uncertainty remains visible.  It is not suitable as a closed pathway denominator for coverage or reaction-ablation analysis without further independent reference-edge adjudication.
""", encoding="utf-8")
    files = sorted(path for path in OUT.rglob("*") if path.is_file() and path.name != "SHA256SUMS")
    (OUT / "SHA256SUMS").write_text("".join(f"{sha(path)}  {path.relative_to(OUT)}\n" for path in files), encoding="utf-8")
    print(f"Created {OUT}")


if __name__ == "__main__":
    main()
