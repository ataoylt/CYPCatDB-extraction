#!/usr/bin/env python3
"""Build two evidence-bounded independent reference pathways.

Natural Berberine V1 is explicitly a *Coptis japonica* route and never uses
the sanguinarine module as a substitute.  Vindoline V1 is limited to the
tabersonine-to-vindoline foliar branch in *Catharanthus roseus*.  Both panels
are external reference layers: frozen V3 mappings are annotation-only.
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
BASE = ROOT / "outputs/reference_biosynthetic_pathway_panel_v1_20261203"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
MASTER_SHA = "d147db1b1f4188b18b9ee57a5adc9a62765a25083ed7e7d6f27527b1b8f17236"
plt.rcParams.update({"font.family": "Arial", "svg.fonttype": "none", "pdf.fonttype": 42})
INK, GRAY, TEAL, AMBER, PURPLE = "#1E3442", "#75808A", "#008675", "#C87910", "#79669A"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as h:
        writer = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader(); writer.writerows(rows)


def pubchem(out: Path, node_id: str, query: str, intentionally_unresolved: bool = False) -> dict[str, str]:
    raw = out / "raw_pubchem"
    if intentionally_unresolved:
        record = raw / f"{node_id}_intentionally_unresolved.json"
        record.write_text(json.dumps({"node_id": node_id, "status": "INTENTIONALLY_UNRESOLVED",
                                      "reason": "No uniquely archived reference structure; no SMILES inferred.",
                                      "retrieved_utc": datetime.now(timezone.utc).isoformat()}, indent=2), encoding="utf-8")
        return {"PubChem_CID": "", "Isomeric_SMILES": "", "InChIKey": "", "Structure_Status": "INTENTIONALLY_UNRESOLVED",
                "Raw_File": str(record.relative_to(out)), "Raw_SHA256": sha(record), "Query_URL": ""}
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + quote(query, safe="") + "/property/IsomericSMILES,InChIKey/JSON"
    record = raw / f"{node_id}_name_query.json"
    if record.exists():
        try:
            items = json.loads(record.read_bytes())["PropertyTable"]["Properties"]
            if len(items) == 1:
                item = items[0]
                return {"PubChem_CID": str(item["CID"]), "Isomeric_SMILES": item["SMILES"], "InChIKey": item["InChIKey"],
                        "Structure_Status": "PUBCHEM_UNIQUE_NAME_QUERY", "Raw_File": str(record.relative_to(out)),
                        "Raw_SHA256": sha(record), "Query_URL": url}
        except (KeyError, ValueError, json.JSONDecodeError):
            pass
    for attempt in range(3):
        try:
            with urlopen(url, timeout=45) as response:
                payload = response.read()
            record.write_bytes(payload)
            items = json.loads(payload)["PropertyTable"]["Properties"]
            if len(items) != 1:
                raise ValueError(f"expected one structure, received {len(items)}")
            item = items[0]
            return {"PubChem_CID": str(item["CID"]), "Isomeric_SMILES": item["SMILES"], "InChIKey": item["InChIKey"],
                    "Structure_Status": "PUBCHEM_UNIQUE_NAME_QUERY", "Raw_File": str(record.relative_to(out)),
                    "Raw_SHA256": sha(record), "Query_URL": url}
        except (HTTPError, URLError, ValueError, KeyError, json.JSONDecodeError) as exc:
            if attempt == 2:
                error = record.with_suffix(".error.json")
                error.write_text(json.dumps({"url": url, "error": str(exc),
                                              "retrieved_utc": datetime.now(timezone.utc).isoformat()}, indent=2), encoding="utf-8")
                return {"PubChem_CID": "", "Isomeric_SMILES": "", "InChIKey": "", "Structure_Status": "PUBCHEM_UNRESOLVED",
                        "Raw_File": str(error.relative_to(out)), "Raw_SHA256": sha(error), "Query_URL": url}
            time.sleep(1.5 * (attempt + 1))
    raise AssertionError


def molecular_image(out: Path, smiles: str, node_id: str):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse {node_id}")
    rdDepictor.Compute2DCoords(mol)
    drawer = Draw.MolDraw2DSVG(500, 280)
    drawer.drawOptions().bondLineWidth = 1.25
    drawer.drawOptions().addStereoAnnotation = False
    drawer.DrawMolecule(mol); drawer.FinishDrawing()
    (out / "molecule_svgs" / f"{node_id}.svg").write_text(drawer.GetDrawingText(), encoding="utf-8")
    return Draw.MolToImage(mol, size=(500, 280), kekulize=True)


def color_for(edge: dict[str, str]) -> tuple[str, str]:
    if edge["Visual_Semantics"] == "solid_teal": return TEAL, "-"
    if edge["Visual_Semantics"] == "solid_amber": return AMBER, "-"
    if edge["Visual_Semantics"] == "dashed_purple": return PURPLE, "--"
    if edge["Visual_Semantics"] == "dashed_amber": return AMBER, "--"
    return GRAY, "-"


def draw_panel(out: Path, title: str, subtitle: str, scope_note: str, nodes: list[dict[str, str]], edges: list[dict[str, str]], pos: dict[str, tuple[float, float]], band_titles: list[tuple[float, str]], footer: str) -> None:
    lookup = {x["Node_ID"]: x for x in nodes}
    fig = plt.figure(figsize=(16, 10.3), facecolor="white")
    fig.text(.04, .962, title, fontsize=24, weight="bold", color=INK, va="top")
    fig.text(.04, .919, subtitle, fontsize=11.2, style="italic", color=INK, va="top")
    fig.text(.04, .886, scope_note, fontsize=8.8, color=GRAY, va="top")
    for y, text in band_titles:
        fig.patches.append(FancyBboxPatch((.035, y - .112), .93, .205, transform=fig.transFigure,
                                          boxstyle="round,pad=.008,rounding_size=.014", facecolor="#F3F5F3" if y > .45 else "#F5F3EF",
                                          edgecolor="none", zorder=0))
        fig.text(.055, y + .075, text, fontsize=10, weight="bold", color="#586B72", va="top")
    for edge in edges:
        sx, sy = pos[edge["Substrate_Node_ID"]]; tx, ty = pos[edge["Product_Node_ID"]]
        color, linestyle = color_for(edge)
        # Shorten each connector to avoid drawing through molecule panels.
        dx, dy = tx - sx, ty - sy
        length = max((dx * dx + dy * dy) ** .5, 1e-7)
        start = (sx + dx / length * .092, sy + dy / length * .065)
        stop = (tx - dx / length * .092, ty - dy / length * .065)
        fig.patches.append(FancyArrowPatch(start, stop, transform=fig.transFigure, arrowstyle="-|>", mutation_scale=13,
                                           lw=1.9, color=color, linestyle=linestyle, zorder=1))
        labelx, labely = (sx + tx) / 2, (sy + ty) / 2 + (0.045 if abs(dx) > abs(dy) else 0)
        # Put vertical-connector labels beside their channel, never atop the
        # terminal molecule or the arrowhead.
        if abs(dx) < .055:
            labelx += .065
        fig.text(labelx, labely, textwrap.fill(edge["Figure_Label"], 19), ha="center", va="bottom", fontsize=6.3, color=color, weight="bold")
        note = ("V3 Event " + edge["V3_Mapping_Annotation"].replace("PCYP_EVT_", "")) if edge["V3_Mapping_Annotation"].startswith("PCYP") else edge["Reference_Edge_ID"] + " · " + edge["Evidence_Boundary"]
        fig.text(labelx, labely - .018, textwrap.fill(note, 28), ha="center", va="top", fontsize=5.1, color=color)
    for node_id, (x, y) in pos.items():
        row = lookup[node_id]
        ax = fig.add_axes([x - .072, y - .066, .144, .122], zorder=3)
        ax.set_axis_off()
        if row["Isomeric_SMILES"]:
            ax.imshow(molecular_image(out, row["Isomeric_SMILES"], node_id), aspect="auto")
        else:
            ax.add_patch(FancyBboxPatch((.08, .20), .84, .58, boxstyle="round,pad=.03,rounding_size=.06", facecolor="#FFF8EC", edgecolor=AMBER, linestyle="--", lw=1.1))
            ax.text(.5, .5, "structure\nunresolved", ha="center", va="center", fontsize=6.3, color=AMBER, weight="bold")
        fig.text(x, y - .085, textwrap.fill(row["Node_Name"], 22), ha="center", va="top", fontsize=7.0, color=INK, weight="bold" if "berberine" in row["Node_Name"].lower() or row["Node_Name"] == "Vindoline" else "normal")
    legend = [(TEAL, "-", "Frozen V3 CYP mapping (annotation only)"), (AMBER, "-", "External CYP; no V3 mapping asserted"),
              (GRAY, "-", "Non-CYP / route-context enzyme"), (PURPLE, "--", "Coupled or unresolved chemistry")]
    for i, (c, st, lab) in enumerate(legend):
        x = .05 + .235 * i
        fig.add_artist(plt.Line2D([x, x + .028], [.055, .055], transform=fig.transFigure, color=c, lw=2, linestyle=st))
        fig.text(x + .035, .055, lab, fontsize=6.5, color=INK, va="center")
    fig.text(.04, .008, footer, fontsize=6.5, color=GRAY, va="bottom")
    for extension in ("svg", "pdf"):
        fig.savefig(out / f"PATHWAY.{extension}", bbox_inches="tight", facecolor="white")
    fig.savefig(out / "PATHWAY.png", dpi=500, bbox_inches="tight", facecolor="white")
    fig.savefig(out / "PATHWAY_preview.png", dpi=170, bbox_inches="tight", facecolor="white")
    plt.close(fig)


BERBERINE_NODES = [
    ("B01", "L-Tyrosine", "L-tyrosine", False), ("B02", "Dopamine", "dopamine", False),
    ("B03", "4-Hydroxyphenylacetaldehyde", "4-hydroxyphenylacetaldehyde", False), ("B04", "(S)-Norcoclaurine", "(S)-norcoclaurine", False),
    ("B05", "(S)-Coclaurine", "(S)-coclaurine", False), ("B06", "(S)-N-Methylcoclaurine", "(S)-N-methylcoclaurine", False),
    ("B07", "(S)-3′-Hydroxy-N-methylcoclaurine", "(S)-3'-hydroxy-N-methylcoclaurine", False), ("B08", "(S)-Reticuline", "(S)-reticuline", False),
    ("B09", "(S)-Scoulerine", "(S)-scoulerine", False), ("B10", "(S)-Tetrahydrocolumbamine", "(S)-tetrahydrocolumbamine", False),
    ("B11", "(S)-Canadine", "(S)-canadine", False), ("B12", "Berberine", "berberine", False),
]
BERBERINE_EDGES = [
    ("E01", "B01", "B02", "Tyrosine decarboxylase", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Route context; this panel does not claim a single Coptis enzyme identity for the upstream precursor supply."),
    ("E02", "B01", "B03", "Aminotransferase / decarboxylase sequence", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Route context for the aldehyde co-substrate supply."),
    ("E03", "B02", "B04", "Norcoclaurine synthase + 4-HPAA", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Two-substrate Pictet–Spengler condensation; displayed as route context."),
    ("E04", "B03", "B04", "Norcoclaurine synthase + dopamine", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Two-substrate Pictet–Spengler condensation; displayed as route context."),
    ("E05", "B04", "B05", "6-O-methyltransferase", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Reference-route methylation context."),
    ("E06", "B05", "B06", "Coclaurine N-methyltransferase", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Reference-route methylation context."),
    ("E07", "B06", "B07", "CYP80B2", "CYP", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_amber", "S01;S03", "Coptis CYP80B2 is reported in this natural route, but an individual frozen Event mapping is not asserted."),
    ("E08", "B07", "B08", "4′-O-methyltransferase", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Reference-route methylation context."),
    ("E09", "B08", "B09", "Berberine bridge enzyme", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Reference-route bridge formation context."),
    ("E10", "B09", "B10", "Scoulerine 9-O-methyltransferase", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Reference-route methylation context."),
    ("E11", "B10", "B11", "CYP719A1 / canadine synthase", "CYP", "PRIMARY_DIRECT", "NO_V3_EVENT", "solid_amber", "S01", "Yeast expression directly supports the Coptis tetrahydrocolumbamine-to-canadine conversion; no frozen Event annotation is asserted."),
    ("E12", "B11", "B12", "(S)-Canadine oxidase", "NON_CYP_ENZYME", "PRIMARY_DIRECT", "NO_V3_EVENT", "solid_gray", "S02", "Natural Coptis terminal oxidation evidence; enzyme protein was characterized biochemically but not asserted as a newly mapped gene Event."),
]
BERBERINE_SOURCES = [
    ("S01", "12732624", "10.1074/jbc.M302470200", "Primary enzyme experiment", "Coptis CYP719/canadine synthase converts (S)-tetrahydrocolumbamine to (S)-canadine; the paper reports CYP80B2 in the Coptis natural route."),
    ("S02", "24241402", "", "Primary terminal-enzyme study", "Natural Coptis route reports (S)-canadine oxidation to berberine by a partially purified (S)-canadine oxidase."),
    ("S03", "27642289", "10.1093/pcp/pcw100", "Coptis route context", "Coptis japonica berberine-biosynthetic enzyme gene context, including CYP80B2, 4′OMT and CYP719A1; used only for non-terminal route-context edges."),
]
BERBERINE_POS = {"B01":(.10,.77),"B02":(.30,.83),"B03":(.30,.65),"B04":(.51,.74),"B05":(.75,.74),"B06":(.84,.49),"B07":(.63,.49),"B08":(.42,.49),"B09":(.18,.49),"B10":(.28,.23),"B11":(.53,.23),"B12":(.79,.23)}


VINDOLINE_NODES = [
    ("V01", "Tabersonine", "tabersonine", False), ("V02", "16-Hydroxytabersonine", "16-hydroxytabersonine", False),
    ("V03", "16-Methoxytabersonine", "16-methoxytabersonine", False), ("V04", "T3O epoxide intermediate", "", True),
    ("V05", "3-Hydroxy-16-methoxy-2,3-dihydrotabersonine", "3-hydroxy-16-methoxy-2,3-dihydrotabersonine", False),
    ("V06", "Desacetoxyvindoline", "desacetoxyvindoline", False), ("V07", "Deacetylvindoline", "deacetylvindoline", False),
    ("V08", "Vindoline", "vindoline", False),
]
VINDOLINE_EDGES = [
    ("E01", "V01", "V02", "CYP71D351 (T16H)", "CYP", "PRIMARY_DIRECT", "PCYP_EVT_7d63aff8ed8537f8", "solid_teal", "S01", "Frozen V3 annotation only; CYP71D351 reaction is directly supported in the retained source."),
    ("E02", "V02", "V03", "16OMT", "NON_CYP_ENZYME", "PRIMARY_ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S02", "16OMT-associated conversion is route-supported; no frozen Event mapping asserted."),
    ("E03", "V03", "V04", "CYP71D1V2 (T3O)", "CYP", "PRIMARY_DIRECT", "NO_V3_EVENT", "solid_amber", "S03", "T3O epoxidation is direct; the transient epoxide structure is retained as an explicit unresolved visual node."),
    ("E04", "V04", "V05", "ADHL1 (T3R), coupled with T3O", "NON_CYP_ENZYME", "PRIMARY_COUPLED", "NO_V3_EVENT", "dashed_purple", "S03", "The source reports coupled T3O/T3R product formation and notes that the isolated T3O epoxide is not itself used as a T3R substrate."),
    ("E05", "V05", "V06", "N-methyltransferase", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Seven-gene pathway source supplies route-level support; individual edge locator retained as a limitation."),
    ("E06", "V06", "V07", "Desacetoxyvindoline 4-hydroxylase (D4H)", "CYP", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_amber", "S03", "External route context; no frozen Event mapping asserted."),
    ("E07", "V07", "V08", "Deacetylvindoline 4-O-acetyltransferase (DAT)", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "S03", "Seven-gene route context; no new Event claim."),
]
VINDOLINE_SOURCES = [
    ("S01", "24108213", "10.1104/pp.113.222828", "Primary enzyme experiment", "CYP71D351/CYP71D12 tabersonine 16-hydroxylation; CYP71D351 has direct expression, controls and product assignment."),
    ("S02", "16262708", "10.1111/j.1365-313X.2005.02676.x", "Pathway localization study", "T16H and 16OMT define the early leaf-epidermal tabersonine-to-vindoline precursor segment."),
    ("S03", "25918424", "10.1073/pnas.1501821112", "Primary seven-gene pathway study", "T3O/T3R coupled conversion and a yeast-assembled seven-gene pathway from tabersonine to vindoline."),
]
VINDOLINE_POS = {"V01":(.10,.68),"V02":(.32,.68),"V03":(.54,.68),"V04":(.76,.68),"V05":(.76,.30),"V06":(.54,.30),"V07":(.32,.30),"V08":(.10,.30)}


def build(pathway: str, title: str, subtitle: str, scope_note: str, node_defs, edge_defs, sources, pos, bands, limitations: str) -> None:
    out = BASE / pathway
    raw = out / "raw_pubchem"
    out.mkdir(parents=True, exist_ok=True); raw.mkdir(exist_ok=True); (out / "molecule_svgs").mkdir(exist_ok=True)
    nodes = []
    for node_id, name, query, unresolved in node_defs:
        nodes.append({"Node_ID": node_id, "Node_Name": name, "PubChem_Query": query,
                      **pubchem(out, node_id, query, unresolved)})
    write_tsv(out / "NODES.tsv", nodes)
    lookup = {x["Node_ID"]: x for x in nodes}
    edges = []
    for record in edge_defs:
        eid, s, t, catalyst, cls, evidence, mapping, visual, source_ids, limitation = record
        b_labels = {"E01":"TDC", "E02":"4-HPAA supply", "E03":"NCS + 4-HPAA", "E04":"NCS + dopamine", "E05":"6OMT", "E06":"CNMT", "E07":"CYP80B2", "E08":"4′OMT", "E09":"BBE", "E10":"SOMT", "E11":"CYP719A1 / CS", "E12":"Canadine oxidase"}
        v_labels = {"E01":"CYP71D351 (T16H)", "E02":"16OMT", "E03":"CYP71D1V2 (T3O)", "E04":"ADHL1 (T3R), coupled", "E05":"NMT", "E06":"D4H", "E07":"DAT"}
        labels = b_labels if pathway.startswith("natural_berberine") else v_labels
        edges.append({"Reference_Edge_ID": eid, "Substrate_Node_ID": s, "Substrate": lookup[s]["Node_Name"], "Product_Node_ID": t,
                      "Product": lookup[t]["Node_Name"], "Catalyst_or_Process": catalyst, "Catalyst_Class": cls,
                      "Evidence_Boundary": evidence, "Visual_Semantics": visual, "Source_IDs": source_ids,
                      "Figure_Label": labels[eid],
                      "V3_Mapping_Annotation": mapping, "Reference_Species": "Coptis japonica" if pathway.startswith("natural_berberine") else "Catharanthus roseus",
                      "Limitation": limitation})
    write_tsv(out / "EDGES.tsv", edges)
    write_tsv(out / "SOURCES.tsv", [{"Source_ID": s, "PMID": p, "DOI": d, "Evidence_Type": t, "Evidence_Summary": summary,
                                      "PubMed_URL": f"https://pubmed.ncbi.nlm.nih.gov/{p}/"} for s, p, d, t, summary in sources])
    write_tsv(out / "MAPPING.tsv", [{"Reference_Edge_ID": e["Reference_Edge_ID"], "V3_Mapping_Annotation": e["V3_Mapping_Annotation"],
                                      "Mapping_Status": "FROZEN_EVENT_ANNOTATION" if e["V3_Mapping_Annotation"].startswith("PCYP") else "NO_FROZEN_EVENT_ASSERTED"} for e in edges])
    (out / "LIMITATIONS.md").write_text(limitations, encoding="utf-8")
    footer = "Independent reference figure only. It does not modify V3, create Events, or report coverage/ablation. Amber CYP edges are external reference evidence without a frozen Event assertion.\nSee EDGES.tsv, SOURCES.tsv, MAPPING.tsv and LIMITATIONS.md for edge-by-edge provenance and limitations."
    draw_panel(out, title, subtitle, scope_note, nodes, edges, pos, bands, footer)
    (out / "README.md").write_text(f"# {title}\n\nIndependent external reference layer. Frozen-master SHA256 checked read-only: `{MASTER_SHA}`.\n\nReproduce with:\n```bash\n/opt/anaconda3/bin/python3 scripts/build_berberine_vindoline_reference_pathways_v1.py\n```\n", encoding="utf-8")
    resolved = sum(bool(x["Isomeric_SMILES"]) for x in nodes)
    mapped = [e["V3_Mapping_Annotation"] for e in edges if e["V3_Mapping_Annotation"].startswith("PCYP")]
    (out / "ACCEPTANCE_REPORT.md").write_text(f"# {title} — acceptance record\n\n- Nodes: {len(nodes)}; PubChem-archived and RDKit-rendered nodes: {resolved}; explicit unresolved nodes: {len(nodes)-resolved}.\n- Edges: {len(edges)}. Each edge has a provenance record, but `ROUTE_CONTEXT` and `PRIMARY_ROUTE_CONTEXT` do not equate to an individually closed primary-edge experiment.\n- Frozen V3 annotations: {', '.join(mapped) if mapped else 'none'}. These are read-only annotations.\n- Frozen master SHA256 verified: `{MASTER_SHA}`.\n\n**Result: PARTIAL / evidence-bounded independent reference pathway.** It is not a V3 completeness claim and must not be used as a coverage or ablation denominator without independent reference-edge acceptance.\n", encoding="utf-8")
    files = sorted(p for p in out.rglob("*") if p.is_file() and p.name != "SHA256SUMS")
    (out / "SHA256SUMS").write_text("".join(f"{sha(p)}  {p.relative_to(out)}\n" for p in files), encoding="utf-8")


def main() -> None:
    if sha(MASTER) != MASTER_SHA:
        raise RuntimeError("frozen master SHA256 drift")
    build("natural_berberine_reference_pathway_v1", "Natural berberine biosynthesis | Independent reference pathway",
          "Coptis japonica  •  L-tyrosine-derived precursors to berberine  •  native protoberberine route only",
          "Sanguinarine modules and engineered bypasses are excluded. Early precursor supply and several methylation/bridge steps remain route-context rather than individually closed Coptis reactions.",
          BERBERINE_NODES, BERBERINE_EDGES, BERBERINE_SOURCES, BERBERINE_POS,
          [( .76, "01  L-tyrosine-derived benzylisoquinoline assembly"), (.48, "02  Natural protoberberine core and terminal oxidation")],
          "# Limitations\n\n- This is the native Coptis japonica berberine route; it does not use KEGG M00945/sanguinarine as a substitute.\n- Early L-tyrosine precursor supply, methylations, berberine-bridge formation and scoulerine methylation are shown as route-context edges, not asserted as individually closed direct Coptis experiments.\n- CYP719A1/canadine synthase is direct experimental evidence; CYP80B2 is represented as natural-route context because this panel does not independently re-adjudicate a Coptis CYP80B2 ESP experiment.\n- No frozen PCYPCatDB Event mapping is asserted for this pathway.\n")
    build("mia_vindoline_reference_pathway_v1", "Vindoline biosynthesis | Independent reference pathway",
          "Catharanthus roseus  •  tabersonine to vindoline  •  seven-enzyme foliar branch",
          "This panel begins at tabersonine; the upstream strictosidine/MIA network is not expanded. The T3O epoxide is deliberately not drawn as an inferred structure.",
          VINDOLINE_NODES, VINDOLINE_EDGES, VINDOLINE_SOURCES, VINDOLINE_POS,
          [(.70, "01  Leaf-epidermal hydroxylation, methylation and T3O/T3R coupling"), (.32, "02  Late vindoline functionalization")],
          "# Limitations\n\n- The panel is limited to the tabersonine-to-vindoline branch, not the complete monoterpene-indole-alkaloid network.\n- The T3O epoxide intermediate remains an explicit unresolved node: the source supports coupled T3O/T3R formation but says the isolated epoxide is not itself a T3R substrate.\n- Only the T16H edge carries a read-only frozen V3 annotation. Other CYP/non-CYP edges are external route evidence, not new Event mappings.\n- Later NMT/D4H/DAT steps retain route-level rather than independently registered edge-level evidence locators in this figure.\n")
    print("Created Natural Berberine V1 and Vindoline V1")


if __name__ == "__main__":
    main()
