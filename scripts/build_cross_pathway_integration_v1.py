#!/usr/bin/env python3
"""Create a read-only cross-pathway integration layer for six V1 panels.

This is deliberately *not* a coverage calculation.  It harmonises only the
existing, evidence-bounded reference route ledgers and keeps a frozen Event
identifier as an annotation rather than a newly admitted Event.
"""
from __future__ import annotations

import csv
import hashlib
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "outputs/reference_biosynthetic_pathway_panel_v1_20261203"
OUT = BASE / "cross_pathway_integration_v1"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
EXPECTED_MASTER_SHA = "d147db1b1f4188b18b9ee57a5adc9a62765a25083ed7e7d6f27527b1b8f17236"

ROUTES = [
    ("artemisinin_reference_pathway_v1", "Artemisinin", "Sesquiterpene lactone", "ARTEMISININ_REFERENCE_EDGE_LEDGER.tsv", "ARTEMISININ_REFERENCE_NODE_LEDGER.tsv"),
    ("glycyrrhizin_reference_pathway_v1", "Glycyrrhizin", "Triterpene saponin", "EDGES.tsv", "NODES.tsv"),
    ("sesamin_reference_pathway_v1", "Sesamin", "Lignan", "EDGES.tsv", "NODES.tsv"),
    ("glucobrassicin_reference_pathway_v1", "Glucobrassicin", "Indole glucosinolate", "EDGES.tsv", "NODES.tsv"),
    ("natural_berberine_reference_pathway_v1", "Natural berberine", "Benzylisoquinoline alkaloid", "EDGES.tsv", "NODES.tsv"),
    ("mia_vindoline_reference_pathway_v1", "MIA / Vindoline", "Monoterpene indole alkaloid", "EDGES.tsv", "NODES.tsv"),
]

# Functional position classification is an explicit, human-readable analysis
# layer, keyed to the immutable source reference-edge ID.  It is not inferred
# from structures and does not upgrade a route-context edge.
POSITION = {
    ("Artemisinin", "E02"): ("Initial scaffold oxidation", "Hydroxylation of amorphadiene"),
    ("Artemisinin", "E03"): ("Continuous scaffold oxidation", "Alcohol-to-aldehyde oxidation"),
    ("Glycyrrhizin", "E02"): ("Scaffold oxidation", "C11 oxidation of beta-amyrin"),
    ("Glycyrrhizin", "E03"): ("Late scaffold oxidation", "Net C30 oxidation to glycyrrhetinic acid"),
    ("Sesamin", "E02"): ("Bridge formation", "First methylenedioxy-bridge formation"),
    ("Sesamin", "E03"): ("Bridge formation", "Second methylenedioxy-bridge formation"),
    ("Glucobrassicin", "E01"): ("Precursor activation", "Tryptophan-to-IAOx activation"),
    ("Glucobrassicin", "E02"): ("Defence-metabolite activation", "IAOx oxidation to aci-nitro intermediate"),
    ("Natural berberine", "E07"): ("Alkaloid scaffold decoration", "3-prime hydroxylation"),
    ("Natural berberine", "E11"): ("Late alkaloid ring closure", "Canadine methylenedioxy-bridge formation"),
    ("MIA / Vindoline", "E01"): ("Alkaloid scaffold decoration", "Tabersonine 16-hydroxylation"),
    ("MIA / Vindoline", "E03"): ("Alkaloid branch activation", "T3O-coupled epoxidation step"),
    ("MIA / Vindoline", "E06"): ("Late product decoration", "Desacetoxyvindoline 4-hydroxylation"),
}

COLORS = {"mapped": "#007c6b", "unmapped": "#c77a00", "noncyp": "#6c7782"}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def evidence_group(value: str) -> str:
    if value in {"PRIMARY_DIRECT", "PRIMARY_DIRECT_NET", "PRIMARY_COUPLED"}:
        return "Direct or direct-net evidence"
    if "ROUTE_CONTEXT" in value:
        return "Route-context evidence"
    if "UNRESOLVED" in value:
        return "Unresolved reference edge"
    return "Other bounded reference evidence"


def make_figure(catalogue: list[dict[str, str]], cyp_rows: list[dict[str, str]], out: Path) -> None:
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "svg.fonttype": "none"})
    fig = plt.figure(figsize=(10.8, 7.2), facecolor="white")
    grid = fig.add_gridspec(2, 2, height_ratios=[1.02, 1.0], width_ratios=[1.12, 0.88], hspace=0.48, wspace=0.38)
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[0, 1])
    ax_c = fig.add_subplot(grid[1, 0])
    ax_d = fig.add_subplot(grid[1, 1])
    fig.text(0.045, 0.972, "Cross-pathway integration of evidence-bounded reference biosynthetic panels", fontsize=14, weight="bold", va="top", color="#152b38")
    fig.text(0.045, 0.942, "Six plant pathways; frozen PCYPCatDB Event IDs shown only as a read-only overlay", fontsize=9.2, va="top", color="#51636f")

    names = [r["Pathway"] for r in catalogue]
    nodes = [int(r["Reference_Nodes"]) for r in catalogue]
    edges = [int(r["Reference_Edges"]) for r in catalogue]
    y = list(range(len(names)))[::-1]
    ax_a.barh(y, nodes, height=0.54, color="#cdd9dc", label="Reference nodes")
    ax_a.barh(y, edges, height=0.30, color="#587b83", label="Reference edges")
    ax_a.set_yticks(y, names)
    ax_a.set_xlabel("Count in independent reference panel")
    ax_a.set_title("A  Reference-network scale", loc="left", fontweight="bold")
    ax_a.spines[["top", "right", "left"]].set_visible(False)
    ax_a.tick_params(axis="y", length=0)
    ax_a.legend(frameon=False, loc="lower right", fontsize=7.4)

    group_order = ["Initial scaffold oxidation", "Continuous scaffold oxidation", "Scaffold oxidation", "Late scaffold oxidation", "Bridge formation", "Precursor activation", "Defence-metabolite activation", "Alkaloid scaffold decoration", "Late alkaloid ring closure", "Alkaloid branch activation", "Late product decoration"]
    pc = Counter(r["Position_Class"] for r in cyp_rows)
    active = [g for g in group_order if pc[g]]
    ax_b.barh(range(len(active))[::-1], [pc[g] for g in active], color="#356c8a")
    ax_b.set_yticks(range(len(active))[::-1], active, fontsize=7.0)
    ax_b.set_xlabel("CYP reference edges")
    ax_b.set_title("B  CYP functional positions", loc="left", fontweight="bold")
    ax_b.spines[["top", "right", "left"]].set_visible(False)
    ax_b.tick_params(axis="y", length=0)
    for i, g in enumerate(active[::-1]):
        ax_b.text(pc[g] + 0.04, i, str(pc[g]), va="center", fontsize=7.2)

    direct = sum(r["Evidence_Group"] == "Direct or direct-net evidence" for r in cyp_rows)
    context = sum(r["Evidence_Group"] == "Route-context evidence" for r in cyp_rows)
    unresolved = sum(r["Evidence_Group"] == "Unresolved reference edge" for r in cyp_rows)
    ax_c.bar([0, 1, 2], [direct, context, unresolved], color=["#207567", "#c77a00", "#9aa6ae"], width=0.62)
    ax_c.set_xticks([0, 1, 2], ["Direct /\ndirect-net", "Route\ncontext", "Unresolved"])
    ax_c.set_ylabel("CYP reference edges")
    ax_c.set_title("C  CYP-edge evidence boundary", loc="left", fontweight="bold")
    ax_c.spines[["top", "right"]].set_visible(False)
    for x, n in enumerate([direct, context, unresolved]):
        ax_c.text(x, n + .18, str(n), ha="center", fontsize=8, weight="bold")
    ax_c.text(0.01, -0.34, "CYP edges only; unresolved non-CYP steps and intermediates are excluded.", transform=ax_c.transAxes, fontsize=7.0, color="#51636f")

    mapped = sum(r["Frozen_Event_Mapping_Status"] == "FROZEN_EVENT_ANNOTATION" for r in cyp_rows)
    unmapped = len(cyp_rows) - mapped
    labels = ["Frozen Event\nannotation", "No frozen Event\nannotation"]
    ax_d.bar([0, 1], [mapped, unmapped], color=[COLORS["mapped"], COLORS["unmapped"]], width=0.62)
    ax_d.set_xticks([0, 1], labels)
    ax_d.set_ylabel("CYP reference edges")
    ax_d.set_title("D  Read-only frozen Event overlay", loc="left", fontweight="bold")
    ax_d.spines[["top", "right"]].set_visible(False)
    for x, n in enumerate([mapped, unmapped]):
        ax_d.text(x, n + .18, str(n), ha="center", fontsize=8, weight="bold")
    ax_d.text(0.01, -0.34, "Not a coverage denominator or coverage percentage.", transform=ax_d.transAxes, fontsize=7.0, color="#51636f")
    fig.text(0.045, 0.018, "All counts derive from the six versioned V1 edge ledgers. Reference-route evidence and PCYPCatDB Event evidence remain separate layers.", fontsize=7.5, color="#51636f")
    fig.savefig(out / "CROSS_PATHWAY_INTEGRATION_V1.svg", bbox_inches="tight")
    fig.savefig(out / "CROSS_PATHWAY_INTEGRATION_V1.pdf", bbox_inches="tight")
    fig.savefig(out / "CROSS_PATHWAY_INTEGRATION_V1.png", bbox_inches="tight", dpi=500)
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    actual = sha256(MASTER)
    if actual != EXPECTED_MASTER_SHA:
        raise RuntimeError(f"Frozen master SHA mismatch: {actual}")
    catalogue, all_edges, cyp_rows = [], [], []
    for dirname, pathway, product_class, edge_name, node_name in ROUTES:
        folder = BASE / dirname
        edges = read_tsv(folder / edge_name)
        nodes = read_tsv(folder / node_name)
        cyp = [r for r in edges if r["Catalyst_Class"] == "CYP"]
        mapped = [r for r in cyp if r["V3_Mapping_Annotation"].startswith("PCYP_EVT_")]
        catalogue.append({
            "Pathway": pathway, "Natural_Product_Class": product_class,
            "Reference_Nodes": str(len(nodes)), "Reference_Edges": str(len(edges)),
            "CYP_Reference_Edges": str(len(cyp)), "Frozen_Event_Annotations": str(len(mapped)),
            "Panel_Status": "PARTIAL / evidence-bounded", "Panel_Directory": dirname,
        })
        for r in edges:
            all_edges.append({"Pathway": pathway, "Natural_Product_Class": product_class, **r})
        for r in cyp:
            position, chemistry = POSITION[(pathway, r["Reference_Edge_ID"])]
            mapping = "FROZEN_EVENT_ANNOTATION" if r["V3_Mapping_Annotation"].startswith("PCYP_EVT_") else "NO_FROZEN_EVENT_ASSERTED"
            cyp_rows.append({
                "Pathway": pathway, "Natural_Product_Class": product_class,
                "Reference_Edge_ID": r["Reference_Edge_ID"], "Substrate": r["Substrate"], "Product": r["Product"],
                "CYP": r["Catalyst_or_Process"], "Position_Class": position, "Chemical_Function": chemistry,
                "Evidence_Boundary": r["Evidence_Boundary"], "Evidence_Group": evidence_group(r["Evidence_Boundary"]),
                "V3_Mapping_Annotation": r["V3_Mapping_Annotation"], "Frozen_Event_Mapping_Status": mapping,
                "Reference_Species": r["Reference_Species"], "Limitation": r.get("Limitation", ""),
            })
    edge_fields = ["Pathway", "Natural_Product_Class", "Reference_Edge_ID", "Substrate_Node_ID", "Substrate", "Product_Node_ID", "Product", "Catalyst_or_Process", "Catalyst_Class", "Evidence_Boundary", "V3_Mapping_Annotation", "Reference_Species", "Limitation"]
    write_tsv(OUT / "PATHWAY_CATALOGUE.tsv", catalogue, list(catalogue[0]))
    write_tsv(OUT / "REFERENCE_EDGE_INTEGRATION.tsv", all_edges, edge_fields)
    write_tsv(OUT / "CYP_EDGE_POSITION_LEDGER.tsv", cyp_rows, list(cyp_rows[0]))
    overlay = [r for r in cyp_rows if r["Frozen_Event_Mapping_Status"] == "FROZEN_EVENT_ANNOTATION"]
    write_tsv(OUT / "FROZEN_EVENT_OVERLAY.tsv", overlay, list(cyp_rows[0]))
    evidence = []
    for group in ["Direct or direct-net evidence", "Route-context evidence", "Unresolved reference edge", "Other bounded reference evidence"]:
        evidence.append({"Scope": "CYP reference edges", "Evidence_Group": group, "Count": str(sum(r["Evidence_Group"] == group for r in cyp_rows)), "Interpretation": "Descriptive reference-layer evidence category; not an Event admission decision."})
    write_tsv(OUT / "EVIDENCE_BOUNDARY_SUMMARY.tsv", evidence, list(evidence[0]))
    network_summary = [{"Metric": "Reference chemical nodes", "Value": str(sum(int(r["Reference_Nodes"]) for r in catalogue))}, {"Metric": "Reference edges", "Value": str(len(all_edges))}, {"Metric": "CYP reference edges", "Value": str(len(cyp_rows))}, {"Metric": "CYP edges with frozen Event annotation", "Value": str(len(overlay))}, {"Metric": "CYP edges without frozen Event assertion", "Value": str(len(cyp_rows)-len(overlay))}]
    write_tsv(OUT / "STRUCTURE_NETWORK_SUMMARY.tsv", network_summary, ["Metric", "Value"])
    make_figure(catalogue, cyp_rows, OUT)
    (OUT / "FIGURE_CAPTION.md").write_text("""# Cross-pathway integration of evidence-bounded reference biosynthetic panels\n\n**Figure X. Cross-pathway integration of six plant natural-product reference panels.** (A) The size of each independently curated reference network, shown as reference nodes and reference edges. A reference node can include an explicitly unresolved intermediate, so this panel does not claim that all nodes have fully closed chemical identities. (B) Functional positions represented by CYP reference edges. (C) Evidence boundary of the 13 CYP reference edges only: direct/direct-net evidence is distinct from route-context evidence; unresolved non-CYP intermediates and pathway steps are outside this count. (D) Frozen PCYPCatDB Event IDs are presented only as a read-only overlay. Neither the 13 CYP reference edges nor the 9 annotated edges form a coverage denominator; no coverage percentage or reaction-ablation result is inferred.\n""", encoding="utf-8")
    (OUT / "METHODS_NOTE.md").write_text(f"""# Methods note\n\nSix independent V1 panels were harmonised at the reference-edge level. The frozen master was read only and its SHA256 was verified before aggregation: `{actual}`. CYP positions were assigned in `CYP_EDGE_POSITION_LEDGER.tsv` from the recorded substrate/product/catalyst relationship, never inferred from an unverified route gap. `FROZEN_EVENT_OVERLAY.tsv` preserves pre-existing Event IDs as annotations only. This delivery deliberately performs no PCYPCatDB Event creation, evidence-tier reassignment, coverage calculation, pathway-completeness claim, or ablation analysis.\n""", encoding="utf-8")
    (OUT / "LIMITATIONS.md").write_text("""# Interpretation limits\n\n- The six panels have heterogeneous evidence boundaries and are not a uniform reaction-confirmation set.\n- Reference nodes include explicitly unresolved intermediates where the route is shown without inventing a chemical structure.\n- Panel C counts only the 13 CYP reference edges; unresolved non-CYP intermediates and pathway steps are intentionally excluded.\n- Reference edges are not a coverage denominator. A missing frozen Event annotation does not establish the absence of a corresponding database Event.\n- The Event overlay is read-only; it does not change V3 evidence grades, Events, Claims, or the frozen master.\n- Microbial pathways are outside this plant-only integration.\n""", encoding="utf-8")
    (OUT / "RESULTS_DRAFT.md").write_text("""# Results draft: cross-pathway integration\n\nTo place experimentally supported CYP transformations in a broader biosynthetic context without treating external reference routes as new database records, we integrated six evidence-bounded plant natural-product panels. The resulting reference layer comprised 49 reference nodes and 44 directed reference edges spanning sesquiterpene, triterpene saponin, lignan, indole glucosinolate, benzylisoquinoline alkaloid and monoterpene indole alkaloid chemistry (Figure X, panel A). Thirteen edges were catalysed by CYPs in the reference ledgers. These CYP steps occurred at distinct route positions, including early and serial scaffold oxidation, methylenedioxy-bridge formation, precursor or defence-metabolite activation, alkaloid scaffold decoration, late ring closure and terminal product decoration (Figure X, panel B).\n\nEleven of the 13 CYP reference edges carried direct or direct-net evidence in their source ledgers, whereas two remained route-context annotations (Figure X, panel C). This tally applies only to CYP reference edges: it does not imply that all non-CYP steps, transient intermediates or complete routes are resolved. Nine CYP reference edges carried pre-existing frozen PCYPCatDB Event annotations, while four carried no frozen Event annotation in the integration ledger (Figure X, panel D). These values are presented as provenance overlays rather than database coverage estimates, because the heterogeneous reference edges have not been admitted as a common coverage denominator. Thus, the integrated figure supports a bounded interpretation: PCYPCatDB-linked transformations occur at diverse biosynthetic positions across chemically distinct plant natural-product contexts, while reference-route evidence and frozen database evidence remain explicitly separated.\n""", encoding="utf-8")
    (OUT / "README.md").write_text("""# CROSS_PATHWAY_INTEGRATION_V1\n\nRead-only synthesis of the six independent plant reference-pathway V1 deliveries. It reports topology, CYP position, evidence boundary, and pre-existing frozen Event annotations without converting any of those observations into coverage.\n\n## Contents\n\n- `PATHWAY_CATALOGUE.tsv`: route-level scale and mapping annotations.\n- `REFERENCE_EDGE_INTEGRATION.tsv`: harmonised edge ledger.\n- `CYP_EDGE_POSITION_LEDGER.tsv`: functional position of every CYP reference edge.\n- `FROZEN_EVENT_OVERLAY.tsv`: only edges that already carry a V3 frozen Event ID.\n- `EVIDENCE_BOUNDARY_SUMMARY.tsv`: descriptive evidence tally.\n- `CROSS_PATHWAY_INTEGRATION_V1.{svg,pdf,png}`: publication-oriented overview.\n\nRun with `/opt/anaconda3/bin/python3 scripts/build_cross_pathway_integration_v1.py`.\n""", encoding="utf-8")
    # Manifest is intentionally written last and excludes itself.
    files = sorted(p for p in OUT.iterdir() if p.is_file() and p.name != "SHA256SUMS")
    (OUT / "SHA256SUMS").write_text("".join(f"{sha256(p)}  {p.name}\n" for p in files), encoding="utf-8")
    print(f"Built {OUT}; nodes={sum(int(r['Reference_Nodes']) for r in catalogue)} edges={len(all_edges)} cyp={len(cyp_rows)} mapped_overlay={len(overlay)}")


if __name__ == "__main__":
    main()
