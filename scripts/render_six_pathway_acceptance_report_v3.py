#!/usr/bin/env python3
"""Render the V3 six-pathway completeness acceptance report.

The report is deliberately an audit, not a reconstructed pathway database.  It
uses only V3's frozen reference ledger, PubChem responses already archived in
the workspace, and the pre-existing source identifiers.  It cannot promote an
edge, change an Event, calculate coverage, or draw a pathway figure.
"""
from __future__ import annotations

import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
V3 = ROOT / "outputs/core_biosynthetic_pathway_panel_v3_20261203"
AUDIT = V3 / "acceptance_audit_current"
CHEM = V3 / "chemical_lookup" / "PUBCHEM_NODE_STRUCTURES.tsv"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
OUT = V3 / "SIX_PATHWAY_COMPLETENESS_ACCEPTANCE_REPORT.md"
MANIFEST = V3 / "SIX_PATHWAY_SOURCE_TRACEABILITY_MANIFEST.tsv"

# These are source identifiers already named in the frozen V3 ledgers or the
# existing project source log.  They are not new chemical/reaction assertions.
PATHWAY_SOURCE_CONTEXT = {
    "artemisinin": [
        ("PMID:16458889", "Existing V3 reference source for the ADS/CYP71AV1 route context."),
        ("PMID:18495659", "Existing project source for DBR2 in the artemisinin route."),
        ("PMID:21030913", "Existing project source for DHAA terminal auto-oxidation context."),
    ],
    "glycyrrhizin": [
        ("PMID:18779566", "Existing V3 source for CYP88D6 beta-amyrin 11-oxidation."),
        ("PMID:22128119", "Existing V3 source for CYP72A154 C-30 oxidation context."),
        ("PMID:31095780", "Existing V3 source for the final UGT73P12 glycosylation context."),
    ],
    "sesamin": [
        ("PMID:16785429", "Existing V3 source for CYP81Q1 pinoresinol-to-sesamin transformations."),
    ],
    "berberine": [
        ("PMID:12732624", "Existing project source for Coptis CYP80B2/CYP719 natural berberine reactions."),
        ("PMID:27642289", "Existing project source contextualizing Coptis CYP80B2 and CYP719A1."),
    ],
    "mia_vindoline_catharanthine": [
        ("PMID:24108213", "Existing V3 source for tabersonine 16-hydroxylation."),
        ("PMID:25918424", "Existing project source for the tabersonine-to-vindoline seven-gene route context."),
    ],
    "indole_glucosinolate": [
        ("PMID:10681464", "Existing V3 source for CYP79B2 tryptophan-to-IAOx."),
        ("PMID:11805067", "Existing V3 source for CYP83B1 reaction context."),
        ("KEGG:M00370", "Existing V3 route-context identifier; not primary-edge proof."),
    ],
}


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


def table(rows: list[list[str]]) -> str:
    escaped = [[str(value).replace("|", "\\|").replace("\n", " ") for value in row] for row in rows]
    return "\n".join(
        ["| " + " | ".join(escaped[0]) + " |", "| " + " | ".join(["---"] * len(escaped[0])) + " |"]
        + ["| " + " | ".join(row) + " |" for row in escaped[1:]]
    )


def main() -> None:
    scope = json.loads((V3 / "SCOPE_FREEZE.json").read_text(encoding="utf-8"))
    core = read_tsv(V3 / "CORE_PATHWAY_COMPLETENESS_LEDGER.tsv")
    edges = read_tsv(V3 / "CORE_REFERENCE_EDGE_LEDGER.tsv")
    audit = {row["Pathway_ID"]: row for row in read_tsv(AUDIT / "SIX_PATHWAY_COMPLETENESS_AUDIT.tsv")}
    chemical_rows = read_tsv(CHEM)
    chemical_names = {row["Reference_Name"].lower() for row in chemical_rows}
    by_pathway: dict[str, list[dict[str, str]]] = defaultdict(list)
    for edge in edges:
        by_pathway[edge["pathway_id"]].append(edge)

    manifest_rows = []
    for p in core:
        for source_id, source_role in PATHWAY_SOURCE_CONTEXT[p["Pathway_ID"]]:
            manifest_rows.append(
                {
                    "Pathway_ID": p["Pathway_ID"],
                    "Source_ID": source_id,
                    "Role": source_role,
                    "Verification_State": "SOURCE_IDENTIFIER_RECORDED__EDGE_LOCATOR_REVIEW_STILL_REQUIRED",
                    "Use_Limitation": "Not by itself an acceptance decision for every pathway edge.",
                }
            )
    write_tsv(MANIFEST, manifest_rows)

    lines = [
        "# V3 · Six-pathway completeness acceptance report",
        "",
        "## Purpose and boundary",
        "",
        "This is a scope-frozen acceptance audit of the six preselected pathways. It does not add pathways, modify the frozen master, promote an Event, calculate coverage, run reaction ablation, or draw a complete pathway network. A pathway can remain `PARTIAL` or `FAIL`; a missing edge is never inferred from pathway plausibility.",
        "",
        "## Immutable input check",
        "",
        table([
            ["Item", "Result"],
            ["Core scope", ", ".join(scope["core_pathways"])],
            ["Frozen master SHA256", sha256(MASTER)],
            ["Scope freeze expected SHA256", scope["frozen_master_sha256"]],
            ["Master check", "PASS" if sha256(MASTER) == scope["frozen_master_sha256"] else "FAIL — STOP"],
            ["Coverage / ablation", "Not performed; prohibited before acceptance."],
        ]),
        "",
        "## Acceptance rule",
        "",
        "`PASS` requires a source-supported, directed start-to-end reference graph with named structural nodes, enzyme/CYP and species assignments, an edge-level evidence locator, and an Event mapping or an explicit unmapped determination for every CYP edge. `PARTIAL` means that evidence-backed segments exist but one or more requirements remain open. `FAIL` means no usable source-linked reference edge is present. PubChem records are structural support only and never close a reaction or enzyme claim.",
        "",
        "## Overall status",
        "",
        table([["Pathway", "Current outcome", "Current edges", "Mapped frozen Events", "Drawing / coverage"], *[
            [p["Pathway_Name"], audit[p["Pathway_ID"]]["Acceptance_Outcome"], audit[p["Pathway_ID"]]["Reference_Edges_Current"], audit[p["Pathway_ID"]]["Mapped_Frozen_Events_Current"], "N / N"]
            for p in core
        ]]),
        "",
        "No pathway currently passes. This is a valid audit outcome and prohibits formal coverage, ablation, and complete-network figures.",
    ]

    for p in core:
        pid = p["Pathway_ID"]
        path_edges = by_pathway.get(pid, [])
        current_audit = audit[pid]
        mapped = [edge for edge in path_edges if edge["Mapping_Decision"] == "ACCEPTED_FROZEN_EVENT"]
        reference_only = [edge for edge in path_edges if edge["Mapping_Decision"] != "ACCEPTED_FROZEN_EVENT"]
        node_names = sorted({value for edge in path_edges for value in (edge["substrate"], edge["product"])})
        structured = [name for name in node_names if name.lower() in chemical_names]
        lines += [
            "",
            f"## {p['Pathway_Name']} ({pid})",
            "",
            table([
                ["Field", "Audit result"],
                ["Representative species", p["Species"]],
                ["Declared boundary", f"{p['Start_Compound']} → {p['Final_Product']}"],
                ["Acceptance outcome", current_audit["Acceptance_Outcome"]],
                ["Carried reference edges", str(len(path_edges))],
                ["Mapped frozen Events", str(len(mapped))],
                ["Reference-only / unclosed edges", str(len(reference_only))],
                ["Carried nodes with archived PubChem response", f"{len(structured)}/{len(node_names)}"],
                ["Drawing / coverage / ablation", "N / N / N"],
            ]),
            "",
            "### Current edge register",
            "",
        ]
        if path_edges:
            lines += [table([["Step", "Substrate", "Product", "Enzyme", "CYP status", "Frozen Event", "Source", "Decision"], *[
                [edge["reference_step_id"], edge["substrate"], edge["product"], edge["enzyme_label"], "CYP" if edge["enzyme_label"].startswith("CYP") else "non-CYP/reference", edge["frozen_event_id"] or "—", edge["reference_source"], edge["Mapping_Decision"]]
                for edge in path_edges
            ]]), ""]
        else:
            lines += ["No source-linked reference edge has been entered.\n"]
        lines += [
            "### What is established in this audit",
            "",
            f"The ledger contains {len(mapped)} previously accepted frozen Event mapping(s) and {len(reference_only)} reference-only/non-CYP/unclosed edge(s). Structure responses are available for: {', '.join(structured) if structured else 'none of the carried nodes'}.",
            "",
            "### Open acceptance requirements",
            "",
            f"{current_audit['Specific_Gaps']}",
            "",
            "### Source traceability status",
            "",
            "The following identifiers have been retained in the source manifest as route context; they still require an edge-specific proposition-and-locator check before they close an acceptance requirement: " + "; ".join(source for source, _ in PATHWAY_SOURCE_CONTEXT[pid]) + ".",
        ]

    lines += [
        "",
        "## Required next action — constrained to the frozen scope",
        "",
        "For each of the six existing paths only: (1) bind each necessary directed edge to a reviewed source proposition and locator; (2) add a standardized structure only for a necessary currently-missing node; (3) record enzyme identity, CYP/non-CYP status and representative species; (4) reconcile each CYP edge against the frozen Event layer or state `UNMAPPED`; and (5) rerun the acceptance audit. Do not add a seventh pathway, substitute a backup pathway, derive a berberine route from sanguinarine M00945, or calculate coverage before a route meets the stated PASS rule.",
        "",
        "## Files generated with this report",
        "",
        "- `SIX_PATHWAY_SOURCE_TRACEABILITY_MANIFEST.tsv`: source identifiers and their allowed audit role.\n- `chemical_lookup/PUBCHEM_NODE_STRUCTURES.tsv`: raw-response-backed supporting structure ledger.\n- `acceptance_audit_current/SIX_PATHWAY_COMPLETENESS_AUDIT.tsv`: machine-readable status table.",
    ]
    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"report": str(OUT.relative_to(ROOT)), "source_manifest_rows": len(manifest_rows), "master_sha256": sha256(MASTER)}, ensure_ascii=False))


if __name__ == "__main__":
    main()
