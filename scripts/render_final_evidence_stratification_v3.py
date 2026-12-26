#!/usr/bin/env python3
"""Freeze the V3 gap-closure stage and render evidence stratification.

This is a reporting-layer operation.  It never changes the frozen master,
reference-edge ledger, Event mappings, coverage denominators, or acceptance
outcomes.  It explicitly distinguishes confirmed mapped CYP transformations
from source-supported but not edge-accepted relationships and unresolved gaps.
"""
from __future__ import annotations

import csv
import hashlib
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
V3 = ROOT / "outputs/core_biosynthetic_pathway_panel_v3_20261203"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
EDGES = V3 / "CORE_REFERENCE_EDGE_LEDGER.tsv"
ACTIONS = V3 / "V3_TARGETED_GAP_CLOSURE_ACTIONS.tsv"
AUDIT = V3 / "acceptance_audit_current/SIX_PATHWAY_COMPLETENESS_AUDIT.tsv"
OUT_TSV = V3 / "V3_FINAL_EVIDENCE_STRATIFICATION.tsv"
OUT_MD = V3 / "V3_FINAL_EVIDENCE_STRATIFICATION_REPORT.md"
FREEZE_NOTE = V3 / "V3_GAP_CLOSURE_STOP.json"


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


def md_table(rows: list[list[str]]) -> str:
    escaped = [[str(v).replace("|", "\\|") for v in row] for row in rows]
    return "\n".join(
        ["| " + " | ".join(escaped[0]) + " |", "| " + " | ".join(["---"] * len(escaped[0])) + " |"]
        + ["| " + " | ".join(row) + " |" for row in escaped[1:]]
    )


def main() -> None:
    edges = read_tsv(EDGES)
    actions = read_tsv(ACTIONS)
    audit = {r["Pathway_ID"]: r for r in read_tsv(AUDIT)}
    accepted = defaultdict(list)
    for edge in edges:
        if edge["Mapping_Decision"] == "ACCEPTED_FROZEN_EVENT":
            accepted[edge["pathway_id"]].append(edge)
    actions_by = defaultdict(list)
    for action in actions:
        actions_by[action["Pathway_ID"]].append(action)

    pathway_order = ["artemisinin", "glycyrrhizin", "sesamin", "berberine", "mia_vindoline_catharanthine", "indole_glucosinolate"]
    display = {
        "artemisinin": "Artemisinin",
        "glycyrrhizin": "Glycyrrhizin",
        "sesamin": "Sesamin",
        "berberine": "Natural Berberine",
        "mia_vindoline_catharanthine": "MIA / Vindoline",
        "indole_glucosinolate": "Glucobrassicin",
    }
    layer_ii = {
        "REACTION_DIRECTION_SUPPORTED__LOCATOR_PENDING",
        "NON_ENZYMATIC_STATUS_SUPPORTED__LOCATOR_PENDING",
        "NATIVE_TERMINAL_SUBROUTE_SUPPORTED__NOT_FULL_ROUTE",
        "ROUTE_CONTEXT_SUPPORTED__EDGE_CHAIN_UNRESOLVED",
        "ROUTE_LEVEL_SUPPORT__INDIVIDUAL_EDGES_UNRESOLVED",
        "NET_EDGES_RETAINED__SERIAL_INTERMEDIATES_UNRESOLVED",
    }
    rows = []
    for pid in pathway_order:
        accepted_edges = accepted[pid]
        action_rows = actions_by[pid]
        supported = [a for a in action_rows if a["Result"] in layer_ii]
        unresolved = [a for a in action_rows if a["Result"] in {"UNRESOLVED", "UNMAPPED"}]
        already = [a for a in action_rows if a["Result"] == "ALREADY_CLOSED_IN_CARRIED_LEDGER"]
        rows.append({
            "Pathway_ID": pid,
            "Pathway_Name": display[pid],
            "Formal_Pathway_Acceptance": audit[pid]["Acceptance_Outcome"],
            "Layer_I_Confirmed_Mapped_CYP_Edges": str(len(accepted_edges)),
            "Layer_I_Event_IDs": "; ".join(edge["frozen_event_id"] for edge in accepted_edges) or "—",
            "Layer_II_Source_Supported_Not_Edge_Accepted": str(len(supported)),
            "Layer_II_Summary": "; ".join(a["Targeted_Gap"] for a in supported) or "—",
            "Layer_III_Unresolved_or_Unmapped": str(len(unresolved)),
            "Layer_III_Summary": "; ".join(a["Remaining_Requirement"] for a in unresolved) or "See formal acceptance gaps",
            "Existing_Confirmed_Segment_Rechecked": str(len(already)),
            "Permitted_Figure_Use": "EVIDENCE_STRATIFIED_FRAGMENT_ONLY" if accepted_edges else "NO_REACTION_FRAGMENT_UNTIL_EDGE_LEDGER_EXISTS",
            "Coverage_or_Ablation_Eligible": "N",
        })
    write_tsv(OUT_TSV, rows)
    summary = {
        "confirmed_mapped_cyp_edges": sum(int(r["Layer_I_Confirmed_Mapped_CYP_Edges"]) for r in rows),
        "source_supported_not_edge_accepted_actions": sum(int(r["Layer_II_Source_Supported_Not_Edge_Accepted"]) for r in rows),
        "unresolved_or_unmapped_actions": sum(int(r["Layer_III_Unresolved_or_Unmapped"]) for r in rows),
        "pass_pathways": sum(r["Formal_Pathway_Acceptance"] == "PASS" for r in rows),
        "partial_pathways": sum(r["Formal_Pathway_Acceptance"] == "PARTIAL" for r in rows),
        "fail_pathways": sum(r["Formal_Pathway_Acceptance"] == "FAIL" for r in rows),
        "frozen_master_sha256": sha256(MASTER),
    }
    import json
    FREEZE_NOTE.write_text(json.dumps({
        "v3_targeted_gap_closure": "COMPLETE_NO_FURTHER_UNBOUNDED_SEARCH",
        "formal_pathway_outcomes": {r["Pathway_ID"]: r["Formal_Pathway_Acceptance"] for r in rows},
        "prohibited_next_steps": ["additional pathway discovery", "coverage calculation", "reaction ablation", "complete-network figure"],
        **summary,
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# V3 final evidence stratification",
        "",
        "## Stage closure",
        "",
        "V3 targeted gap closure is complete. No further unbounded pathway or literature search is authorized under V3. The outcome is retained as evidence stratification, not converted into a requirement that all six routes pass.",
        "",
        "## Formal pathway acceptance",
        "",
        md_table([["Outcome", "Count"], ["PASS", str(summary["pass_pathways"])], ["PARTIAL", str(summary["partial_pathways"])], ["FAIL", str(summary["fail_pathways"])]]),
        "",
        "## Evidence layers",
        "",
        "- **Layer I — confirmed mapped CYP transformation:** a carried V3 edge linked to an accepted frozen Event. These are usable as evidence-stratified CYP reaction fragments, not as proof that an entire path is complete.\n- **Layer II — source-supported relationship, not accepted as an edge:** a bounded targeted source supports the stated route/reaction/enzyme relationship, but an edge-level locator, required structure, or Event disposition remains absent.\n- **Layer III — unresolved or unmapped:** the necessary relationship or Event mapping remains open. This is retained explicitly and cannot be used as an affirmative reaction claim.",
        "",
        "## Per-pathway stratification",
        "",
        md_table([["Pathway", "Formal outcome", "Layer I mapped CYP edges", "Layer II source-supported", "Layer III unresolved/unmapped", "Permitted use"], *[
            [r["Pathway_Name"], r["Formal_Pathway_Acceptance"], r["Layer_I_Confirmed_Mapped_CYP_Edges"], r["Layer_II_Source_Supported_Not_Edge_Accepted"], r["Layer_III_Unresolved_or_Unmapped"], r["Permitted_Figure_Use"]]
            for r in rows
        ]]),
        "",
        "## What can be used in the manuscript",
        "",
        f"The six fixed biological contexts contain **{summary['confirmed_mapped_cyp_edges']} confirmed, frozen-Event-mapped CYP transformations**. They support the bounded application claim: *PCYPCatDB captures experimentally supported CYP-catalyzed transformations across diverse plant biosynthetic contexts.* They do **not** support the stronger claim that PCYPCatDB reconstructs six complete plant pathways.",
        "",
        "A figure may depict Layer I as green evidence-anchored CYP fragments, Layer II as amber source-supported but unclosed relationships, and Layer III as explicit unresolved annotations. It must not use continuous arrows or a coverage denominator that implies a complete path. A complete chemical network, CYP coverage percentage, branch coverage and reaction ablation remain prohibited under V3.",
        "",
        "## Frozen-input check",
        "",
        f"Frozen master SHA256: `{summary['frozen_master_sha256']}`. The report and TSV are derived reporting products; the frozen master, core reference-edge ledger, Event layer and formal acceptance audit were not modified.",
    ]
    OUT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
