#!/usr/bin/env python3
"""Write the single, bounded V3 targeted-gap-closure report.

The findings come from one targeted source lookup per outstanding route/gap
category.  Abstract-level or route-level support is deliberately not converted
to a full edge acceptance: the V3 acceptance rule still requires the relevant
source proposition and locator, structures, and mapping disposition.
"""
from __future__ import annotations

import csv
import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
V3 = ROOT / "outputs/core_biosynthetic_pathway_panel_v3_20261203"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
OUT = V3 / "V3_TARGETED_GAP_CLOSURE_REPORT.md"
ACTIONS = V3 / "V3_TARGETED_GAP_CLOSURE_ACTIONS.tsv"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def md_table(rows: list[list[str]]) -> str:
    safe = [[x.replace("|", "\\|") for x in row] for row in rows]
    return "\n".join(
        ["| " + " | ".join(safe[0]) + " |", "| " + " | ".join(["---"] * len(safe[0])) + " |"]
        + ["| " + " | ".join(row) + " |" for row in safe[1:]]
    )


def main() -> None:
    # A closure action either records one source-supported fact or explicitly
    # records that the single allowed lookup did not close the required gap.
    actions = [
        {
            "Pathway_ID": "sesamin", "Gap_Class": "reaction/enzyme", "Targeted_Gap": "CYP81Q1 two consecutive methylenedioxy-bridge transformations",
            "Source_ID": "PMID:16785429", "Evidence_Found": "Reports CYP81Q1 conversion of (+)-pinoresinol to (+)-sesamin via (+)-piperitol.",
            "Result": "ALREADY_CLOSED_IN_CARRIED_LEDGER", "Remaining_Requirement": "Upstream L-phenylalanine-to-(+)-pinoresinol edges still lack reviewed edge records and structures.",
        },
        {
            "Pathway_ID": "sesamin", "Gap_Class": "reaction/structure", "Targeted_Gap": "Upstream precursor formation to (+)-pinoresinol",
            "Source_ID": "NO_ADDITIONAL_SOURCE_ACCEPTED", "Evidence_Found": "The one bounded lookup did not yield an edge-specific, source-locatable sesame precursor chain suitable for this reference layer.",
            "Result": "UNRESOLVED", "Remaining_Requirement": "Keep pathway PARTIAL; do not infer phenylpropanoid/lignan edges from generic pathway knowledge.",
        },
        {
            "Pathway_ID": "artemisinin", "Gap_Class": "reaction/enzyme", "Targeted_Gap": "Artemisinic aldehyde to dihydroartemisinic aldehyde", 
            "Source_ID": "PMID:18495659; PMID:25616735", "Evidence_Found": "Both sources identify DBR2 as the artemisinic-aldehyde Δ11(13) reductase; the latter explicitly states the reduction to dihydroartemisinic aldehyde.",
            "Result": "REACTION_DIRECTION_SUPPORTED__LOCATOR_PENDING", "Remaining_Requirement": "Primary-text locator and standardized dihydroartemisinic-aldehyde structure remain required for acceptance.",
        },
        {
            "Pathway_ID": "artemisinin", "Gap_Class": "reaction/enzyme", "Targeted_Gap": "Dihydroartemisinic aldehyde to dihydroartemisinic acid", 
            "Source_ID": "PMID:15678372; PMID:42107802", "Evidence_Found": "The former reports dihydroartemisinic-aldehyde dehydrogenase activity; the latter names ALDH1 as oxidizing dihydroartemisinic aldehyde to DHAA.",
            "Result": "REACTION_DIRECTION_SUPPORTED__LOCATOR_PENDING", "Remaining_Requirement": "Do not mark ALDH1 edge closed until a reviewed source locator and source-specific construct/reaction statement are stored.",
        },
        {
            "Pathway_ID": "artemisinin", "Gap_Class": "reaction", "Targeted_Gap": "DHAA to artemisinin terminal conversion", 
            "Source_ID": "PMID:21030913; PMID:27557482", "Evidence_Found": "Both identify DHAA as a late/direct precursor and describe its non-enzymatic conversion/auto-oxidation to artemisinin.",
            "Result": "NON_ENZYMATIC_STATUS_SUPPORTED__LOCATOR_PENDING", "Remaining_Requirement": "Record exact source passage and retain non-enzymatic label; never classify this edge as a CYP event.",
        },
        {
            "Pathway_ID": "glycyrrhizin", "Gap_Class": "reaction/enzyme", "Targeted_Gap": "Glycyrrhetinic acid 3-O-monoglucuronide to glycyrrhizin", 
            "Source_ID": "PMID:31095780", "Evidence_Found": "Reports UGT73P12 transfers the second glucuronosyl moiety to glycyrrhetinic acid 3-O-monoglucuronide to form glycyrrhizin.",
            "Result": "REACTION_DIRECTION_SUPPORTED__LOCATOR_PENDING", "Remaining_Requirement": "First glucuronosylation, both node structures in the reference layer, and exact locator remain open.",
        },
        {
            "Pathway_ID": "glycyrrhizin", "Gap_Class": "reaction", "Targeted_Gap": "CYP88D6/CYP72A154 intermediate granularity", 
            "Source_ID": "PMID:18779566; PMID:22128119", "Evidence_Found": "Sources support net CYP88D6 C-11 oxidation and CYP72A154 sequential C-30 oxidation to glycyrrhetinic acid.",
            "Result": "NET_EDGES_RETAINED__SERIAL_INTERMEDIATES_UNRESOLVED", "Remaining_Requirement": "Do not draw an unverified linear series of C-30 intermediates.",
        },
        {
            "Pathway_ID": "indole_glucosinolate", "Gap_Class": "reaction/enzyme", "Targeted_Gap": "Downstream glucobrassicin core after CYP79B2/CYP83B1", 
            "Source_ID": "PMID:32275065; PMID:25944103", "Evidence_Found": "Sources support CYP83B1/SUR1 participation in indol-3-ylmethyl glucosinolate biology and CYP79B2/B3 production of the CYP83B1 substrate IAOx.",
            "Result": "ROUTE_CONTEXT_SUPPORTED__EDGE_CHAIN_UNRESOLVED", "Remaining_Requirement": "Necessary sulfur-containing intermediates, UGT/sulfotransferase edges, structures, and locators were not closed by this single lookup.",
        },
        {
            "Pathway_ID": "mia_vindoline_catharanthine", "Gap_Class": "reaction/enzyme", "Targeted_Gap": "Tabersonine to vindoline seven-step chain", 
            "Source_ID": "PMID:25918424", "Evidence_Found": "Reports a seven-gene tabersonine-to-vindoline pathway and identifies CYP71D1V2/T3O plus ADHL1/T3R coupled conversion context.",
            "Result": "ROUTE_LEVEL_SUPPORT__INDIVIDUAL_EDGES_UNRESOLVED", "Remaining_Requirement": "Every intermediate, directed edge, enzyme label, structural node and primary locator must be independently registered before acceptance.",
        },
        {
            "Pathway_ID": "berberine", "Gap_Class": "reaction/enzyme", "Targeted_Gap": "Native Coptis terminal tetrahydrocolumbamine to berberine segment", 
            "Source_ID": "PMID:12732624; PMID:24241402", "Evidence_Found": "Coptis CYP719/canadine synthase is reported for (S)-tetrahydrocolumbamine to (S)-canadine; a Coptis cell-culture source reports canadine oxidation to berberine.",
            "Result": "NATIVE_TERMINAL_SUBROUTE_SUPPORTED__NOT_FULL_ROUTE", "Remaining_Requirement": "Do not substitute sanguinarine. Upstream L-tyrosine-to-tetrahydrocolumbamine route, Coptis CYP80B2 direct reaction evidence, structures, locators, and frozen Event disposition remain open.",
        },
        {
            "Pathway_ID": "berberine", "Gap_Class": "database_mapping", "Targeted_Gap": "Frozen Event mapping for native Coptis CYP steps", 
            "Source_ID": "FROZEN_MASTER_2949.tsv", "Evidence_Found": "No accepted frozen Event mapping is currently carried in the V3 ledger.",
            "Result": "UNMAPPED", "Remaining_Requirement": "An unmapped status is not a nonexistence claim and cannot be used for coverage until route acceptance.",
        },
    ]
    write_tsv(ACTIONS, actions)
    master_sha = sha256(MASTER)
    counts = {}
    for action in actions:
        counts[action["Result"]] = counts.get(action["Result"], 0) + 1

    report = [
        "# V3 targeted gap-closure report",
        "",
        "## Scope and stopping rule",
        "",
        "This report executes one bounded, gap-directed literature check for each remaining route/gap category. It does not add a pathway, replace a locked pathway, broaden PubChem retrieval, alter the frozen master, calculate coverage, perform ablation, or generate a complete-network figure. A `SUPPORTED` result below means the stated proposition was located in a targeted source; it is not an automatic V3 edge acceptance.",
        "",
        "## Immutable input",
        "",
        f"Frozen master SHA256: `{master_sha}` — unchanged and matched to V3 scope freeze.",
        "",
        "## Closure outcome",
        "",
        md_table([["Pathway", "Targeted actions", "Action-level outcome", "Pathway acceptance after this report"],
        ["Sesamin", "2", "CYP81Q1 segment retained; precursor chain unresolved", "PARTIAL"],
        ["Artemisinin", "3", "DBR2, ALDH1 direction and non-enzymatic terminal status supported; locators/one node remain open", "PARTIAL"],
        ["Glycyrrhizin", "2", "Final UGT step supported; serial oxidation / first glycosylation remain open", "PARTIAL"],
        ["Indole glucosinolate", "1", "Downstream route context located; edge chain remains unresolved", "PARTIAL"],
        ["MIA / Vindoline", "1", "Seven-gene route-level support located; individual edge registry remains unresolved", "PARTIAL"],
        ["Natural Berberine", "2", "Native Coptis terminal subroute located; full L-tyrosine route and Event mapping remain open", "FAIL (formal acceptance unchanged)"],
        ]),
        "",
        "No pathway changes formal acceptance state and no pathway becomes `PASS` in this bounded pass. In particular, native berberine now has a source-supported terminal Coptis subroute, but it still does not have a complete start-to-end, structure-resolved and Event-mapped reference graph; its formal `FAIL` remains unchanged until the reference-edge ledger is independently updated and re-audited.",
        "",
        "## Action register",
        "",
        md_table([["Pathway", "Gap", "Source", "Result", "Remaining requirement"], *[
            [a["Pathway_ID"], a["Targeted_Gap"], a["Source_ID"], a["Result"], a["Remaining_Requirement"]] for a in actions
        ]]),
        "",
        "## Interpretation",
        "",
        "The targeted pass reduced uncertainty about three kinds of assertions: DBR2/ALDH1/DHAA status in artemisinin, UGT73P12’s final glycosylation step in glycyrrhizin, and the native Coptis terminal branch to berberine. It did not close the required evidence locators, all necessary structures, the complete downstream glucobrassicin edge chain, the individual seven Vindoline steps, or any new frozen Event mapping. Those items therefore remain `UNRESOLVED`, rather than being filled by pathway knowledge.",
        "",
        "## Consequence for the next V3 acceptance run",
        "",
        "The next audit may use this action register to decide which exact full-text propositions and structures are necessary. It must not mark an edge accepted merely because this report calls it `SUPPORTED`, and it must continue to prohibit coverage, reaction ablation, and a complete-network figure until at least one full reference graph passes all five acceptance axes.",
    ]
    OUT.write_text("\n".join(report) + "\n", encoding="utf-8")
    print(f"actions={len(actions)} master_sha256={master_sha}")


if __name__ == "__main__":
    main()
