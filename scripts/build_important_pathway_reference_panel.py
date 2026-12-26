#!/usr/bin/env python3
"""Create a source-scoped candidate panel for a complete-pathway coverage figure.

This is deliberately a *reference-panel builder*, not a coverage calculator.
It never labels a CYP step as missing unless the full external reference graph
for that pathway has been imported and independently reviewed.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
OUT = ROOT / "outputs/important_pathway_reference_panel_v1_20261203"

# References are source anchors for curation, not a claim that every route is
# complete.  Candidate status records precisely what remains to be frozen.
CANDIDATES = [
    ("paclitaxel", "Paclitaxel biosynthesis", "diterpenoid", "Taxus spp.", "geranylgeranyl diphosphate", "paclitaxel",
     "NEEDS_CURATED_MAIN_ROUTE", "https://pubmed.ncbi.nlm.nih.gov/15157877/; https://pubmed.ncbi.nlm.nih.gov/40696759/", r"CYP725A"),
    ("artemisinin", "Artemisinin biosynthesis", "sesquiterpenoid", "Artemisia annua", "farnesyl diphosphate", "artemisinin",
     "READY_FOR_REFERENCE_GRAPH_EXTRACTION", "https://pubmed.ncbi.nlm.nih.gov/16458889/", r"CYP71AV1"),
    ("glycyrrhizin", "Glycyrrhizin biosynthesis", "triterpenoid saponin", "Glycyrrhiza uralensis", "2,3-oxidosqualene", "glycyrrhizin",
     "READY_FOR_REFERENCE_GRAPH_EXTRACTION", "https://pubmed.ncbi.nlm.nih.gov/22128119/; https://pubmed.ncbi.nlm.nih.gov/31095780/", r"CYP88D6|CYP72A154"),
    ("tanshinone_iia", "Tanshinone IIA biosynthesis", "diterpenoid", "Salvia miltiorrhiza", "geranylgeranyl diphosphate", "tanshinone IIA",
     "NEEDS_SINGLE_ENDPOINT_AND_FULL_ROUTE", "https://pubmed.ncbi.nlm.nih.gov/26682704/; https://pubmed.ncbi.nlm.nih.gov/33514704/", r"CYP76AH3|CYP76AK1|CYP71D373|CYP71D375|CYP71D411"),
    ("ginsenoside_ppt", "Protopanaxatriol-type ginsenoside aglycone branch", "triterpenoid saponin", "Panax ginseng", "dammarenediol-II", "protopanaxatriol",
     "READY_FOR_REFERENCE_GRAPH_EXTRACTION", "https://pubmed.ncbi.nlm.nih.gov/22039120/; https://pubmed.ncbi.nlm.nih.gov/22875608/", r"CYP716A47|CYP716A53"),
    ("sesamin", "Sesamin biosynthesis", "lignan", "Sesamum indicum", "(+)-pinoresinol", "(+)-sesamin",
     "READY_FOR_REFERENCE_GRAPH_EXTRACTION", "https://pubmed.ncbi.nlm.nih.gov/16785429/", r"CYP81Q1|CYP81Q2"),
    ("luteolin", "Luteolin biosynthesis", "flavonoid", "species must be frozen", "L-phenylalanine", "luteolin",
     "NEEDS_SINGLE_SPECIES_AND_FULL_ROUTE", "CYP75B Event sources in frozen release; primary full-route source required", r"CYP73A|CYP75B"),
    ("isoflavonoid", "Isoflavonoid biosynthesis", "flavonoid", "legume species must be frozen", "L-phenylalanine", "isoflavone end product must be frozen",
     "NEEDS_SINGLE_SPECIES_AND_ENDPOINT", "https://pubmed.ncbi.nlm.nih.gov/10557230/; https://pubmed.ncbi.nlm.nih.gov/17452423/", r"CYP93C"),
    ("berberine", "Berberine biosynthesis", "benzylisoquinoline alkaloid", "Coptis japonica / species must be frozen", "L-tyrosine", "berberine",
     "NEEDS_CURATED_MAIN_ROUTE", "https://www.kegg.jp/module/M00945; https://pubmed.ncbi.nlm.nih.gov/42063854/", r"CYP80B1|CYP719A1"),
    ("brassinolide", "Brassinolide biosynthesis", "plant hormone", "Arabidopsis thaliana", "campesterol", "brassinolide",
     "READY_FOR_REFERENCE_GRAPH_EXTRACTION", "https://pubmed.ncbi.nlm.nih.gov/16024588/", r"CYP85A2|CYP85A1|CYP90B1|CYP90A1"),
]


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_tsv(path: Path, rows: list[dict]):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader(); writer.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with MASTER.open(encoding="utf-8-sig", newline="") as fh:
        master = list(csv.DictReader(fh, delimiter="\t"))
    panel, hits, actions = [], [], []
    for pathway_id, name, klass, species, start, end, status, sources, enzyme_pattern in CANDIDATES:
        selected = [r for r in master if re.search(enzyme_pattern, r["Enzyme_Standard_Name"], re.I)]
        panel.append({
            "pathway_id": pathway_id, "pathway_name": name, "natural_product_class": klass,
            "representative_species": species, "frozen_start": start, "frozen_end": end,
            "reference_graph_status": status, "reference_source_anchors": sources,
            "frozen_event_candidates": len(selected),
            "coverage_status": "NOT_EVALUABLE_PENDING_REFERENCE_GRAPH",
            "figure_status": "DO_NOT_DRAW_AS_COMPLETE_PATHWAY_YET" if status.startswith("NEEDS") else "REFERENCE_GRAPH_EXTRACTION_NEXT",
        })
        for r in selected:
            hits.append({
                "pathway_id": pathway_id, "candidate_reason": "CYP-name pattern only; not yet an accepted pathway-edge mapping",
                "linked_event_id": r["Linked_Event_IDs"], "enzyme": r["Enzyme_Standard_Name"],
                "species": r["Source_Organism"], "substrate": r["Substrate_Name"], "product": r["Product_Name"],
                "pmid": r["PMID"], "evidence_grade": r["Evidence_Policy_Grade"],
                "chemical_validation": r["Chemical_Validation_Status"], "disposition": r["Disposition"],
            })
        actions.append({
            "pathway_id": pathway_id, "next_curation_action": (
                "Extract a directed external reaction graph, including non-CYP steps, then map by chemical reaction and species."
            ), "do_not_do": "Do not label frozen candidates as collected pathway steps or infer uncollected steps before mapping review.",
            "completion_gate": "Start/end/representative species and every reference edge have a versioned source and curator decision."
        })
    write_tsv(OUT / "PATHWAY_CANDIDATE_PANEL.tsv", panel)
    write_tsv(OUT / "FROZEN_CYP_EVENT_CANDIDATES.tsv", hits)
    write_tsv(OUT / "NEXT_CURATION_ACTIONS.tsv", actions)
    summary = {"master_sha256": digest(MASTER), "pathway_candidates": len(panel),
               "frozen_event_candidates": len(hits), "coverage_claims": "none", "complete_pathways_drawn": 0}
    (OUT / "SUMMARY.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (OUT / "README.md").write_text(
        "# Important complete-pathway reference panel\n\n"
        "This is the required first layer for a future *Important biosynthetic pathways covered by PCYPCatDB* figure. "
        "It contains ten nominated routes, their source anchors, a declared scope status, and frozen CYP Event candidates. "
        "The candidate list is an enzyme-name retrieval aid only — it is not a pathway mapping and is not a coverage result.\n\n"
        "A pathway can be drawn as a complete PCYPCatDB coverage panel only after the external reference graph has been versioned: "
        "a frozen species/start/end, all directed reaction edges including non-CYP edges, one reference source per edge, and an accepted Event-to-edge mapping.\n",
        encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
