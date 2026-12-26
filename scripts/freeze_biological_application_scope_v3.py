#!/usr/bin/env python3
"""Freeze the evidence-bounded biological application scope for the manuscript.

No database, event, evidence tier, or pathway-acceptance value is edited.  This
creates a reporting/figure boundary after the V3 pathway audit determined that
only mapped plant CYP reaction fragments can be used as empirical examples.
"""
from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
V3 = ROOT / "outputs/core_biosynthetic_pathway_panel_v3_20261203"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
STRATA = V3 / "V3_FINAL_EVIDENCE_STRATIFICATION.tsv"
OUT_JSON = V3 / "BIOLOGICAL_APPLICATION_SCOPE_FREEZE.json"
OUT_MD = V3 / "BIOLOGICAL_APPLICATION_FIGURE_SCOPE.md"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main() -> None:
    strata = read_tsv(STRATA)
    layer_i = sum(int(row["Layer_I_Confirmed_Mapped_CYP_Edges"]) for row in strata)
    scope = {
        "version": "V3_APPLICATION_SCOPE_FREEZE",
        "frozen_master_sha256": sha256(MASTER),
        "empirical_domain": "Plant CYP biosynthetic contexts only",
        "permitted_empirical_content": {
            "layer_i_confirmed_frozen_event_mapped_cyp_transformations": layer_i,
            "layer_ii_source_supported_unclosed_relationships": 8,
            "layer_iii_unresolved_or_unmapped_items": 2,
        },
        "microbial_status": {
            "role": "database-design scope only",
            "permitted": ["conceptual data-model/context diagram", "future-extension statement"],
            "prohibited": [
                "microbial reaction fragment as a PCYPCatDB accepted event",
                "microbial pathway coverage calculation",
                "plant-versus-microbial coverage comparison",
                "microbial reaction ablation",
            ],
            "reason": "The candidate microbial records checked for this proposal are unassessed/pending or lack the required organism, CYP identity, structure, or formal event-admission fields.",
        },
        "prohibited_claims": [
            "six complete pathways reconstructed",
            "plant or cross-kingdom pathway coverage percentage",
            "reaction ablation or product-reachability result",
            "unreviewed microbial literature reaction represented as PCYPCatDB accepted data",
        ],
        "manuscript_application_claim": "PCYPCatDB captures experimentally supported CYP-catalyzed transformations across diverse plant biosynthetic contexts.",
    }
    OUT_JSON.write_text(json.dumps(scope, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    markdown = f"""# Biological application figure scope — V3 freeze

## Purpose

This document fixes the manuscript’s biological-application boundary after V3
pathway assessment. It is a figure/reporting constraint, not a data revision.

## Permitted empirical panel

**Panel A — Plant biosynthetic contexts.** Show the {layer_i} Layer I,
accepted-frozen-Event-mapped CYP transformations as discrete, evidence-anchored
substrate→product fragments. Each fragment may show the real 2D structures,
CYP name, species and Event_ID. It must not connect fragments into a continuous
pathway unless that connection independently meets the full V3 PASS rule.

**Panel B — Evidence stratification.** Show Layer I (9), Layer II (8) and
Layer III (2). Layer II must be visibly marked source-supported but not
edge-accepted; Layer III must remain unresolved/unmapped.

**Panel C — Cross-kingdom database scope.** A conceptual database design
diagram may show plant and microbial CYP as intended organismal domains. It
must not depict an unreviewed microbial reaction as an accepted PCYPCatDB
Event or report microbial coverage.

## Explicit exclusions

- No complete-network figure for any of the six V3 routes.
- No pathway, branch, plant–microbial, or overall coverage percentage.
- No reaction-ablation or product-reachability calculation.
- No microbial candidate route in the empirical result panel.

## Interpretation allowed in the manuscript

> PCYPCatDB captures experimentally supported CYP-catalyzed transformations
> across diverse plant biosynthetic contexts.

This scope does not support a claim that PCYPCatDB has reconstructed complete
plant biosynthetic pathways, nor that it has empirically validated microbial
pathway coverage.

## Integrity check

Frozen master SHA256: `{scope['frozen_master_sha256']}`
"""
    OUT_MD.write_text(markdown, encoding="utf-8")
    print(json.dumps({"layer_i": layer_i, "master_sha256": scope["frozen_master_sha256"]}, ensure_ascii=False))


if __name__ == "__main__":
    main()
