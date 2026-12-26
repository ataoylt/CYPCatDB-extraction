"""
四维网状分类：为反应宽表打上 Taxonomy / Chemical / Mechanism / Data Tier 标签。
"""

from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

from chemical_classify import classify_compound
from data_tier import assign_data_tier, catalytic_mechanism_label
from taxonomy_classify import classify_taxonomy

from reaction_chem_consistency import CHEM_CONSISTENCY_COLS, validate_chem_consistency_row

CLASSIFY_EXTRA_COLS = (
    "catalytic_polarity",
    "review_flag",
    "taxonomy_genus",
    "taxonomy_species",
    "taxonomy_family",
    "taxonomy_family_zh",
    "ncbi_taxid",
    "cyp_family",
    "is_valid_plant_organism",
    "substrate_metabolic_class",
    "substrate_chemical_ontology",
    "product_metabolic_class",
    "product_chemical_ontology",
    "substrate_exact_mass",
    "product_exact_mass",
    "catalytic_mechanism",
    *CHEM_CONSISTENCY_COLS,
    "data_tier",
    "data_tier_note",
    "display_status",
)


def classify_reaction_row(row: dict[str, str], *, repo_root: Path) -> dict[str, str]:
    from atypical_p450 import apply_atypical_p450_routing
    from literature_error import annotate_literature_errors
    from organism_validate import salvage_organism_from_context

    row = dict(row)
    row = annotate_literature_errors(row)
    row["source_organism"] = salvage_organism_from_context(
        row.get("source_organism"),
        ai_notes=row.get("ai_notes") or "",
        literature_title=row.get("文献标题") or "",
    )
    row = apply_atypical_p450_routing(row)

    gene = (row.get("基因") or row.get("酶") or "").strip()
    tax = classify_taxonomy(row.get("source_organism"), gene, repo_root=repo_root)
    sub_chem = classify_compound(row.get("底物"), row.get("substrate_smiles"))
    prod_chem = classify_compound(row.get("产物"), row.get("product_smiles"))
    chem = validate_chem_consistency_row(row)
    row.update(chem)
    tier = assign_data_tier({**row, **tax})
    mech = catalytic_mechanism_label(row.get("mass_rule"), row.get("reaction_type"))

    out = dict(tax)
    out.update(
        {
            "source_organism": row.get("source_organism", ""),
            "enzyme_class": row.get("enzyme_class", ""),
            "non_cyp_warning": row.get("non_cyp_warning", ""),
            "mass_check": row.get("mass_check", ""),
            "mass_rule": row.get("mass_rule", ""),
            "mass_check_note": row.get("mass_check_note", ""),
            **chem,
            "catalytic_mechanism": row.get("catalytic_mechanism") or mech,
            "substrate_metabolic_class": sub_chem["metabolic_class"],
            "substrate_chemical_ontology": sub_chem["chemical_ontology"],
            "product_metabolic_class": prod_chem["metabolic_class"],
            "product_chemical_ontology": prod_chem["chemical_ontology"],
            "substrate_exact_mass": sub_chem["exact_mass"],
            "product_exact_mass": prod_chem["exact_mass"],
            **tier,
        }
    )
    return out


def run_classify_pipeline(
    repo_root: Path,
    *,
    input_csv: Path | None = None,
    output_csv: Path | None = None,
) -> tuple[Path, dict[str, int]]:
    import os

    raw = (os.environ.get("P450_CLASSIFY_INPUT") or "").strip()
    if input_csv is not None:
        inp = input_csv
    elif raw:
        p = Path(raw).expanduser()
        inp = p if p.is_absolute() else (repo_root / p)
    else:
        latest = repo_root / "output" / "reactions_enriched_latest.csv"
        validated = repo_root / "output" / "reactions_mass_validated.csv"
        inp = validated if validated.is_file() else latest

    out = output_csv or inp
    rows = list(csv.DictReader(inp.open(encoding="utf-8-sig")))

    stats: Counter[str] = Counter()
    for row in rows:
        tags = classify_reaction_row(row, repo_root=repo_root)
        row.update(tags)
        stats[tags.get("data_tier", "?")] += 1

    fields = list(rows[0].keys()) if rows else []
    for col in CLASSIFY_EXTRA_COLS:
        if col not in fields:
            fields.append(col)

    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    summary = repo_root / "output" / "reaction_classify_summary.txt"
    lines = [f"input={inp.name}", f"rows={len(rows)}", f"output={out.name}"]
    for tier, n in stats.most_common():
        lines.append(f"tier_{tier}={n}")
    summary.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(f"四维分类完成：{len(rows)} 行 → {out.resolve()}")
    print(f"data_tier 分布: {dict(stats)}")
    print(f"汇总 → {summary.resolve()}")
    return out, dict(stats)
