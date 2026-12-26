#!/usr/bin/env python3
"""
Export PCYPCatDB SSOT into modular TSV release (7 modules + mapping + benchmark).

Replaces monolithic flat-table growth with normalized tables:
  literature / enzyme / compound / reaction_event / assay / evidence /
  reaction_mapping / benchmark

Usage:
  python scripts/export_pcypcatdb_modules.py
  python scripts/export_pcypcatdb_modules.py --input output/provenance/PCYPCatDB_provenance_v3.csv
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shutil
import sys
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

DEFAULT_INPUT = ROOT / "output/provenance/PCYPCatDB_provenance_v3.csv"
DEFAULT_OUT = ROOT / "output/releases/PCYPCatDB_modular"

_PMID_RE = re.compile(r"PMID:(\d{6,9})", re.I)
_DOI_RE = re.compile(r"DOI:([^\s;]+)", re.I)


def _clean(v: object) -> str:
    return ("" if v is None else str(v)).strip()


def _row_id(row: dict) -> str:
    return _clean(row.get("记录ID") or row.get("record_id"))


def _pmid(row: dict) -> str:
    p = _clean(row.get("PubMed_ID") or row.get("PMID"))
    if p:
        return p
    m = _PMID_RE.search(_clean(row.get("文献ID")))
    return m.group(1) if m else ""


def _doi(row: dict) -> str:
    d = _clean(row.get("DOI"))
    if d:
        return d
    m = _DOI_RE.search(_clean(row.get("文献ID")))
    return m.group(1).replace("_", "/") if m else ""


def _norm_sequence(raw: str) -> str:
    raw = _clean(raw)
    if not raw:
        return ""
    parts = []
    for line in raw.replace("\r", "").split("\n"):
        s = line.strip()
        if not s or s.startswith(">"):
            continue
        parts.append(re.sub(r"[^A-Za-z*]", "", s).upper())
    return "".join(parts)


def read_ssot(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore", delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def build_modules(rows: list[dict[str, str]]) -> dict[str, list[dict]]:
    from compound_chem_enrich import compound_id_from_smiles, enrich_compound_from_smiles, sequence_hash

    lit_by_key: dict[str, dict] = {}
    enz_by_key: dict[str, dict] = {}
    cmp_by_id: dict[str, dict] = {}
    literature_rows: list[dict] = []
    enzyme_rows: list[dict] = []
    compound_rows: list[dict] = []
    reaction_rows: list[dict] = []
    assay_rows: list[dict] = []
    evidence_rows: list[dict] = []
    mapping_rows: list[dict] = []
    benchmark_rows: list[dict] = []

    for row in rows:
        event_id = _row_id(row)
        if not event_id:
            continue

        pmid = _pmid(row)
        doi = _doi(row)
        lit_key = pmid or doi or hashlib.sha256(_clean(row.get("文献标题")).encode()).hexdigest()[:12]
        lit_id = f"LIT_{lit_key}" if pmid or doi else f"LIT_H{lit_key}"
        if lit_id not in lit_by_key:
            lit_by_key[lit_id] = {
                "literature_id": lit_id,
                "pmid": pmid,
                "doi": doi,
                "title": _clean(row.get("文献标题")),
                "authors": "",
                "journal": "",
                "year": "",
                "source_pdf": _clean(row.get("source_file")),
            }
            literature_rows.append(lit_by_key[lit_id])

        seq = _norm_sequence(row.get("enzyme_fasta") or "")
        gene = _clean(row.get("基因") or row.get("酶"))
        species = _clean(row.get("accepted_organism_name") or row.get("source_organism"))
        enz_key = sequence_hash(seq) or f"{gene}|{species}|{_clean(row.get('uniprot_accession'))}"
        enz_id = f"PCYP_ENZ_{hashlib.sha256(enz_key.encode()).hexdigest()[:10]}"
        if enz_id not in enz_by_key:
            enz_by_key[enz_id] = {
                "enzyme_id": enz_id,
                "gene_name": gene,
                "cyp_name_standardized": gene,
                "cyp_family": _clean(row.get("cyp_family")),
                "uniprot_accession": _clean(row.get("uniprot_accession")),
                "genbank_accession": _clean(row.get("genbank_id")),
                "sequence_accession": _clean(row.get("sequence_accession")),
                "ncbi_taxid": _clean(row.get("ncbi_taxid")),
                "species": species,
                "protein_sequence": seq,
                "sequence_hash": sequence_hash(seq),
                "sequence_length": str(len(seq)) if seq else "",
                "sequence_available": _clean(row.get("sequence_available")),
            }
            enzyme_rows.append(enz_by_key[enz_id])

        sub_smi = _clean(row.get("substrate_smiles"))
        prod_smi = _clean(row.get("product_smiles"))
        sub_id = compound_id_from_smiles(sub_smi) if sub_smi else ""
        prod_id = compound_id_from_smiles(prod_smi) if prod_smi else ""

        for cid, name, smi, iso_key in (
            (sub_id, _clean(row.get("底物")), sub_smi, "substrate_smiles_isomeric"),
            (prod_id, _clean(row.get("产物")), prod_smi, "product_smiles_isomeric"),
        ):
            if not cid or cid in cmp_by_id:
                continue
            info = enrich_compound_from_smiles(smi) if smi else {}
            cmp_by_id[cid] = {
                "compound_id": cid,
                "preferred_name": name,
                "synonyms": "",
                "canonical_smiles": info.get("canonical_smiles") or smi,
                "isomeric_smiles": _clean(row.get(iso_key)) or info.get("isomeric_smiles") or smi,
                "inchikey": info.get("inchikey", ""),
                "inchi": info.get("inchi", ""),
                "molecular_formula": info.get("molecular_formula", ""),
                "exact_mass": info.get("exact_mass") or _clean(row.get("substrate_exact_mass") if cid == sub_id else row.get("product_exact_mass")),
                "molecular_weight": info.get("molecular_weight", ""),
                "formal_charge": info.get("formal_charge", ""),
                "heavy_atom_count": info.get("heavy_atom_count", ""),
                "murcko_scaffold": info.get("murcko_scaffold", ""),
                "scaffold_id": "",
                "stereochemistry_status": info.get("stereochemistry_status", ""),
                "pubchem_cid": "",
                "chebi_id": "",
            }
            compound_rows.append(cmp_by_id[cid])

        sub_mass = _clean(row.get("substrate_exact_mass"))
        prod_mass = _clean(row.get("product_exact_mass"))
        delta_mass = _clean(row.get("mass_delta_da"))
        if not delta_mass and sub_mass and prod_mass:
            try:
                delta_mass = f"{float(prod_mass) - float(sub_mass):.4f}"
            except ValueError:
                pass

        c_s = _clean(row.get("mcs_coverage_sub"))
        c_p = _clean(row.get("mcs_coverage_prod"))
        mcs_cov = ""
        if c_s and c_p:
            try:
                mcs_cov = f"{min(float(c_s), float(c_p)):.4f}"
            except ValueError:
                mcs_cov = c_s

        sub_scaffold = enrich_compound_from_smiles(sub_smi).get("murcko_scaffold", "") if sub_smi else ""
        prod_scaffold = enrich_compound_from_smiles(prod_smi).get("murcko_scaffold", "") if prod_smi else ""
        scaffold_changed = ""
        if sub_scaffold and prod_scaffold:
            scaffold_changed = "Y" if sub_scaffold != prod_scaffold else "N"

        reaction_rows.append(
            {
                "event_id": event_id,
                "literature_id": lit_id,
                "enzyme_id": enz_id,
                "substrate_id": sub_id,
                "product_id": prod_id,
                "reaction_type": _clean(row.get("reaction_type")),
                "reaction_class": _clean(row.get("reaction_type")),
                "catalytic_mechanism": _clean(row.get("catalytic_mechanism")),
                "data_tier": _clean(row.get("data_tier")),
                "gold_tier_legacy": _clean(row.get("gold_tier")),
                "display_status": _clean(row.get("display_status")),
                "delta_formula": _clean(row.get("formula_delta")),
                "delta_exact_mass": delta_mass,
                "substrate_exact_mass": sub_mass,
                "product_exact_mass": prod_mass,
                "mass_check": _clean(row.get("mass_check")),
                "mass_rule": _clean(row.get("mass_rule")),
                "mcs_heavy_atoms": _clean(row.get("mcs_atoms")),
                "substrate_mcs_coverage": c_s,
                "product_mcs_coverage": c_p,
                "mcs_coverage_min": mcs_cov,
                "substrate_scaffold": sub_scaffold,
                "product_scaffold": prod_scaffold,
                "scaffold_changed": scaffold_changed,
                "chem_consistency_status": _clean(row.get("chem_consistency_status")),
                "chem_consistency_note": _clean(row.get("chem_consistency_note")),
            }
        )

        assay_rows.append(
            {
                "event_id": event_id,
                "evidence_type": _clean(row.get("evidence_type")),
                "curated_evidence_type": _clean(row.get("curated_evidence_type")),
                "assay_system": _clean(row.get("evidence_type")),
                "expression_host": "",
                "cofactor": _clean(row.get("cofactor")),
                "redox_partner": _clean(row.get("cofactor")),
                "electron_donor": "NADPH" if "NADPH" in _clean(row.get("cofactor")).upper() else "",
                "catalytic_polarity": _clean(row.get("catalytic_polarity")),
                "confidence": _clean(row.get("confidence")),
            }
        )

        evidence_rows.append(
            {
                "event_id": event_id,
                "evidence_id": f"EV_{event_id}",
                "evidence_span": _clean(row.get("evidence_span") or row.get("supporting_sentence")),
                "evidence_start": _clean(row.get("evidence_start")),
                "evidence_end": _clean(row.get("evidence_end")),
                "section_name": _clean(row.get("section_name") or row.get("text_section")),
                "span_match_method": _clean(row.get("span_match_method")),
                "evidence_score": _clean(row.get("evidence_score")),
                "evidence_status": _clean(row.get("evidence_status")),
                "provenance_status": _clean(row.get("provenance_status")),
                "supporting_sentence": _clean(row.get("supporting_sentence")),
                "quote_hint": _clean(row.get("quote_hint")),
                "gold_evidence_class": _clean(row.get("gold_evidence_class")),
                "evidence_level_code": _clean(row.get("evidence_level_code")),
            }
        )

        rc_conflict = _clean(row.get("rc_is_conflict")).lower() in ("1", "true", "yes")
        rc_method = _clean(row.get("rc_mapping_method"))
        rc_consensus = "TRUE" if rc_method and not rc_conflict and _clean(row.get("rc_label_complete")).upper() == "Y" else (
            "FALSE" if rc_conflict else ""
        )
        mapping_rows.append(
            {
                "event_id": event_id,
                "rc_id": f"RC_{event_id}",
                "sub_atom_idx": _clean(row.get("sub_atom_idx")),
                "prod_atom_idx": _clean(row.get("prod_atom_idx")),
                "changed_bonds": _clean(row.get("rc_changed_bonds")),
                "changed_atoms_count": _clean(row.get("chem_changed_atoms")),
                "changed_bonds_count": _clean(row.get("chem_changed_bonds")),
                "rc_mapping_method": rc_method,
                "rc_is_conflict": "Y" if rc_conflict else "N",
                "rc_label_complete": _clean(row.get("rc_label_complete")),
                "rc_consensus": rc_consensus,
                "rc_confidence": _clean(row.get("sequence_confidence")),
                "atom_mapped_reaction_smiles": "",
            }
        )

        benchmark_rows.append(
            {
                "event_id": event_id,
                "ml_benchmark_eligible": _clean(row.get("ml_benchmark_eligible")),
                "gold_evidence_class": _clean(row.get("gold_evidence_class")),
                "evidence_level_code": _clean(row.get("evidence_level_code")),
                "sequence_available": _clean(row.get("sequence_available")),
                "gold_sequence_eligible": _clean(row.get("gold_sequence_eligible")),
                "rc_label_complete": _clean(row.get("rc_label_complete")),
                "chem_consistency_status": _clean(row.get("chem_consistency_status")),
                "data_tier": _clean(row.get("data_tier")),
                "split_random": "",
                "split_scaffold": "",
                "split_cold_substrate": "",
                "split_cold_enzyme": "",
                "split_cold_family": "",
            }
        )

    return {
        "literature": literature_rows,
        "enzyme": enzyme_rows,
        "compound": compound_rows,
        "reaction_event": reaction_rows,
        "assay": assay_rows,
        "evidence": evidence_rows,
        "reaction_mapping": mapping_rows,
        "benchmark": benchmark_rows,
    }


MODULE_FIELDS = {
    "literature": [
        "literature_id", "pmid", "doi", "title", "authors", "journal", "year", "source_pdf",
    ],
    "enzyme": [
        "enzyme_id", "gene_name", "cyp_name_standardized", "cyp_family",
        "uniprot_accession", "genbank_accession", "sequence_accession", "ncbi_taxid",
        "species", "protein_sequence", "sequence_hash", "sequence_length", "sequence_available",
    ],
    "compound": [
        "compound_id", "preferred_name", "synonyms", "canonical_smiles", "isomeric_smiles",
        "inchikey", "inchi", "molecular_formula", "exact_mass", "molecular_weight",
        "formal_charge", "heavy_atom_count", "murcko_scaffold", "scaffold_id",
        "stereochemistry_status", "pubchem_cid", "chebi_id",
    ],
    "reaction_event": [
        "event_id", "literature_id", "enzyme_id", "substrate_id", "product_id",
        "reaction_type", "reaction_class", "catalytic_mechanism",
        "data_tier", "gold_tier_legacy", "display_status",
        "delta_formula", "delta_exact_mass", "substrate_exact_mass", "product_exact_mass",
        "mass_check", "mass_rule",
        "mcs_heavy_atoms", "substrate_mcs_coverage", "product_mcs_coverage", "mcs_coverage_min",
        "substrate_scaffold", "product_scaffold", "scaffold_changed",
        "chem_consistency_status", "chem_consistency_note",
    ],
    "assay": [
        "event_id", "evidence_type", "curated_evidence_type", "assay_system",
        "expression_host", "cofactor", "redox_partner", "electron_donor",
        "catalytic_polarity", "confidence",
    ],
    "evidence": [
        "event_id", "evidence_id", "evidence_span", "evidence_start", "evidence_end",
        "section_name", "span_match_method", "evidence_score", "evidence_status",
        "provenance_status", "supporting_sentence", "quote_hint",
        "gold_evidence_class", "evidence_level_code",
    ],
    "reaction_mapping": [
        "event_id", "rc_id", "sub_atom_idx", "prod_atom_idx", "changed_bonds",
        "changed_atoms_count", "changed_bonds_count",
        "rc_mapping_method", "rc_is_conflict", "rc_label_complete",
        "rc_consensus", "rc_confidence", "atom_mapped_reaction_smiles",
    ],
    "benchmark": [
        "event_id", "ml_benchmark_eligible", "gold_evidence_class", "evidence_level_code",
        "sequence_available", "gold_sequence_eligible", "rc_label_complete",
        "chem_consistency_status", "data_tier",
        "split_random", "split_scaffold", "split_cold_substrate",
        "split_cold_enzyme", "split_cold_family",
    ],
}


def tier_audit(rows: list[dict]) -> dict:
    """Explain data_tier vs gold_tier vs mass_check vs chem_consistency."""
    data_tier = Counter(_clean(r.get("data_tier")) for r in rows)
    gold_tier = Counter(_clean(r.get("gold_tier")).lower() for r in rows)
    mass = Counter(_clean(r.get("mass_check")) for r in rows)
    chem = Counter(_clean(r.get("chem_consistency_status")) for r in rows)

    gold_data = [r for r in rows if _clean(r.get("data_tier")) == "Gold"]
    gold_tier_mass = [r for r in rows if _clean(r.get("gold_tier")).lower() == "gold"]

    overlap = sum(
        1 for r in rows
        if _clean(r.get("data_tier")) == "Gold" and _clean(r.get("gold_tier")).lower() == "gold"
    )
    data_gold_not_gt = sum(
        1 for r in rows
        if _clean(r.get("data_tier")) == "Gold" and _clean(r.get("gold_tier")).lower() != "gold"
    )
    gt_not_data_gold = sum(
        1 for r in rows
        if _clean(r.get("data_tier")) != "Gold" and _clean(r.get("gold_tier")).lower() == "gold"
    )

    return {
        "n_events": len(rows),
        "data_tier": dict(data_tier),
        "gold_tier": dict(gold_tier),
        "mass_check": dict(mass),
        "chem_consistency_status": dict(chem),
        "definitions": {
            "data_tier_Gold": "Latin binomial + In vitro/In vivo + dual SMILES + mass_check=pass (+ chem flags in note)",
            "gold_tier_gold": "Legacy ΔMass-pass label from mass validation pipeline (may predate full data_tier rules)",
            "mass_check_pass": "ΔMass matches relaxed CYP modification rules (NOT full chemical consistency)",
            "chem_consistency_PASS": "ΔFormula + MCS + local change heuristics (see reaction_chem_consistency.py)",
        },
        "cross_tab": {
            "data_tier_Gold_count": len(gold_data),
            "gold_tier_gold_count": len(gold_tier_mass),
            "both_Gold_and_gold_tier": overlap,
            "data_tier_Gold_but_not_gold_tier": data_gold_not_gt,
            "gold_tier_but_not_data_tier_Gold": gt_not_data_gold,
        },
        "recommended_public_figure": {
            "total_events": len(rows),
            "data_tier_Gold": data_tier.get("Gold", 0),
            "Gold_with_RC_complete": sum(1 for r in gold_data if _clean(r.get("rc_label_complete")).upper() == "Y"),
            "Gold_E_benchmark": sum(
                1 for r in rows
                if _clean(r.get("data_tier")) == "Gold"
                and _clean(r.get("ml_benchmark_eligible")).upper() == "Y"
            ),
        },
    }


def write_readme(out_dir: Path, audit: dict, modules: dict[str, list]) -> None:
    counts = {k: len(v) for k, v in modules.items()}
    text = f"""# PCYPCatDB Modular Release

Generated: {date.today().isoformat()}

## Architecture (7 core modules + external provenance)

```
Literature ──→ Reaction Event ←── Enzyme
                    │   │
              Substrate → Product (Compound)
                    │
         Assay / Evidence / Reaction Mapping
                    │
               ML Benchmark

External: Literature → Discovery → Staging → QC → SSOT
          (external_source.tsv — not auto-Gold)
```

## File counts

| Module | Rows |
|--------|-----:|
"""
    for name, n in counts.items():
        text += f"| `{name}.tsv` | {n} |\n"

    text += f"""
## Tier definitions (canonical)

- **data_tier=Gold** ({audit['cross_tab']['data_tier_Gold_count']}): curator evidence gate — valid plant species,
  In vitro/In vivo, dual SMILES, mass_check=pass.
- **gold_tier=gold** ({audit['cross_tab']['gold_tier_gold_count']}): legacy mass-validation flag; subset overlaps
  data_tier Gold ({audit['cross_tab']['both_Gold_and_gold_tier']} both).
- **chem_consistency_status**: structural QC (PASS/REVIEW/CONFLICT/FAIL) — separate from Gold membership.

## Public numbers (PUB-v2.1)

Use **data_tier=Gold** as the primary release tier. Do not equate gold_tier or mass_check alone with Gold.

See `tier_audit.json` for full cross-tabs.

## P0 fields in this release

1. enzyme_accession (uniprot / genbank / sequence_accession)
2. ncbi_taxid
3. substrate/product inchikey (compound.tsv)
4. molecular_formula, exact_mass
5. delta_formula, delta_exact_mass (reaction_event.tsv)
6. MCS coverage + chem_consistency (reaction_event.tsv)
7. RC fields (reaction_mapping.tsv)
8. evidence_type / assay (assay.tsv)

## Note

The legacy 22-column flat Excel is a **view** for humans; do not add columns there.
Extend modular TSVs instead.

After export, run ML enrichment:

```bash
python scripts/enrich_modular_ml_layer.py
```

Adds `substrate_event_group.tsv` and fills `benchmark.tsv` split columns from PUB-v2.1.
"""
    (out_dir / "README.md").write_text(text, encoding="utf-8")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    ap.add_argument("--output-dir", type=Path, default=DEFAULT_OUT)
    ap.add_argument(
        "--enrich-ml",
        action="store_true",
        help="After export, run ML layer enrichment (splits + substrate_event_group)",
    )
    args = ap.parse_args()

    rows = read_ssot(args.input)
    modules = build_modules(rows)
    audit = tier_audit(rows)

    out = args.output_dir
    for name, fields in MODULE_FIELDS.items():
        write_tsv(out / f"{name}.tsv", fields, modules[name])

    ext_src = ROOT / "output/releases/PCYPCatDB_modular/external_source.tsv"
    if ext_src.exists() and ext_src.resolve() != (out / "external_source.tsv").resolve():
        shutil.copy2(ext_src, out / "external_source.tsv")

    (out / "tier_audit.json").write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    write_readme(out, audit, modules)

    manifest = {
        "dataset": "PCYPCatDB_modular",
        "source": str(args.input),
        "generated": date.today().isoformat(),
        "n_events": len(rows),
        "modules": {k: len(v) for k, v in modules.items()},
        "tier_audit_summary": audit["cross_tab"],
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(manifest, indent=2, ensure_ascii=False))

    if args.enrich_ml:
        import importlib.util

        spec = importlib.util.spec_from_file_location(
            "enrich_modular_ml_layer", ROOT / "scripts/enrich_modular_ml_layer.py"
        )
        mod = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(mod)
        ml_stats = mod.enrich_benchmark(out)
        print("ML layer:", json.dumps(ml_stats, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
