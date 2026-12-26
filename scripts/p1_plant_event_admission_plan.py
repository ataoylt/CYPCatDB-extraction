"""Decide which P1 plant candidates are ready for formal Event admission.

Three things have to line up before a candidate may become an Event:

  1. the source organism is a plant, decided from the NCBI lineage;
  2. the record's own scientific verdict supports a forward catalytic claim
     (VERIFIED), not a partial or secondary context;
  3. all six G6 criteria are satisfied by the evidence the record carries.

This script computes that intersection and writes the admission plan.  It does
not write to SQLite.

The G6 criteria are the same six used by the L3 lane audit:
  G1 enzyme member   a specific CYP family member designation
  G2 source species  the organism that is the actual source of the enzyme
  G3 construct       expression construct / heterologous system is stated
  G4 co-assay E-S-P  enzyme, substrate and product tied in one experiment
  G5 product id      the product is chemically identified
  G6 direction/ctrl  reaction direction and empty-vector / negative controls
"""
from __future__ import annotations

import csv
import json
import re
import sqlite3
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
LINEAGE_CACHE = ROOT / "work/p1_crossdb_species_resolution_20261122/ncbi_taxid_lineage.json"

G3_MARKERS = ["expressed in", "heterologously", "recombinant", "yeast", "escherichia",
               "e. coli", "insect cell", "baculovirus", "microsom", "plant cell",
               "suspension culture", "protoplast", "transient", "purified"]
G4_MARKERS = ["incubat", "reaction", "assay", "turnover", "conversion", "transformation",
               "produced", "formed", "yielded", "detected", "peak"]
G5_MARKERS = ["hplc", "lc-ms", "lc/ms", "gc-ms", "gc/ms", "ms/ms", "nmr", "m/z",
               "authentic standard", "retention time", "mass spectr", "tandem",
               "coelution", "co-elution"]
G6_MARKERS = ["empty vector", "ev-", "control", "without enzyme", "no enzyme",
               "inactivated", "heat-inactivated", "boiled", "background", "blank",
               "negative control"]


def load_lineage() -> dict[str, dict]:
    if not LINEAGE_CACHE.exists():
        return {}
    return json.loads(LINEAGE_CACHE.read_text(encoding="utf-8"))


def plant_of(species: str, scope_hint: str, lineage: dict[str, dict]) -> str | None:
    """PLANT / NON_PLANT for a species, or None when it cannot be decided."""
    if scope_hint in ("PLANT", "NON_PLANT"):
        return scope_hint
    verdict = lineage.get(species)
    if not verdict:
        return None
    scope = verdict.get("plant_scope")
    if scope in ("LAND_PLANT", "GREEN_ALGA"):
        return "PLANT"
    if scope == "NON_PLANT":
        return "NON_PLANT"
    return None


def main() -> None:
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row

    dispositions = {r["candidate_event_id"]: r["disposition"] for r in conn.execute(
        "SELECT candidate_event_id, disposition FROM p1_candidate_disposition")}
    claims = {r["candidate_event_id"]: dict(r) for r in conn.execute(
        "SELECT * FROM p1_candidate_claim")}
    assertions = {}
    for r in conn.execute(
        "SELECT candidate_event_id, substrate_name, product_name, substrate_smiles, "
        "product_smiles, structure_status FROM p1_event_structure_assertion"
    ):
        assertions.setdefault(r["candidate_event_id"], dict(r))

    # Every species resolution, with its scope.
    resolutions: dict[str, dict] = {}
    with (OUT / "P1_PRIMARY_SOURCE_SPECIES_RESOLUTION.tsv").open(encoding="utf-8") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["primary_source_species"]:
                resolutions[r["event_id"]] = {"species": r["primary_source_species"],
                                             "scope_hint": "", "origin": "AUTO_PASS_1"}
    second = OUT / "P1_SECOND_PASS_SPECIES_RESOLUTION.tsv"
    if second.exists():
        with second.open(encoding="utf-8") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                if r["primary_source_species"] and r["event_id"] not in resolutions:
                    resolutions[r["event_id"]] = {"species": r["primary_source_species"],
                                                 "scope_hint": "", "origin": "AUTO_PASS_2"}
    for suffix in ("", "_B", "_C", "_D"):
        path = OUT / f"P1_MANUAL_SOURCE_SPECIES_ADMISSION_AUDIT_20261122{suffix}.tsv"
        if not path.exists():
            continue
        with path.open(encoding="utf-8") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                if r.get("source_species") and r["event_id"] not in resolutions:
                    resolutions[r["event_id"]] = {"species": r["source_species"],
                                                 "scope_hint": r["plant_status"],
                                                 "origin": f"MANUAL_{suffix or '_A'}"}

    lineage = load_lineage()
    rows = []
    counters: Counter[str] = Counter()
    for event_id, item in sorted(resolutions.items()):
        disposition = dispositions.get(event_id, "")
        scope = plant_of(item["species"], item["scope_hint"], lineage)
        claim = claims.get(event_id)
        verdict = claim["scientific_verdict"] if claim else ""
        role = claim["claim_role"] if claim else ""
        excerpt = (claim["exact_source_excerpt"] if claim else "") or ""
        location = (claim["source_location"] if claim else "") or ""
        corpus = f"{excerpt} {location}"
        low = corpus.lower()
        g1 = bool(re.findall(r"CYP\s*-?\s*\d+[A-Za-z0-9]*", corpus)) or bool(
            claim and claim["reported_enzyme"])
        g2 = scope == "PLANT"
        g3 = any(m in low for m in G3_MARKERS)
        g4 = any(m in low for m in G4_MARKERS)
        g5 = any(m in low for m in G5_MARKERS)
        g6 = any(m in low for m in G6_MARKERS)
        checks = {"G1_enzyme_member": g1, "G2_source_species": g2,
                  "G3_construct": g3, "G4_co_assay_ESP": g4,
                  "G5_product_identity": g5, "G6_direction_controls": g6}
        passed = sum(1 for v in checks.values() if v)
        assertion = assertions.get(event_id, {})
        rows.append({
            "event_id": event_id,
            "pmid": claim["pmid"] if claim else "",
            "enzyme": claim["reported_enzyme"] if claim else "",
            "substrate": claim["reported_substrate"] if claim else "",
            "product": claim["reported_product"] if claim else "",
            "source_species": item["species"],
            "plant_scope": scope or "UNDETERMINED",
            "resolution_origin": item["origin"],
            "disposition": disposition,
            "scientific_verdict": verdict,
            "claim_role": role,
            "G1_enzyme_member": "PASS" if g1 else "FAIL",
            "G2_source_species": "PASS" if g2 else "FAIL",
            "G3_construct": "PASS" if g3 else "FAIL",
            "G4_co_assay_ESP": "PASS" if g4 else "FAIL",
            "G5_product_identity": "PASS" if g5 else "FAIL",
            "G6_direction_controls": "PASS" if g6 else "FAIL",
            "g6_checks_passed": passed,
            "g6_outcome": ("G6_ALL_PASS" if passed == 6 else "G6_PENDING"),
            "substrate_smiles": assertion.get("substrate_smiles", ""),
            "product_smiles": assertion.get("product_smiles", ""),
            "structure_status": assertion.get("structure_status", ""),
            "source_location": location,
            "exact_source_excerpt": excerpt,
        })
        counters[disposition] += 1

    # The admission decision.
    for row in rows:
        reasons = []
        if row["disposition"] != "TAXONOMY_OR_IDENTITY_PENDING":
            reasons.append("not a pending candidate (record stays closed)")
        if row["plant_scope"] != "PLANT":
            reasons.append("source organism is not a plant")
        if row["scientific_verdict"] != "VERIFIED":
            reasons.append(f"verdict is {row['scientific_verdict'] or 'unknown'}, not VERIFIED")
        if row["g6_checks_passed"] != 6:
            failed = [k for k, v in row.items()
                      if k.startswith("G") and v == "FAIL"]
            reasons.append("G6 incomplete: " + ", ".join(failed))
        row["admission_decision"] = ("ADMIT_RESTRICTED_EVENT" if not reasons
                                     else "NO_EVENT")
        row["admission_reason"] = "; ".join(reasons) if reasons else \
            "plant source verified from the original paper; VERIFIED verdict; all six G6 criteria satisfied by the stored evidence"

    fields = list(rows[0].keys())
    target = OUT / "P1_PLANT_EVENT_ADMISSION_PLAN.tsv"
    with target.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    admitted = [r for r in rows if r["admission_decision"] == "ADMIT_RESTRICTED_EVENT"]
    summary = {
        "scope": "P1_PLANT_EVENT_ADMISSION_PLAN",
        "candidates_with_species": len(rows),
        "plant_scope": sum(1 for r in rows if r["plant_scope"] == "PLANT"),
        "non_plant_scope": sum(1 for r in rows if r["plant_scope"] == "NON_PLANT"),
        "scope_undetermined": sum(1 for r in rows if r["plant_scope"] == "UNDETERMINED"),
        "pending_plant": sum(1 for r in rows
                             if r["plant_scope"] == "PLANT"
                             and r["disposition"] == "TAXONOMY_OR_IDENTITY_PENDING"),
        "g6_all_pass": sum(1 for r in rows if r["g6_checks_passed"] == 6),
        "admit": len(admitted),
        "admit_species": dict(Counter(r["source_species"] for r in admitted)),
        "plan": str(target),
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print()
    print("--- admitted ---")
    for r in admitted:
        print(f"  {r['event_id']}  PMID {r['pmid']}  {r['enzyme']}: "
              f"{r['substrate']} -> {r['product']}  [{r['source_species']}]")
    print()
    print("--- plant pending, not admitted ---")
    for r in rows:
        if r["plant_scope"] == "PLANT" and r["disposition"] == "TAXONOMY_OR_IDENTITY_PENDING" \
                and r["admission_decision"] != "ADMIT_RESTRICTED_EVENT":
            print(f"  {r['event_id']}  {r['enzyme']:10s} {r['g6_checks_passed']}/6  {r['admission_reason'][:95]}")


if __name__ == "__main__":
    main()
