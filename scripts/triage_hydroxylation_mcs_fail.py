#!/usr/bin/env python3
"""Diagnostic triage for Hydroxylation FAIL rows (MCS < 75%).

Splits by ΔMass into:
  zone1_hallucination  — |Δ| > 50 Da or strongly negative (not −2)
  zone2_graph_conflict — Δ ≈ +15.995 (true hydroxylation mass, MCS still low)
  zone3_step_skip      — leftover (acetylation ~+42, glycosylation ~+162, …)

Zone 2 is probed with salt stripping + tautomer-tolerant MCS; that wash is
allowed. Zone 1/3 stay REVIEW — do not loosen the hydroxylation rule.
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from reaction_chem_consistency import compute_mcs_coverage  # noqa: E402

VAL = REPO / "output" / "np_biosynth" / "gold_rc_validation.csv"
OUT = REPO / "output" / "np_biosynth" / "hydroxylation_mcs_fail_triage.csv"
SUMMARY = REPO / "output" / "np_biosynth" / "hydroxylation_mcs_fail_triage.json"

O_MASS = 15.99491
H2_MASS = 2.01565
ZONE2_WINDOW = 0.6
ZONE1_ABS = 50.0


def _rdkit():
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdFMCS
    from rdkit.Chem.MolStandardize import rdMolStandardize

    return Chem, Descriptors, rdFMCS, rdMolStandardize


def strip_salts(smiles: str) -> tuple[str, bool]:
    Chem, _, _, std = _rdkit()
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return (smiles or "").strip(), False
    chooser = std.LargestFragmentChooser()
    parent = chooser.choose(mol)
    if parent is None:
        return Chem.MolToSmiles(mol), False
    out = Chem.MolToSmiles(parent)
    changed = "." in (smiles or "") or Chem.MolToSmiles(mol) != out
    return out, changed


def exact_mass(smiles: str) -> float | None:
    Chem, Descriptors, _, _ = _rdkit()
    mol = Chem.MolFromSmiles((smiles or "").strip())
    if mol is None:
        return None
    return float(Descriptors.ExactMolWt(mol))


def tautomer_mcs(sub_s: str, prod_s: str) -> tuple[int, float | None, float | None]:
    """Ignore bond order / ring-only constraints after salt strip."""
    return compute_mcs_coverage(
        sub_s,
        prod_s,
        ring_matches_ring_only=False,
        complete_rings_only=False,
        timeout=5,
    )


def assign_zone(dmass: float | None) -> str:
    if dmass is None:
        return "zone_no_mass"
    if abs(dmass - O_MASS) <= ZONE2_WINDOW:
        return "zone2_plus16_graph"
    if abs(dmass - (O_MASS - H2_MASS)) <= ZONE2_WINDOW:
        return "zone2_plus14_carbonyl"
    if dmass > ZONE1_ABS or dmass < -10.0:
        return "zone1_mass_absurd"
    if abs(dmass - 42.0106) < 2.0 or abs(dmass - 162.0528) < 8.0 or abs(dmass - 14.0157) < 0.5:
        return "zone3_step_skip"
    if dmass > 20.0:
        return "zone3_step_skip"
    return "zone1_mass_absurd" if abs(dmass) > 8.0 else "zone_other"


def main() -> None:
    with VAL.open(encoding="utf-8-sig", newline="") as f:
        rows = [
            r
            for r in csv.DictReader(f)
            if (r.get("reaction_type") or "") == "Hydroxylation"
            and (r.get("rc_assert_status") or "") == "FAIL"
        ]

    out: list[dict[str, str]] = []
    zones: Counter[str] = Counter()
    zone2_recovered = 0
    for r in rows:
        sub = (r.get("substrate_smiles") or "").strip()
        prod = (r.get("product_smiles") or "").strip()
        sub_p, sub_stripped = strip_salts(sub) if sub else ("", False)
        prod_p, prod_stripped = strip_salts(prod) if prod else ("", False)
        m_s = exact_mass(sub_p or sub)
        m_p = exact_mass(prod_p or prod)
        dmass = None if m_s is None or m_p is None else m_p - m_s
        zone = assign_zone(dmass)
        rec = {
            "pmid": r.get("pmid") or "",
            "酶": r.get("酶") or "",
            "底物": r.get("底物") or "",
            "产物": r.get("产物") or "",
            "substrate_smiles": sub,
            "product_smiles": prod,
            "parent_sub_smiles": sub_p,
            "parent_prod_smiles": prod_p,
            "salt_stripped": "Y" if (sub_stripped or prod_stripped) else "N",
            "substrate_mass": "" if m_s is None else f"{m_s:.4f}",
            "product_mass": "" if m_p is None else f"{m_p:.4f}",
            "delta_mass": "" if dmass is None else f"{dmass:.4f}",
            "orig_mcs": r.get("rc_assert_mcs") or "",
            "zone": zone,
            "orig_note": (r.get("rc_assert_note") or "")[:180],
            "washed_mcs": "",
            "wash_status": "",
        }
        if zone.startswith("zone2"):
            n_mcs, c_s, c_p = tautomer_mcs(sub_p or sub, prod_p or prod)
            cov = None if c_s is None or c_p is None else min(c_s, c_p)
            rec["washed_mcs"] = "" if cov is None else f"{cov:.4f}"
            if cov is not None and cov >= 0.75:
                rec["wash_status"] = "RECOVERED"
                zone2_recovered += 1
            else:
                rec["wash_status"] = "still_low_mcs"
        elif zone == "zone1_mass_absurd":
            rec["wash_status"] = "keep_REVIEW_do_not_relax_rule"
        elif zone == "zone3_step_skip":
            rec["wash_status"] = "manual_fix_product_to_true_aglycone"
        out.append(rec)
        zones[zone] += 1

    fields = list(out[0].keys()) if out else []
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(out)

    summary = {
        "n_hydroxylation_fail": len(rows),
        "zones": dict(zones),
        "zone2_recovered_after_salt_and_bondAny": zone2_recovered,
        "output": str(OUT),
    }
    SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
