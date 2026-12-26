#!/usr/bin/env python3
"""
PCIE post-dryrun triage:

1) TYPE_MISMATCH → 3-way auto-cluster (+ pivot)
2) PASS → reaction_center / bond-change / coarse SOM stats
3) CONFLICT + REVIEW → negative-example summary (likely entity mis-pairing)

Hard rule: never overwrite reported_type / reaction_type.
For CONCEPT_CONFUSION, only set curated_type_suggested = predicted_type.

Usage:
  venv/bin/python scripts/pcie_triage_queues.py
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]

# Same-superclass “text classification” pairs typical for CYP wording drift
_OX_FAMILY = {
    "Hydroxylation",
    "Epoxidation",
    "Oxidation",
    "Desaturation",
    "Reduction",  # only if mass says otherwise — handled separately
}
_COMPATIBLE_CONFUSION_PAIRS = {
    frozenset({"Hydroxylation", "Epoxidation"}),
    frozenset({"Hydroxylation", "Oxidation"}),
    frozenset({"Epoxidation", "Oxidation"}),
    frozenset({"Desaturation", "Oxidation"}),
    frozenset({"Hydroxylation", "Desaturation"}),
}

# Extreme category jumps → name/structure collapse suspicion
_EXTREME_SUPER = {
    "Glycosylation": "Conjugation",
    "Hydrolysis": "Cleavage",
    "Cyclization": "Rearrangement",
    "Isomerization": "Rearrangement",
    "Hydroxylation": "Oxidation",
    "Epoxidation": "Oxidation",
    "Oxidation": "Oxidation",
    "Desaturation": "Oxidation",
    "Reduction": "Reduction",
    "Demethylation": "Cleavage",
    "Dealkylation": "Cleavage",
    "Other": "Other",
    "Unknown": "Unknown",
}


def _f(x: str | None, default: float = float("nan")) -> float:
    try:
        s = (x or "").strip()
        if not s:
            return default
        return float(s)
    except ValueError:
        return default


def _jload(s: str, default: Any) -> Any:
    try:
        return json.loads(s or "")
    except Exception:
        return default


def _super(t: str) -> str:
    return _EXTREME_SUPER.get((t or "").strip(), "Other")


def _sugar_like_formula(fd: str) -> bool:
    fd = (fd or "").replace(" ", "")
    # hexose-ish additions / losses
    return bool(re.search(r"\+C6\+O[5-6]", fd) or re.search(r"-C6-O[5-6]", fd))


def _rc_components(atoms: list[int], bonds: list[list[int]]) -> int:
    """Connected components among RC atoms using bond endpoints."""
    if not atoms:
        return 0
    parent = {a: a for a in atoms}

    def find(x: int) -> int:
        while parent.get(x, x) != x:
            parent[x] = parent.get(parent[x], parent[x])
            x = parent[x]
        return x

    def union(a: int, b: int) -> None:
        if a not in parent or b not in parent:
            return
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for b in bonds or []:
        if isinstance(b, (list, tuple)) and len(b) >= 2:
            union(int(b[0]), int(b[1]))
    # also adjacency via bond_changes if present later — bonds enough
    roots = {find(a) for a in atoms}
    return len(roots)


def classify_mismatch(row: dict[str, str]) -> dict[str, str]:
    reported = (row.get("reported_type") or row.get("reaction_type") or "").strip()
    predicted = (row.get("predicted_type") or "").strip()
    mcs = _f(row.get("sig_mcs_ratio"))
    dmass = _f(row.get("sig_delta_mass"), 0.0)
    if math.isnan(dmass):
        dmass = 0.0
    heavy = _f(row.get("sig_heavy_atom_change"), 0.0)
    if math.isnan(heavy):
        heavy = 0.0
    fd = row.get("sig_delta_formula") or ""
    atoms = _jload(row.get("rc_atoms"), [])
    bonds = _jload(row.get("rc_bonds"), [])
    if not isinstance(atoms, list):
        atoms = []
    if not isinstance(bonds, list):
        bonds = []
    n_atoms = len(atoms)
    n_comp = _rc_components([int(a) for a in atoms], bonds)
    rc_json = _jload(row.get("reaction_center_json"), {})
    bond_changes = rc_json.get("bond_changes") if isinstance(rc_json, dict) else []
    n_bond_chg = len(bond_changes) if isinstance(bond_changes, list) else 0

    reasons: list[str] = []
    mismatch_class = "OTHER"
    curation_action = "MANUAL_REVIEW"
    curated_suggested = ""

    pair = frozenset({reported, predicted})
    rs, ps = _super(reported), _super(predicted)
    extreme_super = rs != ps and rs not in {"Other", "Unknown"} and ps not in {"Other", "Unknown"}
    abs_mass = abs(dmass)

    # --- 1) Name-to-structure collapse ---
    name_hit = False
    if reported == "Glycosylation" and predicted != "Glycosylation":
        name_hit = True
        reasons.append("reported_glycosylation_but_predicted_other")
    if predicted in {"Epoxidation", "Hydroxylation", "Desaturation"} and reported == "Glycosylation":
        name_hit = True
        reasons.append("glycosylation_to_oxidation_family")
    if _sugar_like_formula(fd) and reported != "Glycosylation":
        name_hit = True
        reasons.append("sugar_like_delta_formula")
    if abs_mass >= 100:
        name_hit = True
        reasons.append(f"huge_delta_mass={dmass:.1f}")
    if extreme_super and abs_mass >= 40:
        name_hit = True
        reasons.append(f"extreme_superclass_{rs}_vs_{ps}")
    if extreme_super and (math.isnan(mcs) or mcs < 0.55):
        name_hit = True
        reasons.append("extreme_super+low_mcs")

    if name_hit:
        mismatch_class = "NAME_STRUCTURE_COLLAPSE"
        curation_action = "AUDIT_COMPOUND_RESOLUTION"
        curated_suggested = ""  # do NOT accept predicted
        reasons.append("do_not_overwrite_reported")
        return _pack(row, mismatch_class, curation_action, curated_suggested, reasons, n_comp, n_bond_chg)

    # --- 2) Concept confusion BEFORE multi-step (classic local CYP wording drift) ---
    # Prefer this for OH↔epoxide / Oxidation refinement when Δ is single-site-like.
    concept = False
    fd_compact = fd.replace(" ", "")
    single_site_o = bool(re.fullmatch(r"\+O", fd_compact) or re.fullmatch(r"\+O1?", fd_compact) or fd_compact == "+O")
    if pair in _COMPATIBLE_CONFUSION_PAIRS and (not math.isnan(mcs) and mcs >= 0.75) and abs_mass <= 20:
        concept = True
        reasons.append("ox_family_pair+high_mcs")
    if (
        reported in _OX_FAMILY
        and predicted in _OX_FAMILY
        and (not math.isnan(mcs) and mcs > 0.9)
        and abs_mass <= 20
        and abs(heavy) <= 2
    ):
        concept = True
        reasons.append("high_mcs_local_edit")
    if (
        pair == frozenset({"Hydroxylation", "Epoxidation"})
        and (not math.isnan(mcs) and mcs >= 0.65)
        and abs_mass <= 5
        and abs(heavy) <= 1
    ):
        concept = True
        reasons.append("OH_vs_epoxide_classic")
    if (
        pair in {frozenset({"Hydroxylation", "Oxidation"}), frozenset({"Epoxidation", "Oxidation"})}
        and single_site_o
        and (not math.isnan(mcs) and mcs >= 0.7)
    ):
        concept = True
        reasons.append("vague_oxidation_refinement")

    # Oxidation↔Reduction with mass loss of O/CO is often NOT pure concept
    if pair == frozenset({"Oxidation", "Reduction"}):
        if not math.isnan(mcs) and mcs > 0.9 and abs_mass <= 4:
            concept = True
            reasons.append("ox_red_near_isobar")
        else:
            concept = False
            reasons.append("ox_vs_reduction_needs_review")

    if concept:
        mismatch_class = "CONCEPT_CONFUSION"
        curation_action = "ACCEPT_PREDICTED_AS_CURATED_TYPE"
        curated_suggested = predicted  # release-side suggestion only
        reasons.append("reported_preserved")
        return _pack(row, mismatch_class, curation_action, curated_suggested, reasons, n_comp, n_bond_chg)

    # --- 3) Multi-step cascades ---
    multi = False
    if n_comp >= 2 and n_atoms >= 4:
        multi = True
        reasons.append(f"rc_components={n_comp}")
    if n_bond_chg >= 3 and n_atoms >= 5 and abs_mass >= 28:
        multi = True
        reasons.append(f"many_bond_changes={n_bond_chg}")
    if re.search(r"\+O2", fd_compact) and abs_mass > 28 and n_atoms >= 3:
        multi = True
        reasons.append("multi_oxygenation_signature")
    if abs(heavy) >= 3 and (not math.isnan(mcs) and mcs >= 0.6) and n_atoms >= 6:
        multi = True
        reasons.append(f"heavy_atom_change={heavy}")

    if multi:
        mismatch_class = "MULTI_STEP_CASCADE"
        curation_action = "SPLIT_OR_ANNOTATE_CASCADE"
        curated_suggested = ""
        return _pack(row, mismatch_class, curation_action, curated_suggested, reasons, n_comp, n_bond_chg)

    mismatch_class = "OTHER"
    curation_action = "MANUAL_REVIEW"
    return _pack(row, mismatch_class, curation_action, "", reasons or ["unclassified"], n_comp, n_bond_chg)


def _pack(
    row: dict[str, str],
    mismatch_class: str,
    action: str,
    curated: str,
    reasons: list[str],
    n_comp: int,
    n_bond_chg: int,
) -> dict[str, str]:
    out = dict(row)
    out["mismatch_class"] = mismatch_class
    out["curation_action"] = action
    out["curated_type_suggested"] = curated
    out["triage_reasons"] = ";".join(reasons)
    out["rc_n_atoms"] = str(len(_jload(row.get("rc_atoms"), [])))
    out["rc_n_components"] = str(n_comp)
    out["rc_n_bond_changes"] = str(n_bond_chg)
    # immutable check fields
    out["reported_type_locked"] = row.get("reported_type") or row.get("reaction_type") or ""
    return out


def analyze_pass(rows: list[dict[str, str]]) -> dict[str, Any]:
    bond_change_types = Counter()
    delta_formula = Counter()
    predicted = Counter()
    atom_hist = Counter()
    element_at_rc = Counter()
    examples_som: list[dict[str, str]] = []

    try:
        from rdkit import Chem
    except Exception:
        Chem = None

    for r in rows:
        delta_formula[r.get("sig_delta_formula") or ""] += 1
        predicted[r.get("predicted_type") or r.get("reported_type") or ""] += 1
        atoms = _jload(r.get("rc_atoms"), [])
        atom_hist[len(atoms) if isinstance(atoms, list) else 0] += 1
        rc = _jload(r.get("reaction_center_json"), {})
        for b in rc.get("bond_changes") or []:
            if isinstance(b, dict):
                bond_change_types[b.get("change") or "unknown"] += 1

        # coarse SOM: element of first RC atom on substrate
        if Chem and atoms and (r.get("substrate_smiles") or "").strip():
            mol = Chem.MolFromSmiles(r["substrate_smiles"])
            if mol is not None:
                for a in atoms[:5]:
                    try:
                        atom = mol.GetAtomWithIdx(int(a))
                        element_at_rc[atom.GetSymbol()] += 1
                    except Exception:
                        pass
                if len(examples_som) < 25 and atoms:
                    examples_som.append(
                        {
                            "pmid": r.get("pmid") or "",
                            "酶": r.get("酶") or "",
                            "底物": r.get("底物") or "",
                            "产物": r.get("产物") or "",
                            "reported_type": r.get("reported_type") or "",
                            "rc_atoms": json.dumps(atoms),
                            "sig_delta_formula": r.get("sig_delta_formula") or "",
                            "first_rc_element": mol.GetAtomWithIdx(int(atoms[0])).GetSymbol()
                            if atoms
                            else "",
                        }
                    )

    return {
        "n": len(rows),
        "top_delta_formula": delta_formula.most_common(20),
        "top_predicted_type": predicted.most_common(15),
        "bond_change_types": dict(bond_change_types),
        "rc_atom_count_hist": dict(sorted(atom_hist.items())),
        "rc_element_counts": dict(element_at_rc),
        "som_examples": examples_som,
    }


def analyze_conflict_review(rows: list[dict[str, str]]) -> dict[str, Any]:
    by_status = Counter(r.get("consistency") for r in rows)
    mcs_bins = Counter()
    low_mcs = 0
    for r in rows:
        mcs = _f(r.get("sig_mcs_ratio"))
        if math.isnan(mcs):
            mcs_bins["nan"] += 1
        elif mcs < 0.25:
            mcs_bins["<0.25"] += 1
            low_mcs += 1
        elif mcs < 0.5:
            mcs_bins["0.25-0.5"] += 1
            low_mcs += 1
        elif mcs < 0.75:
            mcs_bins["0.5-0.75"] += 1
        else:
            mcs_bins[">=0.75"] += 1
    pair = Counter((r.get("reaction_type"), r.get("predicted_type")) for r in rows)
    return {
        "n": len(rows),
        "by_status": dict(by_status),
        "mcs_bins": dict(mcs_bins),
        "low_mcs_lt_0.5": low_mcs,
        "top_type_pairs": pair.most_common(15),
    }


def _write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    # stable: original keys + triage cols first
    extra = [
        "mismatch_class",
        "curation_action",
        "curated_type_suggested",
        "triage_reasons",
        "rc_n_atoms",
        "rc_n_components",
        "rc_n_bond_changes",
        "reported_type_locked",
    ]
    fields: list[str] = []
    seen: set[str] = set()
    for k in extra + list(rows[0].keys()):
        if k not in seen:
            fields.append(k)
            seen.add(k)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--pcie-dir",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/pcie",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Defaults to <pcie-dir>/triage",
    )
    args = ap.parse_args()
    out_dir = args.out_dir or (args.pcie_dir / "triage")
    out_dir.mkdir(parents=True, exist_ok=True)

    mismatch_path = args.pcie_dir / "pcie_type_mismatch_queue.csv"
    pass_path = args.pcie_dir / "pcie_pass_pool.csv"
    all_path = args.pcie_dir / "pcie_trust_dryrun.csv"

    with mismatch_path.open(encoding="utf-8-sig", newline="") as f:
        mismatch_rows = list(csv.DictReader(f))
    with pass_path.open(encoding="utf-8-sig", newline="") as f:
        pass_rows = list(csv.DictReader(f))
    with all_path.open(encoding="utf-8-sig", newline="") as f:
        all_rows = list(csv.DictReader(f))

    clustered = [classify_mismatch(r) for r in mismatch_rows]
    class_counts = Counter(r["mismatch_class"] for r in clustered)
    action_counts = Counter(r["curation_action"] for r in clustered)

    # Pivot reported × predicted × class
    pivot: dict[tuple[str, str], Counter] = defaultdict(Counter)
    for r in clustered:
        pivot[(r.get("reported_type") or "", r.get("predicted_type") or "")][r["mismatch_class"]] += 1

    pivot_rows = []
    for (rep, pred), ctr in sorted(pivot.items(), key=lambda x: -sum(x[1].values())):
        pivot_rows.append(
            {
                "reported_type": rep,
                "predicted_type": pred,
                "n": str(sum(ctr.values())),
                "CONCEPT_CONFUSION": str(ctr.get("CONCEPT_CONFUSION", 0)),
                "NAME_STRUCTURE_COLLAPSE": str(ctr.get("NAME_STRUCTURE_COLLAPSE", 0)),
                "MULTI_STEP_CASCADE": str(ctr.get("MULTI_STEP_CASCADE", 0)),
                "OTHER": str(ctr.get("OTHER", 0)),
                "median_mcs": "",
            }
        )
        mcs_vals = [
            _f(r.get("sig_mcs_ratio"))
            for r in clustered
            if (r.get("reported_type") or "") == rep and (r.get("predicted_type") or "") == pred
        ]
        mcs_vals = [x for x in mcs_vals if not math.isnan(x)]
        if mcs_vals:
            mcs_vals.sort()
            pivot_rows[-1]["median_mcs"] = f"{mcs_vals[len(mcs_vals)//2]:.3f}"

    # Write class slices
    _write_csv(out_dir / "mismatch_clustered.csv", clustered)
    for cls in ("CONCEPT_CONFUSION", "NAME_STRUCTURE_COLLAPSE", "MULTI_STEP_CASCADE", "OTHER"):
        _write_csv(out_dir / f"mismatch_{cls.lower()}.csv", [r for r in clustered if r["mismatch_class"] == cls])

    with (out_dir / "mismatch_pivot.csv").open("w", encoding="utf-8", newline="") as f:
        fields = [
            "reported_type",
            "predicted_type",
            "n",
            "CONCEPT_CONFUSION",
            "NAME_STRUCTURE_COLLAPSE",
            "MULTI_STEP_CASCADE",
            "OTHER",
            "median_mcs",
        ]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(pivot_rows)

    pass_stats = analyze_pass(pass_rows)
    with (out_dir / "pass_rc_stats.json").open("w", encoding="utf-8") as f:
        json.dump(pass_stats, f, ensure_ascii=False, indent=2)
    if pass_stats["som_examples"]:
        with (out_dir / "pass_som_examples.csv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(pass_stats["som_examples"][0].keys()))
            w.writeheader()
            w.writerows(pass_stats["som_examples"])

    cr_rows = [r for r in all_rows if r.get("consistency") in ("CONFLICT", "REVIEW")]
    cr_stats = analyze_conflict_review(cr_rows)
    _write_csv(out_dir / "conflict_review_negative_examples.csv", cr_rows)
    with (out_dir / "conflict_review_stats.json").open("w", encoding="utf-8") as f:
        json.dump(cr_stats, f, ensure_ascii=False, indent=2)

    # Ensure no reported overwrite in CONCEPT accept path
    overwrite_bugs = [
        r
        for r in clustered
        if r.get("curated_type_suggested")
        and r.get("reported_type_locked") != (r.get("reported_type") or r.get("reaction_type"))
    ]

    report = {
        "mismatch_n": len(clustered),
        "class_counts": dict(class_counts),
        "action_counts": dict(action_counts),
        "accept_predicted_n": class_counts.get("CONCEPT_CONFUSION", 0),
        "reported_overwrite_bugs": len(overwrite_bugs),
        "pass_n": pass_stats["n"],
        "pass_bond_change_types": pass_stats["bond_change_types"],
        "pass_rc_element_counts": pass_stats["rc_element_counts"],
        "conflict_review": cr_stats,
        "policy": {
            "reported_type_immutable": True,
            "accept_predicted_means": "curated_type_suggested only",
        },
    }
    (out_dir / "triage_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    summary = f"""# PCIE triage summary

## 1. TYPE_MISMATCH clusters ({len(clustered)})

| Class | N | Action |
|-------|---|--------|
| CONCEPT_CONFUSION | {class_counts.get('CONCEPT_CONFUSION', 0)} | `ACCEPT_PREDICTED_AS_CURATED_TYPE` (suggested only; reported locked) |
| NAME_STRUCTURE_COLLAPSE | {class_counts.get('NAME_STRUCTURE_COLLAPSE', 0)} | `AUDIT_COMPOUND_RESOLUTION` |
| MULTI_STEP_CASCADE | {class_counts.get('MULTI_STEP_CASCADE', 0)} | `SPLIT_OR_ANNOTATE_CASCADE` |
| OTHER | {class_counts.get('OTHER', 0)} | `MANUAL_REVIEW` |

Pivot: `mismatch_pivot.csv`  
Full: `mismatch_clustered.csv`

## 2. PASS pool ({pass_stats['n']}) — lockable core

Top ΔFormula: {pass_stats['top_delta_formula'][:8]}  
Bond-change types: {pass_stats['bond_change_types']}  
RC element counts (coarse SOM): {pass_stats['rc_element_counts']}

## 3. CONFLICT + REVIEW ({cr_stats['n']})

MCS bins: {cr_stats['mcs_bins']}  
low MCS (<0.5): {cr_stats['low_mcs_lt_0.5']} — likely entity mis-pairing negatives

## Policy
`reported_type` never overwritten. CONCEPT accept → `curated_type_suggested` only.
"""
    (out_dir / "triage_summary.md").write_text(summary, encoding="utf-8")
    print(summary)
    print(json.dumps(report["class_counts"], ensure_ascii=False))


if __name__ == "__main__":
    main()
