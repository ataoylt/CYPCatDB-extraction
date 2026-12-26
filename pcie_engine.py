"""
PCIE engine — run Layers 2–5 for one substrate/product pair.

Never mutates reported_type / reaction_type on the input row.
"""

from __future__ import annotations

import json
from typing import Any

from pcie_consistency import evaluate_consistency
from pcie_reaction_center import extract_reaction_center
from pcie_schema import PCIE_COLUMNS, SCHEMA_VERSION
from pcie_type_inference import build_signature, infer_type, normalize_reported_type


def run_pcie_on_pair(
    *,
    reported_type: str,
    sub_smiles: str,
    prod_smiles: str,
    chem_status: str = "",
    formula_delta: str = "",
    delta_mass: float | None = None,
    mcs_timeout: int = 8,
) -> dict[str, str]:
    """Return additive PCIE fields only."""
    reported = normalize_reported_type(reported_type)
    # Keep raw string in reported_type field as extracted (normalized copy for compare)
    reported_out = (reported_type or "").strip() or reported

    sub_s = (sub_smiles or "").strip()
    prod_s = (prod_smiles or "").strip()
    has_struct = bool(sub_s and prod_s)

    empty = {c: "" for c in PCIE_COLUMNS}
    empty["pcie_schema_version"] = SCHEMA_VERSION
    empty["reported_type"] = reported_out

    if not has_struct:
        from pcie_consistency import ConsistencyResult

        cons = evaluate_consistency(
            reported_out,
            infer_type(build_signature("", ""), extract_reaction_center("", "")),
            has_structures=False,
        )
        empty["consistency"] = cons.consistency
        empty["validation_level"] = cons.validation_level
        empty["pcie_note"] = cons.note
        return empty

    rc = extract_reaction_center(sub_s, prod_s, timeout=mcs_timeout)
    dm = delta_mass
    if dm is None:
        pass
    elif isinstance(dm, str):
        try:
            dm = float(dm) if dm.strip() else None
        except ValueError:
            dm = None

    sig = build_signature(
        sub_s,
        prod_s,
        rc=rc,
        formula_delta=formula_delta,
        delta_mass=dm if isinstance(dm, float) else None,
    )
    pred = infer_type(sig, rc)
    cons = evaluate_consistency(
        reported_out,
        pred,
        chem_status=chem_status,
        rc_ok=rc.ok,
        has_structures=True,
        mcs_ratio=sig.mcs_ratio,
    )

    out = dict(empty)
    out.update(
        {
            "reported_type": reported_out,
            "predicted_superclass": pred.superclass,
            "predicted_subclass": pred.subclass,
            "predicted_type": pred.predicted_type,
            "prediction_score": f"{pred.score:.3f}" if pred.score else "",
            "reaction_signature_json": sig.as_json(),
            "reaction_center_json": rc.as_json(),
            "consistency": cons.consistency,
            "validation_level": cons.validation_level,
            "pcie_note": cons.note,
            "sig_delta_formula": sig.delta_formula,
            "sig_delta_mass": "" if sig.delta_mass is None else str(sig.delta_mass),
            "sig_mcs_ratio": "" if sig.mcs_ratio is None else str(sig.mcs_ratio),
            "sig_heavy_atom_change": ""
            if sig.heavy_atom_change is None
            else str(sig.heavy_atom_change),
            "rc_atoms": json.dumps(rc.atoms),
            "rc_bonds": json.dumps(rc.bonds),
            "rc_type_hint": rc.rc_type_hint,
            "rc_method": rc.method if rc.ok or rc.method else "",
        }
    )
    # Append prediction evidence into note (short)
    if pred.evidence:
        ev = ",".join(pred.evidence[:4])
        out["pcie_note"] = f"{cons.note} | {ev}"[:400]
    return out


def assert_no_overwrite(original: dict[str, Any], updated: dict[str, Any]) -> None:
    """Dev check: PCIE must not change source reaction_type."""
    if (original.get("reaction_type") or "") != (updated.get("reaction_type") or ""):
        raise AssertionError("PCIE attempted to overwrite reaction_type")
