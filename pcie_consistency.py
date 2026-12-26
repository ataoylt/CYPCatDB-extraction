"""
PCIE Layer 5 — Consistency between reported (literature) and predicted (structure).

Hard rule: never mutate reported_type; TYPE_MISMATCH is an audit signal.
"""

from __future__ import annotations

from dataclasses import dataclass

from pcie_type_inference import TypePrediction, normalize_reported_type, superclass_of


@dataclass
class ConsistencyResult:
    consistency: str
    validation_level: str
    note: str = ""


# reported labels that are superclasses / catch-alls — compatible with finer predicted subclasses
_VAGUE_REPORTED = {"Oxidation", "Other", "Unknown", ""}


def evaluate_consistency(
    reported_raw: str,
    prediction: TypePrediction,
    *,
    chem_status: str = "",
    rc_ok: bool = False,
    has_structures: bool = False,
    mcs_ratio: float | None = None,
) -> ConsistencyResult:
    reported = normalize_reported_type(reported_raw)
    pred = prediction.subclass or prediction.superclass
    chem = (chem_status or "").strip().upper()

    if not has_structures:
        return ConsistencyResult(
            consistency="FAIL",
            validation_level="STRUCTURE_UNSUPPORTED",
            note="missing dual SMILES",
        )

    if chem == "FAIL":
        return ConsistencyResult(
            consistency="FAIL",
            validation_level="SIGNATURE_ONLY" if prediction.score == 0 else "STRUCTURE_SUPPORTED",
            note=f"chem_status=FAIL; predicted={pred or 'none'}",
        )

    if chem == "CONFLICT":
        # Structural self-conflict among signature/MCS — not the same as type mismatch
        return ConsistencyResult(
            consistency="CONFLICT",
            validation_level="STRUCTURE_SUPPORTED" if rc_ok else "SIGNATURE_ONLY",
            note=f"chem_status=CONFLICT; predicted={pred or 'none'}",
        )

    if not pred:
        level = "STRUCTURE_SUPPORTED" if rc_ok else "SIGNATURE_ONLY"
        return ConsistencyResult(
            consistency="REVIEW",
            validation_level=level,
            note="type uninferred; structure present",
        )

    # Compatible: exact subclass match
    if reported == pred:
        return ConsistencyResult(
            consistency="PASS",
            validation_level="CROSS_CHECKED",
            note=f"reported={reported} == predicted={pred}",
        )

    # Compatible: reported is vague superclass of predicted
    if reported in _VAGUE_REPORTED or reported == "Oxidation":
        if reported == "Oxidation" and superclass_of(pred) == "Oxidation":
            return ConsistencyResult(
                consistency="PASS",
                validation_level="CROSS_CHECKED",
                note=f"reported Oxidation compatible with predicted {pred}",
            )
        if reported in {"Other", "Unknown", ""}:
            return ConsistencyResult(
                consistency="REVIEW",
                validation_level="TYPE_INFERRED",
                note=f"reported vague ({reported or 'empty'}); predicted={pred}",
            )

    # Same superclass, different subclass → TYPE_MISMATCH (high value)
    if superclass_of(reported) and superclass_of(reported) == superclass_of(pred) and reported != pred:
        return ConsistencyResult(
            consistency="TYPE_MISMATCH",
            validation_level="CROSS_CHECKED",
            note=f"reported={reported} vs predicted={pred} (same superclass {superclass_of(pred)})",
        )

    # Different superclass
    if reported and pred and superclass_of(reported) != superclass_of(pred):
        return ConsistencyResult(
            consistency="TYPE_MISMATCH",
            validation_level="CROSS_CHECKED",
            note=f"reported={reported} ({superclass_of(reported)}) vs predicted={pred} ({superclass_of(pred)})",
        )

    # Low score predictions → REVIEW rather than hard mismatch
    if prediction.score < 0.55:
        return ConsistencyResult(
            consistency="REVIEW",
            validation_level="TYPE_INFERRED",
            note=f"low-confidence predicted={pred} vs reported={reported}",
        )

    if mcs_ratio is not None and mcs_ratio < 0.5:
        return ConsistencyResult(
            consistency="REVIEW",
            validation_level="STRUCTURE_SUPPORTED",
            note=f"low MCS; reported={reported} predicted={pred}",
        )

    return ConsistencyResult(
        consistency="REVIEW",
        validation_level="CROSS_CHECKED",
        note=f"reported={reported} predicted={pred}",
    )
