"""
PCIE Layer 2+4 — Reaction signature summary + type inference from structure cues.

Never writes into reported_type / reaction_type.
"""

from __future__ import annotations

import json
import re
from dataclasses import asdict, dataclass
from typing import Any

from pcie_reaction_center import ReactionCenter, extract_reaction_center


@dataclass
class ReactionSignature:
    delta_formula: str = ""
    delta_mass: float | None = None
    heavy_atom_change: int | None = None
    mcs_ratio: float | None = None
    mcs_atoms: int = 0
    bond_delta: int = 0
    ring_delta: int | None = None

    def as_json(self) -> str:
        d = asdict(self)
        return json.dumps(d, ensure_ascii=False)


@dataclass
class TypePrediction:
    superclass: str = ""
    subclass: str = ""
    score: float = 0.0
    evidence: list[str] = None  # type: ignore

    def __post_init__(self) -> None:
        if self.evidence is None:
            self.evidence = []

    @property
    def predicted_type(self) -> str:
        return self.subclass or self.superclass


_REPORTED_ALIASES = {
    "hydroxylation": "Hydroxylation",
    "epoxidation": "Epoxidation",
    "demethylation": "Demethylation",
    "o-demethylation": "Demethylation",
    "dealkylation": "Dealkylation",
    "oxidation": "Oxidation",
    "reduction": "Reduction",
    "desaturation": "Desaturation",
    "cyclization": "Cyclization",
    "glycosylation": "Glycosylation",
    "hydrolysis": "Hydrolysis",
    "isomerization": "Isomerization",
    "other": "Other",
    "unknown": "Unknown",
    "": "",
}

_SUPER = {
    "Hydroxylation": "Oxidation",
    "Epoxidation": "Oxidation",
    "Desaturation": "Oxidation",
    "Demethylation": "Cleavage",
    "Dealkylation": "Cleavage",
    "Oxidation": "Oxidation",
    "Reduction": "Reduction",
    "Cyclization": "Rearrangement",
    "Isomerization": "Rearrangement",
    "Glycosylation": "Conjugation",
    "Hydrolysis": "Cleavage",
    "Cleavage": "Cleavage",
    "Other": "Other",
    "Unknown": "Unknown",
}


def normalize_reported_type(raw: str) -> str:
    s = (raw or "").strip()
    key = s.lower()
    if key in _REPORTED_ALIASES:
        return _REPORTED_ALIASES[key]
    # title-case fallback
    return s[:1].upper() + s[1:] if s else ""


def superclass_of(t: str) -> str:
    t = normalize_reported_type(t)
    return _SUPER.get(t, "Other" if t else "")


def _require_rdkit():
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors

    return Chem, Descriptors, rdMolDescriptors


def build_signature(
    sub_smiles: str,
    prod_smiles: str,
    *,
    rc: ReactionCenter | None = None,
    formula_delta: str = "",
    delta_mass: float | None = None,
) -> ReactionSignature:
    from reaction_chem_consistency import compute_formula_delta, compute_mcs_coverage

    sub_s = (sub_smiles or "").strip()
    prod_s = (prod_smiles or "").strip()
    fd = formula_delta or compute_formula_delta(sub_s, prod_s)
    mcs_atoms, c_s, c_p = compute_mcs_coverage(sub_s, prod_s)
    mcs_ratio = None
    if c_s is not None and c_p is not None:
        mcs_ratio = round(min(c_s, c_p), 4)

    heavy_change = None
    ring_delta = None
    mass = delta_mass
    try:
        Chem, Descriptors, rdMD = _require_rdkit()
        sub = Chem.MolFromSmiles(sub_s)
        prod = Chem.MolFromSmiles(prod_s)
        if sub and prod:
            hs = sum(1 for a in sub.GetAtoms() if a.GetAtomicNum() > 1)
            hp = sum(1 for a in prod.GetAtoms() if a.GetAtomicNum() > 1)
            heavy_change = hp - hs
            ring_delta = int(rdMD.CalcNumRings(prod) - rdMD.CalcNumRings(sub))
            if mass is None:
                mass = round(Descriptors.ExactMolWt(prod) - Descriptors.ExactMolWt(sub), 4)
    except Exception:
        pass

    bond_delta = 0
    if rc and rc.bond_changes:
        bond_delta = len(rc.bond_changes)
    elif rc:
        bond_delta = len(rc.bonds)

    return ReactionSignature(
        delta_formula=fd,
        delta_mass=mass,
        heavy_atom_change=heavy_change,
        mcs_ratio=mcs_ratio,
        mcs_atoms=mcs_atoms or (rc.mcs_atoms if rc else 0),
        bond_delta=bond_delta,
        ring_delta=ring_delta,
    )


def infer_type(
    signature: ReactionSignature,
    rc: ReactionCenter,
) -> TypePrediction:
    """
    Rule-based subclass inference from ΔFormula + RC hint + bond edits.
    Scores are calibrated heuristics (0–1), not ML probabilities.
    """
    fd = (signature.delta_formula or "").replace(" ", "")
    hint = (rc.rc_type_hint or "").strip()
    evidence: list[str] = []
    if hint:
        evidence.append(f"rc_hint={hint}")
    if signature.delta_formula:
        evidence.append(f"ΔFormula={signature.delta_formula}")

    subclass = ""
    score = 0.0

    # Prefer explicit RC hint when coherent with formula
    def has(pat: str) -> bool:
        return bool(re.search(pat, fd))

    if hint == "Hydroxylation" and (has(r"\+O") and not has(r"\+O2")):
        subclass, score = "Hydroxylation", 0.9
    elif hint == "Epoxidation" and has(r"\+O"):
        subclass, score = "Epoxidation", 0.88
    elif hint == "Demethylation" and has(r"-C"):
        subclass, score = "Demethylation", 0.85
    elif hint == "Dealkylation":
        subclass, score = "Dealkylation", 0.75
    elif hint == "Desaturation" and not has(r"[+-]O") and not has(r"[+-]C"):
        subclass, score = "Desaturation", 0.8
    elif hint == "Oxidation" and has(r"\+O2"):
        subclass, score = "Oxidation", 0.7
    elif hint == "Reduction":
        subclass, score = "Reduction", 0.7
    elif hint == "Cleavage":
        subclass, score = "Cleavage", 0.65
    else:
        # Formula-only fallback
        if has(r"\+O2"):
            subclass, score = "Oxidation", 0.55
            evidence.append("formula_fallback")
        elif has(r"\+O") and (signature.ring_delta or 0) >= 1:
            subclass, score = "Epoxidation", 0.6
            evidence.append("formula+ring_fallback")
        elif has(r"\+O"):
            subclass, score = "Hydroxylation", 0.6
            evidence.append("formula_fallback")
        elif has(r"-C") and has(r"-H"):
            subclass, score = "Demethylation", 0.55
            evidence.append("formula_fallback")
        elif has(r"-C"):
            subclass, score = "Dealkylation", 0.5
            evidence.append("formula_fallback")
        elif signature.delta_mass is not None and abs(signature.delta_mass + 2.0157) < 0.05:
            subclass, score = "Desaturation", 0.55
            evidence.append("mass_fallback_-H2")
        elif has(r"-O"):
            subclass, score = "Reduction", 0.5
            evidence.append("formula_fallback")

    # Weak MCS → lower confidence
    if signature.mcs_ratio is not None and signature.mcs_ratio < 0.5 and subclass:
        score *= 0.7
        evidence.append("low_mcs_penalty")
    if not rc.ok and subclass:
        score *= 0.85
        evidence.append("rc_weak")

    superclass = superclass_of(subclass) if subclass else ""
    if not subclass:
        return TypePrediction(superclass="", subclass="", score=0.0, evidence=evidence + ["uninferred"])
    return TypePrediction(superclass=superclass, subclass=subclass, score=round(score, 3), evidence=evidence)
