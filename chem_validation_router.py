"""Validation router: specialized P450 chem rules by reaction violence.

Do not apply a single MCS ≥ 75% gate to every CYP event. Route
reaction_type to a family spec, then run that family's assertions.
Unknown types are RULE_PENDING (manual review), never auto-deleted.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from pcie_reaction_center import extract_reaction_center
from reaction_center_assert import (
    TypeAssertResult,
    _assert_demethylation,
    _assert_epoxidation,
    _assert_hydroxylation,
    _assert_ring_change,
    _cc_double_count,
    _delta_formula_symbols,
    _methoxy_or_nme,
    _rdkit,
    normalize_assert_type,
)
from reaction_chem_consistency import compute_mcs_coverage

DMASS_H2 = 2.01565
DMASS_H2O = 18.01056


@dataclass(frozen=True)
class FamilySpec:
    name: str
    mcs_threshold: float
    ring_matches_ring_only: bool
    complete_rings_only: bool
    mcs_veto: bool
    mcs_mode: str = "min"  # min | product_only | advisory


_OXYGENATION = FamilySpec(
    "oxygenation",
    mcs_threshold=0.75,
    ring_matches_ring_only=True,
    complete_rings_only=True,
    mcs_veto=True,
    mcs_mode="min",
)
_CHAIN_TRIM = FamilySpec(
    "chain_trim",
    mcs_threshold=0.75,
    ring_matches_ring_only=True,
    complete_rings_only=True,
    mcs_veto=True,
    mcs_mode="min",
)
_CYCLIZATION = FamilySpec(
    "cyclization",
    mcs_threshold=0.50,
    ring_matches_ring_only=False,
    complete_rings_only=False,
    mcs_veto=False,
    mcs_mode="advisory",
)
_REARRANGEMENT = FamilySpec(
    "rearrangement",
    mcs_threshold=0.60,
    ring_matches_ring_only=False,
    complete_rings_only=False,
    mcs_veto=True,
    mcs_mode="min",
)
_CLEAVAGE = FamilySpec(
    "cleavage",
    mcs_threshold=0.75,
    ring_matches_ring_only=True,
    complete_rings_only=False,
    mcs_veto=False,
    mcs_mode="product_only",
)
_PENDING = FamilySpec(
    "pending",
    mcs_threshold=0.50,
    ring_matches_ring_only=False,
    complete_rings_only=False,
    mcs_veto=False,
    mcs_mode="advisory",
)

_ROUTER: tuple[tuple[tuple[str, ...], FamilySpec], ...] = (
    (
        (
            "cycliz",
            "cyclis",
            "coupling",
            "coupl",
            "dimer",
            "ring closure",
            "aryl aryl",
            "aryl-aryl",
            "methylenedioxy",
            "methylene dioxy",
            "c-c coupling",
            "c c coupling",
            "ether formation",
        ),
        _CYCLIZATION,
    ),
    (("hydrox", "epox", "n-oxid", "s-oxid", "n oxid", "s oxid", "desatur"), _OXYGENATION),
    (("demethyl", "decarbox"), _CHAIN_TRIM),
    (("rearrang", "ring expansion", "ring contraction", "isomer"), _REARRANGEMENT),
    (("cleavage", "dealkyl"), _CLEAVAGE),
)

_FUZZY_LABELS = frozenset({"oxidation", "oxidationlike", "other", "unknown", ""})
_NOT_P450_STEP = ("hydrolysis", "glycosyl")

ValidateMode = Literal[
    "full",
    "text_label",
    "global_mcs",
    "dispatcher_lite",
    "no_dispatcher",
    "no_type_rules",
    "no_mass_triage",
    "no_normalize",
]

_P450_TEXT_OK = (
    "hydrox",
    "epox",
    "oxid",
    "demethyl",
    "decarbox",
    "desatur",
    "cycliz",
    "cyclis",
    "coupl",
    "dimer",
    "cleavage",
    "dealkyl",
    "rearrang",
    "isomer",
    "methylenedioxy",
)


def route_family(reaction_type: str) -> FamilySpec:
    s = (reaction_type or "").strip().lower().replace("_", " ")
    if any(k in s for k in _NOT_P450_STEP):
        return _PENDING
    for keys, spec in _ROUTER:
        if any(k in s for k in keys):
            return spec
    if s in {"oxidation", "oxidationlike"}:
        return _OXYGENATION
    return _PENDING


def _is_fuzzy_label(reaction_type: str) -> bool:
    s = (reaction_type or "").strip().lower().replace("_", " ").replace("-", " ")
    return s in _FUZZY_LABELS


def _not_p450_step(reaction_type: str) -> bool:
    s = (reaction_type or "").strip().lower()
    return any(k in s for k in _NOT_P450_STEP)


def dispatch_from_structure(sub, prod, dC: int, dO: int, dmass: float, ring_s: int, ring_p: int) -> tuple[FamilySpec, str, str] | None:
    """Override family using topology, not the NLP label."""
    if _is_dimer(sub, prod) or ring_p > ring_s:
        return _CYCLIZATION, "Cyclization", f"Δrings={ring_p - ring_s} ΔC={dC}"
    if dC < 0:
        me_s, me_p = _methoxy_or_nme(sub), _methoxy_or_nme(prod)
        if dC == -1 and me_s > me_p:
            return _CHAIN_TRIM, "Demethylation", f"ΔC=-1 O/N-Me {me_s}→{me_p}"
        return _CLEAVAGE, "Cleavage", f"ΔC={dC}"
    if dC == 0:
        if dO > 0 and dmass > 0:
            if dO == 1 and ring_p > ring_s:
                return _OXYGENATION, "Epoxidation", f"ΔO=+1 Δrings=+{ring_p - ring_s}"
            return _OXYGENATION, "OxidationLike", f"ΔO={dO} Δmass={dmass:.3f}"
        if dO == 0 and dmass < -1.5:
            return _OXYGENATION, "Desaturation", f"Δmass={dmass:.3f} no extra O"
    return None


def _carboxyl_count(mol) -> int:
    Chem, _, _ = _rdkit()
    patt = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
    if patt is None:
        return 0
    return len(mol.GetSubstructMatches(patt))


def _oh_smarts(mol) -> int:
    Chem, _, _ = _rdkit()
    patt = Chem.MolFromSmarts("[OX2H]")
    if patt is None:
        return 0
    return len(mol.GetSubstructMatches(patt))


def _heavy(mol) -> int:
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def _ring_size_multiset(mol) -> tuple[int, ...]:
    return tuple(sorted(len(r) for r in mol.GetRingInfo().AtomRings()))


def _is_dimer(sub, prod) -> bool:
    hs, hp = _heavy(sub), _heavy(prod)
    if hs < 6 or hp < hs + 4:
        return False
    ratio = hp / hs
    return 1.7 <= ratio <= 2.2


def _product_is_subset(sub, prod) -> bool:
    try:
        if _heavy(prod) >= _heavy(sub):
            return False
        return bool(sub.HasSubstructMatch(prod))
    except Exception:
        return False


def _coverage_for_family(c_s: float | None, c_p: float | None, spec: FamilySpec) -> float | None:
    if spec.mcs_mode == "product_only":
        return c_p
    if c_s is None or c_p is None:
        return None
    return min(c_s, c_p)


def validate_reaction_pair(
    substrate_smiles: str,
    product_smiles: str,
    reaction_type: str,
    *,
    timeout: int = 5,
    mode: ValidateMode = "full",
) -> TypeAssertResult:
    sub_s = (substrate_smiles or "").strip()
    prod_s = (product_smiles or "").strip()
    ntype = normalize_assert_type(reaction_type)
    spec = route_family(reaction_type or ntype)
    base = TypeAssertResult(
        reported_type=reaction_type,
        normalized_type=ntype,
        validation_family=spec.name,
        mcs_threshold=spec.mcs_threshold,
        mcs_veto=spec.mcs_veto,
    )
    use_dispatcher = mode in {"full", "dispatcher_lite", "no_type_rules", "no_mass_triage", "no_normalize"}
    use_type_rules = mode in {"full", "no_dispatcher", "no_mass_triage", "no_normalize"}
    use_mass_triage = mode in {"full", "dispatcher_lite", "no_dispatcher", "no_type_rules", "no_normalize"}
    use_normalize = mode in {"full", "dispatcher_lite", "no_dispatcher", "no_type_rules", "no_mass_triage"}

    if mode == "text_label":
        if _not_p450_step(reaction_type):
            base.status = "FAIL"
            base.subtype = "false_positive_not_p450_step"
            base.note = "text_label: hydrolysis/glycosylation rejected"
            return base
        s = (reaction_type or "").strip().lower()
        if any(k in s for k in _P450_TEXT_OK) and s not in _FUZZY_LABELS:
            base.status = "PASS"
            base.subtype = "text_label_accept"
            base.note = "accepts NLP reaction_type without structure"
            return base
        if _is_fuzzy_label(reaction_type):
            base.status = "REVIEW"
            base.subtype = "text_label_fuzzy"
            base.note = "Oxidation/Other/Unknown needs structure or curator"
            return base
        base.status = "REVIEW"
        base.subtype = "text_label_unknown"
        base.note = f"unrecognized type {reaction_type!r}"
        return base

    if _not_p450_step(reaction_type):
        base.status = "RULE_PENDING"
        base.subtype = "false_positive_not_p450_step"
        base.note = "Hydrolysis/glycosylation is not a P450 one-step; keep out of chem PASS"
        return base
    if not sub_s or not prod_s:
        base.status = "SKIP"
        base.note = "missing_smiles"
        return base
    try:
        Chem, Descriptors, rdMD = _rdkit()
        sub = Chem.MolFromSmiles(sub_s)
        prod = Chem.MolFromSmiles(prod_s)
        if sub is None or prod is None:
            base.status = "SKIP"
            base.note = "parse_fail"
            return base
    except Exception as e:
        base.status = "SKIP"
        base.note = f"rdkit:{type(e).__name__}"
        return base

    dsym = _delta_formula_symbols(sub, prod)
    dO, dC = dsym.get("O", 0), dsym.get("C", 0)
    dmass = float(Descriptors.ExactMolWt(prod) - Descriptors.ExactMolWt(sub))
    ring_s = int(rdMD.CalcNumRings(sub))
    ring_p = int(rdMD.CalcNumRings(prod))

    if mode == "global_mcs":
        spec = FamilySpec(
            "global_mcs",
            mcs_threshold=0.75,
            ring_matches_ring_only=True,
            complete_rings_only=True,
            mcs_veto=True,
            mcs_mode="min",
        )
        base.validation_family = spec.name
        base.mcs_threshold = spec.mcs_threshold
        base.mcs_veto = True
        base.dispatch_reason = "global_mcs_0.75"

    elif use_dispatcher and _is_fuzzy_label(reaction_type):
        inferred = dispatch_from_structure(sub, prod, dC, dO, dmass, ring_s, ring_p)
        if inferred is not None:
            spec, ntype, reason = inferred
            base.normalized_type = ntype
            base.validation_family = spec.name
            base.mcs_threshold = spec.mcs_threshold
            base.mcs_veto = spec.mcs_veto
            base.dispatch_reason = reason
        else:
            base.status = "REVIEW"
            base.subtype = "structure_unclassified"
            base.note = f"fuzzy label {reaction_type!r}; Δrings={ring_p - ring_s} ΔC={dC} ΔO={dO} Δmass={dmass:.3f}"
            base.dispatch_reason = "no_structural_route"
            return base
    elif (not use_dispatcher) and _is_fuzzy_label(reaction_type):
        spec = route_family(reaction_type or ntype)
        base.validation_family = spec.name
        base.mcs_threshold = spec.mcs_threshold
        base.mcs_veto = spec.mcs_veto
        base.dispatch_reason = "dispatcher_off"

    n_mcs, c_s, c_p = compute_mcs_coverage(
        sub_s,
        prod_s,
        ring_matches_ring_only=spec.ring_matches_ring_only,
        complete_rings_only=spec.complete_rings_only,
        timeout=timeout,
    )
    cov = _coverage_for_family(c_s, c_p, spec)
    need_rc = use_type_rules and mode not in {"global_mcs", "dispatcher_lite"}
    if need_rc:
        rc = extract_reaction_center(
            sub_s,
            prod_s,
            timeout=timeout,
            ring_matches_ring_only=spec.ring_matches_ring_only,
            complete_rings_only=spec.complete_rings_only,
        )
        base.rc_sub_atoms = list(rc.atoms)
        base.rc_prod_atoms = list(rc.prod_atoms)
        base.som_labels = ",".join(str(i) for i in rc.atoms)
    else:
        rc = None

    base.mcs_coverage = cov
    base.mcs_coverage_sub = c_s
    base.mcs_coverage_prod = c_p

    if spec.mcs_veto and (cov is None or cov < spec.mcs_threshold):
        extra = f" dispatch:{base.dispatch_reason}" if base.dispatch_reason else ""
        # True hydroxylation mass but MCS collapsed: tautomer / aromaticity retry.
        if use_normalize and spec.name == "oxygenation" and abs(dmass - 15.99491) < 0.6:
            n2, cs2, cp2 = compute_mcs_coverage(
                sub_s,
                prod_s,
                ring_matches_ring_only=False,
                complete_rings_only=False,
                timeout=timeout,
            )
            cov2 = None if cs2 is None or cp2 is None else min(cs2, cp2)
            if cov2 is not None and cov2 >= spec.mcs_threshold:
                cov = cov2
                base.mcs_coverage = cov2
                base.mcs_coverage_sub = cs2
                base.mcs_coverage_prod = cp2
                base.note = f"mcs_tautomer_retry={cov2:.4f}"
            else:
                base.status = "FAIL"
                base.note = f"scaffold_mcs={cov} tautomer={cov2} family={spec.name} thr={spec.mcs_threshold}{extra}"
                return base
        elif use_mass_triage and spec.name == "oxygenation" and (dmass > 50.0 or dmass < -10.0):
            base.status = "REVIEW"
            base.subtype = "name_structure_mismatch"
            base.note = f"hydroxylation MCS fail with absurd Δmass={dmass:.3f}; keep REVIEW (do not relax MCS)"
            return base
        else:
            base.status = "FAIL"
            base.note = f"scaffold_mcs={cov} family={spec.name} thr={spec.mcs_threshold}{extra}"
            return base

    if mode in {"global_mcs", "dispatcher_lite"} or not use_type_rules:
        base.status = "PASS"
        base.subtype = f"{mode}_mcs_pass"
        base.note = f"mcs={cov} family={spec.name} (type assertions off)"
        return base

    if spec.name == "oxygenation":
        if ntype == "Epoxidation":
            return _assert_epoxidation(base, sub, prod, dO, dC, ring_s, ring_p, rc)
        if ntype == "Desaturation":
            if abs(dmass + DMASS_H2) < 0.4 or (
                _cc_double_count(prod) > _cc_double_count(sub) and dO == 0
            ):
                base.status = "PASS"
                base.subtype = "desaturation"
                base.note = f"Δmass={dmass:.3f}"
                return base
            base.status = "REVIEW"
            base.note = "desaturation_unconfirmed"
            return base
        hit = _assert_hydroxylation(base, sub, prod, dO, dC, dmass, rc)
        if hit.status == "PASS":
            oh_s, oh_p = _oh_smarts(sub), _oh_smarts(prod)
            if hit.subtype == "standard_hydroxylation" and oh_p <= oh_s and dO == 1:
                hit.note = f"{hit.note}; [OX2H] {oh_s}→{oh_p}"
        return hit

    if spec.name == "chain_trim":
        if ntype == "Decarboxylation" or "decarbox" in (reaction_type or "").lower():
            return _assert_decarboxylation(base, sub, prod, dC, dO, dmass)
        return _assert_demethylation(base, sub, prod, dC, rc)

    if spec.name == "cyclization":
        return _assert_cyclization_family(base, sub, prod, ring_s, ring_p, dmass, dO, dC, cov)

    if spec.name == "rearrangement":
        return _assert_rearrangement_family(base, sub, prod, ring_s, ring_p, dmass, cov)

    if spec.name == "cleavage":
        return _assert_cleavage_family(base, sub, prod, c_s, c_p, spec)

    base.status = "REVIEW"
    base.subtype = "no_specialized_rule"
    base.note = f"no_specialized_rule type={reaction_type!r} mcs={cov}"
    return base


def _assert_decarboxylation(base: TypeAssertResult, sub, prod, dC: int, dO: int, dmass: float) -> TypeAssertResult:
    cooh_s, cooh_p = _carboxyl_count(sub), _carboxyl_count(prod)
    if cooh_s > cooh_p and dC <= -1 and dO <= -1:
        base.status = "PASS"
        base.subtype = "decarboxylation"
        base.note = f"COOH {cooh_s}→{cooh_p} dC={dC} dO={dO} Δ={dmass:.3f}"
        return base
    if dC == -1 and dO == -2:
        base.status = "PASS"
        base.subtype = "CO2_loss"
        base.note = f"Δ={dmass:.3f}"
        return base
    base.status = "REVIEW"
    base.note = f"decarboxylation_unconfirmed COOH {cooh_s}→{cooh_p}"
    return base


def _assert_cyclization_family(
    base: TypeAssertResult,
    sub,
    prod,
    ring_s: int,
    ring_p: int,
    dmass: float,
    dO: int,
    dC: int,
    cov: float | None,
) -> TypeAssertResult:
    sizes_s = _ring_size_multiset(sub)
    sizes_p = _ring_size_multiset(prod)
    mcs_note = f"mcs={cov}" if cov is not None else "mcs=na"

    if _is_dimer(sub, prod):
        base.status = "PASS"
        base.subtype = "dimerization_or_coupling"
        base.note = f"heavy {_heavy(sub)}→{_heavy(prod)} rings {ring_s}→{ring_p} Δ={dmass:.3f} {mcs_note}"
        return base

    if ring_p > ring_s:
        if abs(dmass + DMASS_H2) < 0.45 and dC == 0:
            base.status = "PASS"
            base.subtype = "oxidative_cyclization"
            base.note = f"RingCount {ring_s}→{ring_p} Δmass={dmass:.3f} (~-2H) {mcs_note}"
            return base
        if dO == 1 and dC == 0 and abs(dmass - (15.9949 - DMASS_H2)) < 0.5:
            base.status = "PASS"
            base.subtype = "oxa_cyclization"
            base.note = f"RingCount+ O-bridge Δmass={dmass:.3f} {mcs_note}"
            return base
        base.status = "REVIEW"
        base.subtype = "cyclization_ring_increase"
        base.note = f"RingCount {ring_s}→{ring_p} sizes {sizes_s}→{sizes_p} Δ={dmass:.3f} {mcs_note}"
        return base

    if cov is not None and cov >= 0.50 and abs(dmass + DMASS_H2) < 0.45:
        base.status = "REVIEW"
        base.subtype = "coupling_no_new_sssr"
        base.note = f"Δ-2H but rings {ring_s}→{ring_p}; intramolecular coupling without new SSSR? {mcs_note}"
        return base

    base.status = "FAIL"
    base.note = f"cyclization requires RingCount increase ({ring_s}→{ring_p}) {mcs_note}"
    return base


def _assert_rearrangement_family(
    base: TypeAssertResult,
    sub,
    prod,
    ring_s: int,
    ring_p: int,
    dmass: float,
    cov: float | None,
) -> TypeAssertResult:
    sizes_s = _ring_size_multiset(sub)
    sizes_p = _ring_size_multiset(prod)
    mass_ok = abs(dmass) < 0.4 or abs(dmass - DMASS_H2O) < 0.4
    if not mass_ok:
        base.status = "REVIEW"
        base.note = f"rearrangement Δmass={dmass:.3f} not 0 or +18"
        return base
    if sizes_s != sizes_p:
        return _assert_ring_change(base, sub, prod, ring_s, ring_p)
    if ring_s != ring_p:
        return _assert_ring_change(base, sub, prod, ring_s, ring_p)
    base.status = "REVIEW"
    base.note = f"mass conserved but ring sizes unchanged {sizes_s} mcs={cov}"
    return base


def _assert_cleavage_family(
    base: TypeAssertResult,
    sub,
    prod,
    c_s: float | None,
    c_p: float | None,
    spec: FamilySpec,
) -> TypeAssertResult:
    subset = _product_is_subset(sub, prod)
    if subset or (c_p is not None and c_p >= spec.mcs_threshold and _heavy(prod) < _heavy(sub)):
        base.status = "PASS"
        base.subtype = "product_subset_of_substrate"
        base.note = f"C_P={c_p} C_S={c_s} subset={subset}"
        return base
    if c_p is not None and c_p >= 0.50 and _heavy(prod) < _heavy(sub):
        base.status = "REVIEW"
        base.subtype = "possible_cleavage"
        base.note = f"C_P={c_p} C_S={c_s} subset={subset}"
        return base
    base.status = "FAIL"
    base.note = f"cleavage needs product as substrate subset C_P={c_p} subset={subset}"
    return base
