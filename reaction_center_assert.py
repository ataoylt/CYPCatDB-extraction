"""Reaction-type assertions routed by chem_validation_router.

Each P450 family has its own MCS flags and topology rules. Cyclization is
not killed by MCS ≥ 75%. ΔMass is advisory except where a family locks it
(e.g. oxidative cyclization ≈ −2.0156 Da).
"""

from __future__ import annotations

from dataclasses import dataclass, field

from pcie_reaction_center import ReactionCenter, extract_reaction_center
from reaction_chem_consistency import MCS_PASS_MIN, compute_mcs_coverage


@dataclass
class TypeAssertResult:
    reported_type: str = ""
    normalized_type: str = ""
    validation_family: str = ""
    status: str = "SKIP"  # PASS | FAIL | REVIEW | SKIP | RULE_PENDING
    subtype: str = ""
    note: str = ""
    mcs_coverage: float | None = None
    mcs_coverage_sub: float | None = None
    mcs_coverage_prod: float | None = None
    mcs_threshold: float | None = None
    mcs_veto: bool = True
    dispatch_reason: str = ""
    rc_sub_atoms: list[int] = field(default_factory=list)
    rc_prod_atoms: list[int] = field(default_factory=list)
    som_labels: str = ""  # substrate atom indices for SoM training

    def as_dict(self) -> dict[str, str]:
        cov = "" if self.mcs_coverage is None else f"{self.mcs_coverage:.4f}"
        thr = "" if self.mcs_threshold is None else f"{self.mcs_threshold:.2f}"
        return {
            "rc_assert_type": self.normalized_type,
            "validation_family": self.validation_family,
            "rc_assert_status": self.status,
            "rc_assert_subtype": self.subtype,
            "rc_assert_note": self.note,
            "rc_assert_mcs": cov,
            "mcs_threshold": thr,
            "mcs_veto": "Y" if self.mcs_veto else "N",
            "dispatch_reason": self.dispatch_reason,
            "rc_sub_atoms": ",".join(str(i) for i in self.rc_sub_atoms),
            "rc_prod_atoms": ",".join(str(i) for i in self.rc_prod_atoms),
            "som_atom_idx": self.som_labels or ",".join(str(i) for i in self.rc_sub_atoms),
        }


def normalize_assert_type(reaction_type: str) -> str:
    s = (reaction_type or "").strip().lower().replace("_", " ").replace("-", " ")
    if any(x in s for x in ("cycliz", "cyclis", "coupling", "coupl", "dimer", "ring closure", "aryl aryl", "c c bond formation")):
        return "Cyclization"
    if "hydrox" in s or "n-oxid" in s or "s-oxid" in s or "n oxid" in s or "s oxid" in s:
        return "Hydroxylation"
    if "epox" in s:
        return "Epoxidation"
    if "decarbox" in s:
        return "Decarboxylation"
    if "demethyl" in s:
        return "Demethylation"
    if "dealkyl" in s:
        return "Dealkylation"
    if any(x in s for x in ("cleavage", "c c bond")):
        return "Cleavage"
    if any(x in s for x in ("ring expansion", "ring contraction", "rearrang", "isomer")):
        return "Rearrangement"
    if "desatur" in s:
        return "Desaturation"
    if s in {"oxidation", "other", "unknown", ""}:
        return "OxidationLike"
    return (reaction_type or "").strip() or "Unknown"


def _rdkit():
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors

    return Chem, Descriptors, rdMolDescriptors


def _oh_count(mol) -> int:
    n = 0
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 8:
            continue
        if atom.GetTotalNumHs() >= 1 and atom.GetDegree() <= 2:
            if any(b.GetBondTypeAsDouble() >= 2 for b in atom.GetBonds()):
                continue
            n += 1
    return n


def _carbonyl_count(mol) -> int:
    n = 0
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 8:
            continue
        if any(b.GetBondTypeAsDouble() >= 2 for b in atom.GetBonds()):
            n += 1
    return n


def _cc_double_count(mol) -> int:
    n = 0
    for bond in mol.GetBonds():
        if bond.GetBondTypeAsDouble() < 1.9:
            continue
        a, b = bond.GetBeginAtom(), bond.GetEndAtom()
        if a.GetAtomicNum() == 6 and b.GetAtomicNum() == 6:
            n += 1
    return n


def _epoxide_rings(mol) -> int:
    n = 0
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) != 3:
            continue
        atoms = [mol.GetAtomWithIdx(i) for i in ring]
        n_o = sum(a.GetAtomicNum() == 8 for a in atoms)
        n_c = sum(a.GetAtomicNum() == 6 for a in atoms)
        if n_o == 1 and n_c == 2:
            n += 1
    return n


def _vicinal_diol(mol) -> bool:
    carbons: list[int] = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 8 or atom.GetTotalNumHs() < 1 or atom.GetDegree() != 1:
            continue
        nb = atom.GetNeighbors()[0]
        if nb.GetAtomicNum() == 6:
            carbons.append(nb.GetIdx())
    for i, ci in enumerate(carbons):
        for cj in carbons[i + 1 :]:
            if mol.GetBondBetweenAtoms(ci, cj) is not None:
                return True
    return False


def _methoxy_or_nme(mol) -> int:
    Chem, _, _ = _rdkit()
    patt = Chem.MolFromSmarts("[O,N][CH3]")
    if patt is None:
        return 0
    return len(mol.GetSubstructMatches(patt))


def _delta_formula_symbols(sub, prod) -> dict[str, int]:
    from collections import Counter

    def counts(mol):
        c: Counter[str] = Counter()
        for a in mol.GetAtoms():
            if a.GetAtomicNum() > 1:
                c[a.GetSymbol()] += 1
        return c

    fs, fp = counts(sub), counts(prod)
    keys = set(fs) | set(fp)
    return {k: fp.get(k, 0) - fs.get(k, 0) for k in keys}


def _scaffold_ok(
    c_s: float | None,
    c_p: float | None,
    *,
    threshold: float = MCS_PASS_MIN,
) -> tuple[bool, float | None]:
    if c_s is None or c_p is None:
        return False, None
    cov = min(c_s, c_p)
    return cov >= threshold, cov


def assert_reaction_pair(
    substrate_smiles: str,
    product_smiles: str,
    reaction_type: str,
    *,
    timeout: int = 5,
    mode: str = "full",
) -> TypeAssertResult:
    from chem_validation_router import validate_reaction_pair

    return validate_reaction_pair(
        substrate_smiles,
        product_smiles,
        reaction_type,
        timeout=timeout,
        mode=mode,  # type: ignore[arg-type]
    )


def _assert_hydroxylation(base: TypeAssertResult, sub, prod, dO: int, dC: int, dmass: float, rc: ReactionCenter) -> TypeAssertResult:
    oh_s, oh_p = _oh_count(sub), _oh_count(prod)
    co_s, co_p = _carbonyl_count(sub), _carbonyl_count(prod)
    # Standard C–H → C–OH (+O, ≈+16)
    if dO == 1 and dC == 0 and oh_p > oh_s:
        base.status = "PASS"
        base.subtype = "standard_hydroxylation"
        base.note = f"+O Δmass={dmass:.3f}"
        return base
    # Gem-diol collapse to ketone / alcohol dehydrogenase-like CYP (≈−2, no extra O)
    if dO == 0 and dC == 0 and co_p > co_s:
        base.status = "PASS"
        base.subtype = "hydroxylation_to_ketone"
        base.note = f"carbonyl+ Δmass={dmass:.3f}"
        return base
    # Dehydration then hydroxylation, or allylic OH relocation (Δ≈0)
    if dO == 0 and dC == 0 and abs(dmass) < 0.4:
        if oh_p >= 1 and (rc.bond_changes or oh_s != oh_p or _cc_double_count(sub) != _cc_double_count(prod)):
            base.status = "PASS"
            base.subtype = "rearrangement_or_net_zero"
            base.note = "Δmass≈0 local OH/unsaturation shift"
            return base
    # Methyl → aldehyde / alcohol → ketone: +O −H2 ≈ +13.979
    if dC == 0 and dO == 1 and abs(dmass - (15.99491 - 2.01565)) < 0.45:
        if co_p > co_s:
            base.status = "PASS"
            base.subtype = "methyl_to_carbonyl"
            base.note = f"+14 Δmass={dmass:.3f} carbonyl {co_s}→{co_p}"
            return base
        base.status = "PASS"
        base.subtype = "oxo_from_CH2"
        base.note = f"+14 Δmass={dmass:.3f}"
        return base
    # Methyl → carboxylic acid (three-shot oxidation): +2O −H2 ≈ +29.974
    if dC == 0 and dO == 2 and abs(dmass - (2 * 15.99491 - 2.01565)) < 0.5:
        Chem, _, _ = _rdkit()
        cooh = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
        n_cooh_s = len(sub.GetSubstructMatches(cooh)) if cooh is not None else 0
        n_cooh_p = len(prod.GetSubstructMatches(cooh)) if cooh is not None else 0
        if n_cooh_p > n_cooh_s or co_p > co_s:
            base.status = "PASS"
            base.subtype = "methyl_to_carboxyl"
            base.note = f"+30 Δmass={dmass:.3f} COOH {n_cooh_s}→{n_cooh_p}"
            return base
        base.status = "PASS"
        base.subtype = "double_oxygen_insertion"
        base.note = f"+30 Δmass={dmass:.3f}"
        return base
    # Dihydroxylation (+2O) after ruling out carboxyl three-shot
    if dO >= 2 and dC == 0:
        base.status = "PASS"
        base.subtype = "polyhydroxylation"
        base.note = f"+O{dO}"
        return base
    if dO == 1:
        base.status = "PASS"
        base.subtype = "oxygen_insertion"
        base.note = "plus oxygen, scaffold locked"
        return base
    base.status = "REVIEW"
    base.note = f"hydroxylation_unconfirmed dO={dO} dC={dC} Δ={dmass:.3f}"
    return base


def _assert_epoxidation(
    base: TypeAssertResult,
    sub,
    prod,
    dO: int,
    dC: int,
    ring_s: int,
    ring_p: int,
    rc: ReactionCenter,
) -> TypeAssertResult:
    ep_s, ep_p = _epoxide_rings(sub), _epoxide_rings(prod)
    if ep_p > ep_s and dC == 0:
        base.status = "PASS"
        base.subtype = "epoxide_ring"
        base.note = "new oxirane"
        return base
    if dO == 1 and dC == 0 and ring_p > ring_s and _cc_double_count(prod) < _cc_double_count(sub):
        base.status = "PASS"
        base.subtype = "epoxidation_by_ring"
        base.note = "C=C consumed, ring+O"
        return base
    # Epoxide opened to vicinal diol (+18)
    if dO == 1 and dC == 0 and _vicinal_diol(prod) and not _vicinal_diol(sub):
        base.status = "PASS"
        base.subtype = "epoxide_hydrolysis"
        base.note = "vicinal diol"
        return base
    if dO == 1 and dC == 0:
        base.status = "REVIEW"
        base.subtype = "plus_oxygen"
        base.note = "plus O without clear oxirane"
        return base
    base.status = "FAIL"
    base.note = f"epoxidation_mismatch dO={dO} rings {ring_s}→{ring_p}"
    return base


def _assert_demethylation(base: TypeAssertResult, sub, prod, dC: int, rc: ReactionCenter) -> TypeAssertResult:
    if dC >= 0:
        base.status = "FAIL"
        base.note = f"demethylation needs carbon loss, dC={dC}"
        return base
    me_s, me_p = _methoxy_or_nme(sub), _methoxy_or_nme(prod)
    if me_s > me_p:
        base.status = "PASS"
        base.subtype = "O_or_N_demethylation"
        base.note = f"MeX {me_s}→{me_p} dC={dC}"
        return base
    if dC == -1:
        base.status = "PASS"
        base.subtype = "C1_loss"
        base.note = "lost one carbon; O/N-Me SMARTS not required"
        return base
    base.status = "REVIEW"
    base.note = f"carbon_loss={dC} methoxy {me_s}→{me_p}"
    return base


def _assert_ring_change(base: TypeAssertResult, sub, prod, ring_s: int, ring_p: int) -> TypeAssertResult:
    sizes_s = sorted(len(r) for r in sub.GetRingInfo().AtomRings())
    sizes_p = sorted(len(r) for r in prod.GetRingInfo().AtomRings())
    if ring_p == ring_s - 1:
        base.status = "PASS"
        base.subtype = "ring_opening"
        base.note = f"rings {sizes_s}→{sizes_p}"
        return base
    if ring_p == ring_s and sizes_s != sizes_p:
        base.status = "PASS"
        base.subtype = "ring_expansion_or_contraction"
        base.note = f"rings {sizes_s}→{sizes_p}"
        return base
    if ring_p == ring_s + 1:
        base.status = "PASS"
        base.subtype = "cyclization"
        base.note = f"rings {sizes_s}→{sizes_p}"
        return base
    base.status = "REVIEW"
    base.note = f"ring_count {ring_s}→{ring_p}"
    return base
