"""
Atom mapping for catalytic events — RXNMapper + RDKit MCS with conflict quarantine.

Stage 2b of catalytic_event_pipeline: given canonical substrate/product SMILES,
returns reaction-center atom indices and changed bonds suitable for reaction_center_table.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Any

logger = logging.getLogger(__name__)

# Minimum RXNMapper confidence to accept without MCS cross-check escalation
RXNMAPPER_MIN_CONFIDENCE = 0.25
# Jaccard threshold on substrate reaction-center atom sets (RXN vs MCS)
RC_JACCARD_MIN = 0.5

_BOND_ORDER = {1: "SINGLE", 2: "DOUBLE", 3: "TRIPLE", 1.5: "AROMATIC"}


@dataclass
class AtomMappingResult:
    sub_atom_idx: list[int] = field(default_factory=list)
    prod_atom_idx: list[int] = field(default_factory=list)
    changed_bonds: list[dict[str, Any]] = field(default_factory=list)
    mapping_method: str = "none"
    is_conflict: bool = False
    conflict_reason: str = ""
    rxnmapper_confidence: float | None = None
    mapped_rxn: str = ""
    sub_to_prod_mcs: dict[int, int] = field(default_factory=dict)
    ok: bool = False

    def to_reaction_center_draft(self):
        from catalytic_event_schema import ReactionCenterDraft

        return ReactionCenterDraft(
            sub_atom_idx=self.sub_atom_idx,
            prod_atom_idx=self.prod_atom_idx,
            changed_bonds=self.changed_bonds or None,
            mapping_method=self.mapping_method[:64],
            is_conflict=self.is_conflict,
        )


def _require_rdkit():
    from rdkit import Chem
    from rdkit.Chem import rdFMCS

    return Chem, rdFMCS


def _mol_from_smiles(smiles: str):
    Chem, _ = _require_rdkit()
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"invalid_smiles:{smiles[:40]}")
    return mol


def _atom_env_key(mol, idx: int) -> tuple:
    """Fingerprint local atom environment for change detection."""
    Chem, _ = _require_rdkit()
    atom = mol.GetAtomWithIdx(idx)
    nbrs = tuple(sorted((n.GetIdx(), int(mol.GetBondBetweenAtoms(idx, n.GetIdx()).GetBondTypeAsDouble())) for n in atom.GetNeighbors()))
    return (
        atom.GetSymbol(),
        atom.GetFormalCharge(),
        atom.GetTotalNumHs(includeNeighbors=True),
        atom.GetIsAromatic(),
        nbrs,
    )


def _parse_mapped_side(mapped_smiles: str) -> tuple[Any, dict[int, int]]:
    """Parse RXNMapper mapped SMILES fragment → (mol, map_num → atom_idx)."""
    Chem, _ = _require_rdkit()
    mol = Chem.MolFromSmiles(mapped_smiles)
    if mol is None:
        raise ValueError("mapped_smiles_parse_failed")
    mp: dict[int, int] = {}
    for atom in mol.GetAtoms():
        m = atom.GetAtomMapNum()
        if m:
            mp[m] = atom.GetIdx()
    return mol, mp


def _extract_changed_from_mapped_rxn(mapped_rxn: str) -> tuple[list[int], list[int], list[dict[str, Any]]]:
    """Derive reaction-center atoms and bond changes from RXNMapper mapped_rxn."""
    Chem, _ = _require_rdkit()
    if ">>" not in mapped_rxn:
        raise ValueError("missing_rxn_arrow")
    left, right = mapped_rxn.split(">>", 1)
    mol_sub, map_sub = _parse_mapped_side(left)
    mol_prod, map_prod = _parse_mapped_side(right)

    shared = set(map_sub) & set(map_prod)
    changed_maps: set[int] = set()
    changed_bonds: list[dict[str, Any]] = []

    for m in shared:
        si, pi = map_sub[m], map_prod[m]
        if _atom_env_key(mol_sub, si) != _atom_env_key(mol_prod, pi):
            changed_maps.add(m)

    # Bonds whose endpoints are both mapped and bond orders differ
    for bond in mol_sub.GetBonds():
        a1, a2 = bond.GetBeginAtom(), bond.GetEndAtom()
        m1, m2 = a1.GetAtomMapNum(), a2.GetAtomMapNum()
        if not m1 or not m2 or m1 not in map_prod or m2 not in map_prod:
            continue
        p1, p2 = map_prod[m1], map_prod[m2]
        pb = mol_prod.GetBondBetweenAtoms(p1, p2)
        if pb is None:
            changed_maps.update({m1, m2})
            changed_bonds.append(
                {
                    "sub_a": a1.GetIdx(),
                    "sub_b": a2.GetIdx(),
                    "prod_a": p1,
                    "prod_b": p2,
                    "order_before": _BOND_ORDER.get(bond.GetBondTypeAsDouble(), "UNKNOWN"),
                    "order_after": None,
                    "change": "bond_removed",
                }
            )
            continue
        bo_s = bond.GetBondTypeAsDouble()
        bo_p = pb.GetBondTypeAsDouble()
        if abs(bo_s - bo_p) > 0.01:
            changed_maps.update({m1, m2})
            changed_bonds.append(
                {
                    "sub_a": a1.GetIdx(),
                    "sub_b": a2.GetIdx(),
                    "prod_a": p1,
                    "prod_b": p2,
                    "order_before": _BOND_ORDER.get(bo_s, "UNKNOWN"),
                    "order_after": _BOND_ORDER.get(bo_p, "UNKNOWN"),
                    "change": "bond_order_change",
                }
            )

    # New atoms in product (e.g. hydroxyl oxygen) — map nums only on product side
    prod_only = set(map_prod) - set(map_sub)
    for m in prod_only:
        changed_maps.add(m)
        pi = map_prod[m]
        changed_bonds.append(
            {
                "sub_a": None,
                "sub_b": None,
                "prod_a": pi,
                "prod_b": None,
                "change": "atom_added",
                "symbol": mol_prod.GetAtomWithIdx(pi).GetSymbol(),
            }
        )

    sub_rc = sorted({map_sub[m] for m in changed_maps if m in map_sub})
    prod_rc = sorted({map_prod[m] for m in changed_maps if m in map_prod})
    prod_rc = sorted(set(prod_rc) | {map_prod[m] for m in prod_only})

    if not sub_rc and not prod_rc:
        for m in shared:
            si, pi = map_sub[m], map_prod[m]
            if mol_sub.GetAtomWithIdx(si).GetDegree() != mol_prod.GetAtomWithIdx(pi).GetDegree():
                sub_rc.append(si)
                prod_rc.append(pi)
        sub_rc = sorted(set(sub_rc))
        prod_rc = sorted(set(prod_rc))

    sub_rc, prod_rc = _minimize_rc(mol_sub, mol_prod, sub_rc, prod_rc, changed_bonds)
    return sub_rc, prod_rc, changed_bonds


def _neighbors_within(mol, seed: set[int], radius: int = 1) -> set[int]:
    out = set(seed)
    frontier = set(seed)
    for _ in range(radius):
        nxt: set[int] = set()
        for idx in frontier:
            atom = mol.GetAtomWithIdx(idx)
            for nbr in atom.GetNeighbors():
                nxt.add(nbr.GetIdx())
        out |= nxt
        frontier = nxt
    return out


def _minimize_rc(
    mol_sub,
    mol_prod,
    sub_rc: list[int],
    prod_rc: list[int],
    changed_bonds: list[dict[str, Any]],
) -> tuple[list[int], list[int]]:
    """Keep local reaction center: bond endpoints, added atoms, 1-hop neighbors."""
    sub_seed: set[int] = set()
    prod_seed: set[int] = set()
    for b in changed_bonds:
        if b.get("sub_a") is not None:
            sub_seed.add(int(b["sub_a"]))
        if b.get("sub_b") is not None:
            sub_seed.add(int(b["sub_b"]))
        if b.get("prod_a") is not None:
            prod_seed.add(int(b["prod_a"]))
        if b.get("prod_b") is not None:
            prod_seed.add(int(b["prod_b"]))
        if b.get("change") == "atom_added" and b.get("prod_a") is not None:
            pi = int(b["prod_a"])
            prod_seed.add(pi)
            atom = mol_prod.GetAtomWithIdx(pi)
            for nbr in atom.GetNeighbors():
                prod_seed.add(nbr.GetIdx())

    if not sub_seed and not prod_seed:
        sub_seed = set(sub_rc)
        prod_seed = set(prod_rc)

    sub_out = _neighbors_within(mol_sub, sub_seed, radius=1) if sub_seed else set()
    prod_out = _neighbors_within(mol_prod, prod_seed, radius=1) if prod_seed else set()
    return sorted(sub_out), sorted(prod_out)


def _map_rdkit_mcs(sub_smiles: str, prod_smiles: str) -> tuple[list[int], list[int], list[dict[str, Any]], dict[int, int]]:
    """RDKit MCS atom correspondence + reaction-center heuristics."""
    Chem, rdFMCS = _require_rdkit()
    mol_sub = _mol_from_smiles(sub_smiles)
    mol_prod = _mol_from_smiles(prod_smiles)

    mcs = rdFMCS.FindMCS(
        [mol_sub, mol_prod],
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        timeout=30,
    )
    if not mcs.smartsString:
        return [], [], [], {}

    core = Chem.MolFromSmarts(mcs.smartsString)
    if core is None:
        return [], [], [], {}

    match_sub = mol_sub.GetSubstructMatch(core)
    match_prod = mol_prod.GetSubstructMatch(core)
    if not match_sub or not match_prod or len(match_sub) != len(match_prod):
        return [], [], [], {}

    sub_to_prod = {match_sub[i]: match_prod[i] for i in range(len(match_sub))}

    sub_rc: list[int] = []
    prod_rc: list[int] = []
    changed_bonds: list[dict[str, Any]] = []

    for si, pi in sub_to_prod.items():
        if _atom_env_key(mol_sub, si) != _atom_env_key(mol_prod, pi):
            sub_rc.append(si)
            prod_rc.append(pi)

    # Product heavy atoms outside MCS (e.g. newly added OH)
    mcs_prod = set(match_prod)
    for pi in range(mol_prod.GetNumAtoms()):
        if pi in mcs_prod:
            continue
        prod_rc.append(pi)
        changed_bonds.append(
            {
                "sub_a": None,
                "sub_b": None,
                "prod_a": pi,
                "prod_b": None,
                "change": "atom_added",
                "symbol": mol_prod.GetAtomWithIdx(pi).GetSymbol(),
                "source": "RDKit_MCS",
            }
        )
        for nbr in mol_prod.GetAtomWithIdx(pi).GetNeighbors():
            if nbr.GetIdx() in sub_to_prod.values() or nbr.GetIdx() in mcs_prod:
                prod_rc.append(nbr.GetIdx())
                # Map attachment carbon back to substrate when possible
                for si, pi_map in sub_to_prod.items():
                    if pi_map == nbr.GetIdx():
                        sub_rc.append(si)

    seen_pairs: set[tuple[int, int]] = set()
    for bond in mol_sub.GetBonds():
        si, sj = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if si not in sub_to_prod or sj not in sub_to_prod:
            continue
        key = (min(si, sj), max(si, sj))
        if key in seen_pairs:
            continue
        seen_pairs.add(key)
        pi, pj = sub_to_prod[si], sub_to_prod[sj]
        b_prod = mol_prod.GetBondBetweenAtoms(pi, pj)
        if b_prod is None:
            continue
        bo_s = bond.GetBondTypeAsDouble()
        bo_p = b_prod.GetBondTypeAsDouble()
        if abs(bo_s - bo_p) > 0.01:
            sub_rc.extend([si, sj])
            prod_rc.extend([pi, pj])
            changed_bonds.append(
                {
                    "sub_a": si,
                    "sub_b": sj,
                    "prod_a": pi,
                    "prod_b": pj,
                    "order_before": _BOND_ORDER.get(bo_s, "UNKNOWN"),
                    "order_after": _BOND_ORDER.get(bo_p, "UNKNOWN"),
                    "change": "bond_order_change",
                    "source": "RDKit_MCS",
                }
            )

    sub_rc = sorted(set(sub_rc))
    prod_rc = sorted(set(prod_rc))
    sub_rc, prod_rc = _minimize_rc(mol_sub, mol_prod, sub_rc, prod_rc, changed_bonds)
    return sub_rc, prod_rc, changed_bonds, sub_to_prod


def _jaccard(a: set[int], b: set[int]) -> float:
    if not a and not b:
        return 1.0
    if not a or not b:
        return 0.0
    return len(a & b) / len(a | b)


def _mapping_disagreement(
    sub_to_prod_mcs: dict[int, int],
    map_sub: dict[int, int],
    map_prod: dict[int, int],
    sub_rc_rxn: set[int],
    sub_rc_mcs: set[int],
) -> bool:
    """True when mapped atom pairs disagree on attachment site for the reaction center."""
    if not sub_rc_rxn or not sub_rc_mcs:
        return False
    overlap = sub_rc_rxn & sub_rc_mcs
    if overlap:
        return len(overlap) / max(len(sub_rc_rxn | sub_rc_mcs), 1) < 0.25
    # No overlap at all on substrate RC — check map-num consistency for env-changed atoms
    disagreements = 0
    checks = 0
    for m, si in map_sub.items():
        if m not in map_prod or si not in sub_to_prod_mcs:
            continue
        if si not in sub_rc_rxn and si not in sub_rc_mcs:
            continue
        checks += 1
        if sub_to_prod_mcs[si] != map_prod[m]:
            disagreements += 1
    if checks == 0:
        return len(sub_rc_rxn & sub_rc_mcs) == 0 and bool(sub_rc_rxn) and bool(sub_rc_mcs)
    return disagreements / checks > 0.5


def map_rdkit_mcs_only(sub_smiles: str, prod_smiles: str) -> AtomMappingResult:
    try:
        sub_rc, prod_rc, bonds, sub_to_prod = _map_rdkit_mcs(sub_smiles, prod_smiles)
        return AtomMappingResult(
            sub_atom_idx=sub_rc,
            prod_atom_idx=prod_rc,
            changed_bonds=bonds,
            mapping_method="RDKit_MCS",
            sub_to_prod_mcs=sub_to_prod,
            ok=bool(sub_rc or prod_rc),
        )
    except Exception as exc:
        logger.warning("RDKit MCS failed: %s", exc)
        return AtomMappingResult(mapping_method="RDKit_MCS", conflict_reason=str(exc))


_RXNMAPPER_SINGLETON = None


def _get_rxnmapper():
    global _RXNMAPPER_SINGLETON
    if _RXNMAPPER_SINGLETON is None:
        from rxnmapper import RXNMapper

        _RXNMAPPER_SINGLETON = RXNMapper()
    return _RXNMAPPER_SINGLETON


def map_rxnmapper_only(sub_smiles: str, prod_smiles: str) -> AtomMappingResult:
    try:
        rxn = f"{sub_smiles}>>{prod_smiles}"
        mapper = _get_rxnmapper()
        out = mapper.get_attention_guided_atom_maps([rxn])
        if not out:
            return AtomMappingResult(mapping_method="RXNMapper", conflict_reason="empty_output")
        item = out[0]
        conf = float(item.get("confidence") or 0.0)
        mapped = item.get("mapped_rxn") or ""
        if not mapped or ">>" not in mapped:
            return AtomMappingResult(
                mapping_method="RXNMapper",
                rxnmapper_confidence=conf,
                conflict_reason="no_mapped_rxn",
            )
        sub_rc, prod_rc, bonds = _extract_changed_from_mapped_rxn(mapped)
        return AtomMappingResult(
            sub_atom_idx=sub_rc,
            prod_atom_idx=prod_rc,
            changed_bonds=bonds,
            mapping_method="RXNMapper",
            rxnmapper_confidence=conf,
            mapped_rxn=mapped,
            ok=bool(sub_rc or prod_rc),
        )
    except Exception as exc:
        logger.warning("RXNMapper failed: %s", exc)
        return AtomMappingResult(mapping_method="RXNMapper", conflict_reason=str(exc))


def backfill_substrate_rc_from_product(
    sub_smiles: str,
    prod_smiles: str,
    prod_atom_idx: list[int],
    *,
    sub_to_prod_mcs: dict[int, int] | None = None,
) -> list[int]:
    """
    Infer substrate reaction-center atoms when mappers only label the product side
    (common for aromatic hydroxylation: new OH detected, attachment C not mapped).
    """
    if not prod_atom_idx:
        return []
    try:
        if sub_to_prod_mcs is None:
            _, _, _, sub_to_prod_mcs = _map_rdkit_mcs(sub_smiles, prod_smiles)
        if not sub_to_prod_mcs:
            return []
        prod_to_sub = {pi: si for si, pi in sub_to_prod_mcs.items()}
        mol_prod = _mol_from_smiles(prod_smiles)
        inferred: set[int] = set()
        for pi in prod_atom_idx:
            atom = mol_prod.GetAtomWithIdx(int(pi))
            if atom.GetSymbol() == "O":
                for nbr in atom.GetNeighbors():
                    nidx = nbr.GetIdx()
                    if nidx in prod_to_sub:
                        inferred.add(prod_to_sub[nidx])
            elif int(pi) in prod_to_sub:
                inferred.add(prod_to_sub[int(pi)])
        if not inferred:
            for pi in prod_atom_idx:
                if int(pi) in prod_to_sub:
                    inferred.add(prod_to_sub[int(pi)])
        return sorted(inferred)
    except Exception as exc:
        logger.warning("substrate RC backfill failed: %s", exc)
        return []


def map_reaction_atoms(sub_smiles: str, prod_smiles: str) -> AtomMappingResult:
    """
    Dual-path atom mapping with conflict detection.

    1. Run RXNMapper and RDKit MCS independently.
    2. Compare reaction-center atom sets; flag is_conflict when they diverge.
    3. On conflict, still return both results but caller should quarantine.
    4. On agreement, prefer RXNMapper bonds (richer) with method RXNMapper+RDKit_MCS.
    """
    rxn_res = map_rxnmapper_only(sub_smiles, prod_smiles)
    mcs_res = map_rdkit_mcs_only(sub_smiles, prod_smiles)

    if not rxn_res.ok and not mcs_res.ok:
        return AtomMappingResult(
            mapping_method="failed",
            is_conflict=True,
            conflict_reason="both_mappers_failed",
            rxnmapper_confidence=rxn_res.rxnmapper_confidence,
        )

    if not rxn_res.ok:
        mcs_res.mapping_method = "RDKit_MCS_fallback"
        return mcs_res

    if not mcs_res.ok:
        if (rxn_res.rxnmapper_confidence or 0) < RXNMAPPER_MIN_CONFIDENCE:
            rxn_res.is_conflict = True
            rxn_res.conflict_reason = "low_rxnmapper_confidence_no_mcs"
        return rxn_res

    set_rxn = set(rxn_res.sub_atom_idx)
    set_mcs = set(mcs_res.sub_atom_idx)
    jacc = _jaccard(set_rxn, set_mcs)

    map_disagree = False
    if rxn_res.mapped_rxn and mcs_res.sub_to_prod_mcs:
        try:
            left, right = rxn_res.mapped_rxn.split(">>", 1)
            _, map_sub = _parse_mapped_side(left)
            _, map_prod = _parse_mapped_side(right)
            map_disagree = _mapping_disagreement(
                mcs_res.sub_to_prod_mcs, map_sub, map_prod, set_rxn, set_mcs
            )
        except Exception:
            map_disagree = False

    is_conflict = False
    reasons = []
    if set_rxn and set_mcs:
        if jacc < RC_JACCARD_MIN:
            is_conflict = True
            reasons.append(f"rc_jaccard={jacc:.2f}")
        if map_disagree:
            is_conflict = True
            reasons.append("rc_site_mismatch")
    elif set_rxn and not set_mcs:
        if (rxn_res.rxnmapper_confidence or 0) < RXNMAPPER_MIN_CONFIDENCE:
            is_conflict = True
            reasons.append("mcs_empty_low_conf_rxn")
    elif set_mcs and not set_rxn:
        is_conflict = True
        reasons.append("rxn_empty_mcs_only")

    if (rxn_res.rxnmapper_confidence or 0) < RXNMAPPER_MIN_CONFIDENCE and not set_mcs:
        is_conflict = True
        reasons.append(f"low_conf={rxn_res.rxnmapper_confidence:.2f}")

    method = "RXNMapper+RDKit_MCS" if not is_conflict else "RXNMapper_vs_MCS_conflict"
    merged_bonds = rxn_res.changed_bonds or mcs_res.changed_bonds

    # On agreement use RXN centers; on partial overlap union for audit
    if is_conflict:
        sub_rc = sorted(set_rxn | set_mcs)
        prod_rc = sorted(set(rxn_res.prod_atom_idx) | set(mcs_res.prod_atom_idx))
    else:
        sub_rc = rxn_res.sub_atom_idx
        prod_rc = rxn_res.prod_atom_idx

    if not sub_rc and prod_rc and not is_conflict:
        backfilled = backfill_substrate_rc_from_product(
            sub_smiles,
            prod_smiles,
            prod_rc,
            sub_to_prod_mcs=mcs_res.sub_to_prod_mcs,
        )
        if backfilled:
            sub_rc = backfilled
            method = f"{method}+sub_backfill" if method else "sub_backfill"

    return AtomMappingResult(
        sub_atom_idx=sub_rc,
        prod_atom_idx=prod_rc,
        changed_bonds=merged_bonds,
        mapping_method=method,
        is_conflict=is_conflict,
        conflict_reason=";".join(reasons),
        rxnmapper_confidence=rxn_res.rxnmapper_confidence,
        ok=bool(sub_rc and prod_rc),
    )
