"""
PCIE Layer 3 — Reaction Center via MCS + local molecular-graph diff.

RC ≈ ΔG (G = molecular graph), not Gibbs energy.
Does not call RXNMapper; suitable for typical CYP substrate≈product pairs.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from typing import Any


@dataclass
class ReactionCenter:
    atoms: list[int] = field(default_factory=list)  # substrate atom indices (0-based)
    prod_atoms: list[int] = field(default_factory=list)
    bonds: list[list[int]] = field(default_factory=list)  # substrate bond endpoints
    bond_changes: list[dict[str, Any]] = field(default_factory=list)
    rc_type_hint: str = ""
    method: str = "mcs_local_diff"
    mcs_atoms: int = 0
    mcs_smarts: str = ""
    ok: bool = False
    note: str = ""

    def as_json(self) -> str:
        return json.dumps(asdict(self), ensure_ascii=False)


def _require_rdkit():
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdFMCS

    return Chem, Descriptors, rdFMCS


def _heavy(mol) -> list[int]:
    return [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]


def extract_reaction_center(
    sub_smiles: str,
    prod_smiles: str,
    *,
    timeout: int = 8,
    ring_matches_ring_only: bool = True,
    complete_rings_only: bool = False,
) -> ReactionCenter:
    """
    Anchor invariant core with MCS; RC = unmapped heavy atoms + bond-order diffs on mapped core.
    Atom indices refer to the substrate (and prod_atoms for product-side additions).
    """
    sub_s = (sub_smiles or "").strip()
    prod_s = (prod_smiles or "").strip()
    if not sub_s or not prod_s:
        return ReactionCenter(ok=False, note="missing_smiles")

    try:
        Chem, Descriptors, rdFMCS = _require_rdkit()
        sub = Chem.MolFromSmiles(sub_s)
        prod = Chem.MolFromSmiles(prod_s)
        if sub is None or prod is None:
            return ReactionCenter(ok=False, note="parse_fail")

        mcs = rdFMCS.FindMCS(
            [sub, prod],
            atomCompare=rdFMCS.AtomCompare.CompareElements,
            bondCompare=rdFMCS.BondCompare.CompareAny,
            ringMatchesRingOnly=ring_matches_ring_only,
            completeRingsOnly=complete_rings_only,
            timeout=timeout,
        )
        if not mcs.smartsString or mcs.numAtoms <= 0:
            return ReactionCenter(ok=False, note="mcs_empty", method="mcs_local_diff")

        core = Chem.MolFromSmarts(mcs.smartsString)
        if core is None:
            return ReactionCenter(ok=False, note="mcs_smarts_fail")

        sub_matches = sub.GetSubstructMatches(core, uniquify=True)
        prod_matches = prod.GetSubstructMatches(core, uniquify=True)
        if not sub_matches or not prod_matches:
            return ReactionCenter(
                ok=False,
                note="mcs_match_fail",
                mcs_atoms=mcs.numAtoms,
                mcs_smarts=mcs.smartsString,
            )

        sub_map = sub_matches[0]
        prod_map = prod_matches[0]
        mapped_sub = set(sub_map)
        mapped_prod = set(prod_map)

        # Unmapped heavy atoms = leaving / added moieties
        rc_sub = [i for i in _heavy(sub) if i not in mapped_sub]
        rc_prod = [i for i in _heavy(prod) if i not in mapped_prod]

        # Bond-order changes on mapped core (substrate indices)
        bond_changes: list[dict[str, Any]] = []
        bonds: list[list[int]] = []
        # Map core position → atom idx
        # For each bond in substrate between mapped atoms, compare order to product pair
        prod_by_core = {ci: prod_map[ci] for ci in range(len(prod_map))}
        sub_by_core = {ci: sub_map[ci] for ci in range(len(sub_map))}
        # Invert: sub atom → core idx
        sub_to_core = {sub_map[ci]: ci for ci in range(len(sub_map))}

        for bond in sub.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if a not in sub_to_core or b not in sub_to_core:
                continue
            ca, cb = sub_to_core[a], sub_to_core[b]
            pa, pb = prod_by_core[ca], prod_by_core[cb]
            pbond = prod.GetBondBetweenAtoms(pa, pb)
            if pbond is None:
                bond_changes.append(
                    {
                        "sub_a": a,
                        "sub_b": b,
                        "sub_order": float(bond.GetBondTypeAsDouble()),
                        "prod_a": pa,
                        "prod_b": pb,
                        "prod_order": 0.0,
                        "change": "broken",
                    }
                )
                bonds.append([a, b])
                continue
            so = float(bond.GetBondTypeAsDouble())
            po = float(pbond.GetBondTypeAsDouble())
            if abs(so - po) > 0.1:
                bond_changes.append(
                    {
                        "sub_a": a,
                        "sub_b": b,
                        "sub_order": so,
                        "prod_a": pa,
                        "prod_b": pb,
                        "prod_order": po,
                        "change": "order",
                    }
                )
                bonds.append([a, b])

        # New bonds on product between mapped atoms (formed)
        prod_to_core = {prod_map[ci]: ci for ci in range(len(prod_map))}
        for bond in prod.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if a not in prod_to_core or b not in prod_to_core:
                continue
            ca, cb = prod_to_core[a], prod_to_core[b]
            sa, sb = sub_by_core[ca], sub_by_core[cb]
            if sub.GetBondBetweenAtoms(sa, sb) is None:
                bond_changes.append(
                    {
                        "sub_a": sa,
                        "sub_b": sb,
                        "sub_order": 0.0,
                        "prod_a": a,
                        "prod_b": b,
                        "prod_order": float(bond.GetBondTypeAsDouble()),
                        "change": "formed",
                    }
                )
                bonds.append([sa, sb])

        # Attachment points: mapped atoms bonded to unmapped (reaction site on scaffold)
        attach: set[int] = set()
        for i in rc_sub:
            for nb in sub.GetAtomWithIdx(i).GetNeighbors():
                if nb.GetIdx() in mapped_sub:
                    attach.add(nb.GetIdx())
        for i in rc_prod:
            for nb in prod.GetAtomWithIdx(i).GetNeighbors():
                j = nb.GetIdx()
                if j in mapped_prod:
                    # map product attachment back to substrate via core
                    ci = prod_to_core.get(j)
                    if ci is not None:
                        attach.add(sub_by_core[ci])

        atoms = sorted(set(rc_sub) | attach)
        # Cap huge diffs (MCS failure modes)
        if len(atoms) > 40:
            return ReactionCenter(
                atoms=atoms[:40],
                prod_atoms=rc_prod[:40],
                bonds=bonds[:40],
                bond_changes=bond_changes[:40],
                mcs_atoms=mcs.numAtoms,
                mcs_smarts=mcs.smartsString,
                ok=False,
                note="rc_too_large",
            )

        hint = _hint_from_delta(sub, prod, rc_sub, rc_prod, bond_changes, Descriptors)
        return ReactionCenter(
            atoms=atoms,
            prod_atoms=sorted(rc_prod),
            bonds=bonds,
            bond_changes=bond_changes,
            rc_type_hint=hint,
            method="mcs_local_diff",
            mcs_atoms=mcs.numAtoms,
            mcs_smarts=mcs.smartsString,
            ok=True,
            note="ok",
        )
    except Exception as e:
        return ReactionCenter(ok=False, note=f"exception:{type(e).__name__}")


def _hint_from_delta(sub, prod, rc_sub, rc_prod, bond_changes, Descriptors) -> str:
    """Lightweight structural cue for Layer 4 (not a final type)."""
    try:
        from collections import Counter

        def counts(mol):
            c: Counter[str] = Counter()
            for a in mol.GetAtoms():
                if a.GetAtomicNum() > 1:
                    c[a.GetSymbol()] += 1
            # approximate H via valence is noisy; use formula delta O/C only
            return c

        fs, fp = counts(sub), counts(prod)
        dO = fp.get("O", 0) - fs.get("O", 0)
        dC = fp.get("C", 0) - fs.get("C", 0)
        dN = fp.get("N", 0) - fs.get("N", 0)

        order_changes = [b for b in bond_changes if b.get("change") == "order"]
        formed = [b for b in bond_changes if b.get("change") == "formed"]
        broken = [b for b in bond_changes if b.get("change") == "broken"]

        # Epoxidation: +O, often formed bond or order change on C=C
        if dO == 1 and dC == 0 and formed:
            return "Epoxidation"
        if dO == 1 and dC == 0 and not rc_sub and rc_prod:
            # added oxygen only
            # if double→single somewhere → epoxide-like; else hydroxylation-like
            if any(abs(b.get("sub_order", 0) - b.get("prod_order", 0)) >= 0.9 for b in order_changes):
                return "Epoxidation"
            return "Hydroxylation"
        if dO == 1 and dC == 0:
            return "Hydroxylation"
        if dC == -1 and dO == 0:
            return "Demethylation"
        if dC < 0 and dO >= 0:
            return "Dealkylation"
        if dO == 0 and dC == 0 and order_changes and not rc_prod and not rc_sub:
            return "Desaturation"
        if dO == 2:
            return "Oxidation"
        if dO < 0:
            return "Reduction"
        if broken and not formed and dC < 0:
            return "Cleavage"
        return ""
    except Exception:
        return ""
