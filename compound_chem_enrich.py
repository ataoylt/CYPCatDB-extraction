"""RDKit 化合物标准化：InChIKey、分子式、Murcko scaffold 等。"""

from __future__ import annotations

import hashlib
from functools import lru_cache


def _require_rdkit():
    from rdkit import Chem
    from rdkit.Chem import Descriptors, inchi, rdMolDescriptors
    from rdkit.Chem.Scaffolds import MurckoScaffold

    return Chem, Descriptors, inchi, rdMolDescriptors, MurckoScaffold


@lru_cache(maxsize=8192)
def enrich_compound_from_smiles(smiles: str) -> dict[str, str]:
    """从 SMILES 推导化合物模块 P0 字段。"""
    s = (smiles or "").strip()
    if not s:
        return {}

    try:
        Chem, Descriptors, inchi_mod, rdMolDescriptors, MurckoScaffold = _require_rdkit()
        mol = Chem.MolFromSmiles(s)
        if mol is None:
            return {"stereochemistry_status": "parse_failed"}

        canon = Chem.MolToSmiles(mol, canonical=True)
        iso = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        inchi_str = inchi_mod.MolToInchi(mol) or ""
        inchikey = inchi_mod.InchiToInchiKey(inchi_str) if inchi_str else ""
        formula = rdMolDescriptors.CalcMolFormula(mol)
        exact = float(Descriptors.ExactMolWt(mol))
        mw = float(Descriptors.MolWt(mol))
        heavy = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)
        charge = Chem.GetFormalCharge(mol)

        scaffold_smiles = ""
        try:
            core = MurckoScaffold.GetScaffoldForMol(mol)
            if core and core.GetNumAtoms() > 0:
                scaffold_smiles = Chem.MolToSmiles(core, canonical=True)
        except Exception:
            scaffold_smiles = ""

        stereo = "explicit" if ("@" in iso or "/" in iso or "\\" in iso) else "none"

        return {
            "canonical_smiles": canon,
            "isomeric_smiles": iso,
            "inchi": inchi_str,
            "inchikey": inchikey,
            "molecular_formula": formula,
            "exact_mass": f"{exact:.4f}",
            "molecular_weight": f"{mw:.4f}",
            "formal_charge": str(charge),
            "heavy_atom_count": str(heavy),
            "murcko_scaffold": scaffold_smiles,
            "stereochemistry_status": stereo,
        }
    except Exception:
        return {"stereochemistry_status": "rdkit_error"}


def compound_id_from_smiles(smiles: str, *, prefix: str = "CMP") -> str:
    """Stable compound_id from InChIKey or SMILES hash."""
    info = enrich_compound_from_smiles(smiles)
    ik = (info.get("inchikey") or "").strip()
    if ik:
        return f"{prefix}_{ik.replace('-', '')[:14]}"
    h = hashlib.sha256((smiles or "").strip().encode()).hexdigest()[:12]
    return f"{prefix}_H{h}"


def sequence_hash(seq: str) -> str:
    s = (seq or "").strip().replace("\n", "").upper()
    if not s:
        return ""
    return hashlib.sha256(s.encode()).hexdigest()[:16]
