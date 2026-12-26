"""
底物–产物化学一致性核验（Chemical consistency validation）。

三层 QC：
  1. ΔFormula + ΔMass（分子组成）
  2. MCS 覆盖率 C_S / C_P（主体结构保留）
  3. 局部原子/键变化（来自 RC 映射或 MCS 推断）

四态输出：PASS / REVIEW / CONFLICT / FAIL
"""

from __future__ import annotations

import csv
import json
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any

# MCS 覆盖率阈值（min(C_S, C_P)）
MCS_PASS_MIN = 0.75
MCS_REVIEW_MIN = 0.50
MCS_CONFLICT_MIN = 0.25

# 局部变化：changed_atoms / heavy_atoms 上限（典型单步 CYP）
LOCAL_CHANGE_RATIO_PASS = 0.30

CHEM_CONSISTENCY_COLS = (
    "formula_delta",
    "mcs_atoms",
    "mcs_coverage_sub",
    "mcs_coverage_prod",
    "chem_changed_atoms",
    "chem_changed_bonds",
    "chem_consistency_status",
    "chem_consistency_note",
)


@dataclass(frozen=True)
class ChemConsistencyResult:
    formula_delta: str = ""
    mcs_atoms: int = 0
    mcs_coverage_sub: float | None = None
    mcs_coverage_prod: float | None = None
    chem_changed_atoms: int = 0
    chem_changed_bonds: int = 0
    chem_consistency_status: str = "FAIL"
    chem_consistency_note: str = ""

    def as_dict(self) -> dict[str, str]:
        def _f(v: float | None) -> str:
            return "" if v is None else f"{v:.4f}"

        return {
            "formula_delta": self.formula_delta,
            "mcs_atoms": str(self.mcs_atoms) if self.mcs_atoms else "",
            "mcs_coverage_sub": _f(self.mcs_coverage_sub),
            "mcs_coverage_prod": _f(self.mcs_coverage_prod),
            "chem_changed_atoms": str(self.chem_changed_atoms) if self.chem_changed_atoms else "",
            "chem_changed_bonds": str(self.chem_changed_bonds) if self.chem_changed_bonds else "",
            "chem_consistency_status": self.chem_consistency_status,
            "chem_consistency_note": self.chem_consistency_note,
        }


def _require_rdkit():
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdFMCS

    return Chem, Descriptors, rdFMCS


def _heavy_atom_count(mol) -> int:
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def largest_fragment_smiles(smiles: str) -> str:
    """Drop salts / solvents; keep the largest organic fragment."""
    raw = (smiles or "").strip()
    if not raw:
        return ""
    try:
        Chem, _, _ = _require_rdkit()
        from rdkit.Chem.MolStandardize import rdMolStandardize

        mol = Chem.MolFromSmiles(raw)
        if mol is None:
            return raw
        parent = rdMolStandardize.LargestFragmentChooser().choose(mol)
        if parent is None:
            return raw
        return Chem.MolToSmiles(parent)
    except Exception:
        return raw


def _formula_counts(mol) -> Counter[str]:
    counts: Counter[str] = Counter()
    for atom in mol.GetAtoms():
        counts[atom.GetSymbol()] += 1
    return counts


def compute_formula_delta(sub_smiles: str, prod_smiles: str) -> str:
    """元素组成差分，如 '+O -H2'。"""
    try:
        Chem, _, _ = _require_rdkit()
        sub = Chem.MolFromSmiles((sub_smiles or "").strip())
        prod = Chem.MolFromSmiles((prod_smiles or "").strip())
        if sub is None or prod is None:
            return ""
        fs = _formula_counts(sub)
        fp = _formula_counts(prod)
        symbols = sorted(set(fs) | set(fp), key=lambda s: (-max(fs.get(s, 0), fp.get(s, 0)), s))
        parts: list[str] = []
        for sym in symbols:
            d = fp.get(sym, 0) - fs.get(sym, 0)
            if d == 0:
                continue
            if d > 0:
                parts.append(f"+{sym}{d if d > 1 else ''}")
            else:
                parts.append(f"-{sym}{-d if -d > 1 else ''}")
        return " ".join(parts)
    except Exception:
        return ""


def compute_mcs_coverage(
    sub_smiles: str,
    prod_smiles: str,
    *,
    ring_matches_ring_only: bool = True,
    complete_rings_only: bool = True,
    timeout: int = 5,
) -> tuple[int, float | None, float | None]:
    """
    RDKit MCS 覆盖率。
    返回 (mcs_atoms, C_S, C_P)。
    环化/偶联须 ring_matches_ring_only=False 且 complete_rings_only=False。
    """
    try:
        Chem, _, rdFMCS = _require_rdkit()
        sub = Chem.MolFromSmiles(largest_fragment_smiles(sub_smiles) or (sub_smiles or "").strip())
        prod = Chem.MolFromSmiles(largest_fragment_smiles(prod_smiles) or (prod_smiles or "").strip())
        if sub is None or prod is None:
            return 0, None, None
        n_sub = _heavy_atom_count(sub)
        n_prod = _heavy_atom_count(prod)
        if n_sub == 0 or n_prod == 0:
            return 0, None, None

        mcs = rdFMCS.FindMCS(
            [sub, prod],
            atomCompare=rdFMCS.AtomCompare.CompareElements,
            bondCompare=rdFMCS.BondCompare.CompareAny,
            ringMatchesRingOnly=ring_matches_ring_only,
            completeRingsOnly=complete_rings_only,
            timeout=timeout,
        )
        if not mcs.smartsString or mcs.numAtoms <= 0:
            return 0, 0.0, 0.0

        core = Chem.MolFromSmarts(mcs.smartsString)
        if core is None:
            return 0, 0.0, 0.0
        n_mcs = _heavy_atom_count(core)
        if n_mcs <= 0:
            n_mcs = mcs.numAtoms

        c_s = n_mcs / n_sub
        c_p = n_mcs / n_prod
        return n_mcs, round(c_s, 4), round(c_p, 4)
    except Exception:
        return 0, None, None


def _parse_int_list(raw: Any) -> list[int]:
    if raw in (None, "", "[]"):
        return []
    if isinstance(raw, list):
        return [int(x) for x in raw]
    s = str(raw).strip()
    if not s:
        return []
    try:
        import ast

        val = ast.literal_eval(s)
        if isinstance(val, list):
            return [int(x) for x in val]
    except Exception:
        pass
    return [int(x) for x in s.replace("[", "").replace("]", "").split(",") if x.strip().isdigit()]


def _parse_changed_bonds(raw: Any) -> list[dict]:
    if raw in (None, "", "[]"):
        return []
    if isinstance(raw, list):
        return raw
    s = str(raw).strip()
    if not s:
        return []
    try:
        import ast

        val = ast.literal_eval(s)
        return val if isinstance(val, list) else []
    except Exception:
        return []


def count_local_changes(
    sub_smiles: str,
    prod_smiles: str,
    *,
    sub_atom_idx: list[int] | None = None,
    prod_atom_idx: list[int] | None = None,
    changed_bonds: list[dict] | None = None,
    mcs_atoms: int = 0,
    heavy_sub: int = 0,
    heavy_prod: int = 0,
) -> tuple[int, int]:
    """局部变化原子数与键变化数。"""
    bonds = changed_bonds or []
    sub_rc = sub_atom_idx or []
    prod_rc = prod_atom_idx or []

    if bonds:
        n_bonds = len(bonds)
        atom_ids: set[int] = set(sub_rc) | set(prod_rc)
        for b in bonds:
            for key in ("sub_a", "sub_b", "prod_a", "prod_b"):
                v = b.get(key)
                if v is not None:
                    atom_ids.add(int(v))
        return len(atom_ids), n_bonds

    if sub_rc or prod_rc:
        return len(set(sub_rc) | set(prod_rc)), 0

    # 无 RC 标签：用 MCS 覆盖率粗估（避免二次 FindMCS）
    if heavy_sub > 0 and mcs_atoms > 0:
        est = max(heavy_sub - mcs_atoms, heavy_prod - mcs_atoms, 1)
        return min(est, heavy_sub + heavy_prod), 0
    return 0, 0


def _min_coverage(c_s: float | None, c_p: float | None) -> float | None:
    if c_s is None or c_p is None:
        return None
    return min(c_s, c_p)


def assign_chem_consistency_status(
    *,
    mass_check: str,
    min_coverage: float | None,
    chem_changed_atoms: int,
    heavy_atoms: int,
    rc_is_conflict: bool = False,
    enzyme_class: str = "",
    rc_type_pass: bool = False,
    rc_type_note: str = "",
) -> tuple[str, str]:
    """
    四态判定：PASS / REVIEW / CONFLICT / FAIL。
    反应中心断言通过时，ΔMass 只作旁证，不再一票否决。
    """
    mass = (mass_check or "").strip().lower()

    if mass in ("no_smiles", "rdkit_fail"):
        return "FAIL", f"mass_check={mass_check}"

    if enzyme_class == "atypical_cleavage" or mass == "exempt":
        return "REVIEW", "非典型 P450（ΔMass 豁免）；结构核验仅作参考"

    if min_coverage is None:
        if mass == "pass":
            return "REVIEW", "MCS 无法计算；ΔMass 通过"
        return "FAIL", "结构无法解析且 ΔMass 未通过"

    min_cov = min_coverage
    change_ratio = (chem_changed_atoms / heavy_atoms) if heavy_atoms > 0 else 0.0
    notes: list[str] = [f"min_MCS={min_cov:.3f}"]

    if min_cov < MCS_CONFLICT_MIN:
        if mass != "pass":
            return "FAIL", f"{' ; '.join(notes)}；骨架几乎无法对应且 ΔMass 不匹配"
        return "CONFLICT", f"{' ; '.join(notes)}；主体结构几乎无法对应（非典型转化需复核）"

    if min_cov < MCS_REVIEW_MIN:
        notes.append("骨架部分变化")
        if mass != "pass":
            return "CONFLICT", f"{' ; '.join(notes)}；ΔMass 不匹配"
        return "CONFLICT", "；".join(notes)

    if rc_is_conflict:
        notes.append("双路径 RC 冲突")
        if min_cov >= MCS_PASS_MIN and mass == "pass":
            return "REVIEW", "；".join(notes)
        return "CONFLICT", "；".join(notes)

    if rc_type_pass:
        extra = f"；RC断言通过 {rc_type_note}" if rc_type_note else "；RC断言通过"
        if mass == "mismatch":
            return "PASS", f"{' ; '.join(notes)}{extra}（ΔMass 不作为否决）"
        return "PASS", f"{' ; '.join(notes)}{extra}"

    if mass == "mismatch":
        if min_cov >= MCS_PASS_MIN:
            return "REVIEW", f"{' ; '.join(notes)}；骨架保留良好但 ΔMass 未匹配规则"
        if min_cov >= MCS_REVIEW_MIN:
            return "REVIEW", f"{' ; '.join(notes)}；ΔMass 不匹配"
        return "CONFLICT", f"{' ; '.join(notes)}；ΔMass 与骨架均异常"

    if min_cov >= MCS_PASS_MIN:
        if change_ratio > LOCAL_CHANGE_RATIO_PASS:
            return "REVIEW", f"{' ; '.join(notes)}；局部变化偏多（ratio={change_ratio:.2f}）"
        return "PASS", f"{' ; '.join(notes)}；骨架保留 + 局部变化合理 + ΔMass 通过"

    # 0.50 <= min_cov < 0.75
    if mass == "pass":
        return "REVIEW", f"{' ; '.join(notes)}；骨架部分保留（复杂/多步转化可能）"
    return "CONFLICT", f"{' ; '.join(notes)}；骨架与 ΔMass 均需复核"


def validate_chem_consistency_row(
    row: dict[str, Any],
    *,
    sub_smiles: str = "",
    prod_smiles: str = "",
) -> dict[str, str]:
    """对 CSV/Django 行运行完整化学一致性核验。"""
    sub = (sub_smiles or row.get("substrate_smiles") or "").strip()
    prod = (prod_smiles or row.get("product_smiles") or "").strip()
    mass_check = (row.get("mass_check") or "").strip()
    enzyme_class = (row.get("enzyme_class") or "").strip()

    rc_conflict_raw = row.get("rc_is_conflict")
    rc_is_conflict = str(rc_conflict_raw).strip().lower() in ("1", "true", "yes")

    if not sub or not prod:
        return ChemConsistencyResult(
            chem_consistency_status="FAIL",
            chem_consistency_note="缺少底物或产物 SMILES",
        ).as_dict()

    formula_delta = compute_formula_delta(sub, prod)
    mcs_atoms, c_s, c_p = compute_mcs_coverage(sub, prod)

    heavy_atoms = 0
    heavy_prod = 0
    try:
        Chem, _, _ = _require_rdkit()
        mol_sub = Chem.MolFromSmiles(sub)
        mol_prod = Chem.MolFromSmiles(prod)
        if mol_sub:
            heavy_atoms = _heavy_atom_count(mol_sub)
        if mol_prod:
            heavy_prod = _heavy_atom_count(mol_prod)
    except Exception:
        pass

    sub_rc = _parse_int_list(row.get("sub_atom_idx"))
    prod_rc = _parse_int_list(row.get("prod_atom_idx"))
    bonds = _parse_changed_bonds(row.get("rc_changed_bonds"))
    n_changed_atoms, n_changed_bonds = count_local_changes(
        sub,
        prod,
        sub_atom_idx=sub_rc,
        prod_atom_idx=prod_rc,
        changed_bonds=bonds,
        mcs_atoms=mcs_atoms,
        heavy_sub=heavy_atoms,
        heavy_prod=heavy_prod,
    )

    rc_type_pass = False
    rc_type_note = ""
    try:
        from reaction_center_assert import assert_reaction_pair

        asserted = assert_reaction_pair(
            sub, prod, str(row.get("reaction_type") or row.get("反应类型") or "")
        )
        rc_type_pass = asserted.status == "PASS"
        rc_type_note = f"{asserted.subtype or asserted.normalized_type}:{asserted.note}"
        if asserted.rc_sub_atoms and not sub_rc:
            n_changed_atoms = max(n_changed_atoms, len(asserted.rc_sub_atoms))
    except Exception:
        pass

    status, note = assign_chem_consistency_status(
        mass_check=mass_check,
        min_coverage=_min_coverage(c_s, c_p),
        chem_changed_atoms=n_changed_atoms,
        heavy_atoms=heavy_atoms,
        rc_is_conflict=rc_is_conflict,
        enzyme_class=enzyme_class,
        rc_type_pass=rc_type_pass,
        rc_type_note=rc_type_note,
    )
    if formula_delta:
        note = f"ΔFormula={formula_delta}; {note}"

    return ChemConsistencyResult(
        formula_delta=formula_delta,
        mcs_atoms=mcs_atoms,
        mcs_coverage_sub=c_s,
        mcs_coverage_prod=c_p,
        chem_changed_atoms=n_changed_atoms,
        chem_changed_bonds=n_changed_bonds,
        chem_consistency_status=status,
        chem_consistency_note=note,
    ).as_dict()


def run_chem_consistency_batch(
    rows: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    stats: dict[str, int] = {}
    for row in rows:
        chem = validate_chem_consistency_row(row)
        row.update(chem)
        k = chem.get("chem_consistency_status", "?")
        stats[k] = stats.get(k, 0) + 1
    return rows, stats


def backfill_csv(
    input_csv: Path,
    output_csv: Path | None = None,
) -> tuple[Path, dict[str, int]]:
    """回填 provenance / enriched CSV 的化学一致性字段。"""
    with input_csv.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        out = output_csv or input_csv
        return out, {}

    rows, stats = run_chem_consistency_batch(rows)
    out = output_csv or input_csv
    fields = list(rows[0].keys())
    for col in CHEM_CONSISTENCY_COLS:
        if col not in fields:
            fields.append(col)

    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    summary_path = out.with_suffix(".chem_consistency.json")
    summary_path.write_text(json.dumps(stats, indent=2, ensure_ascii=False), encoding="utf-8")
    return out, stats
