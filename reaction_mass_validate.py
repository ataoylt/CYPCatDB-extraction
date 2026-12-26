"""
基于 RDKit 对底物/产物 SMILES 做分子量差验证，并导出黄金标准集 reactions_gold_standard.csv。
"""

from __future__ import annotations

import csv
import json
import os
from dataclasses import dataclass
from pathlib import Path

# 放宽后的单步修饰规则（Exact Mass 差，Da）
@dataclass(frozen=True)
class MassRule:
    name: str
    delta_da: float
    reaction_types: frozenset[str]
    tolerance: float = 0.4


MASS_RULES: list[MassRule] = [
    MassRule("hydroxylation", 15.9949, frozenset({"Hydroxylation", "Oxidation", "Epoxidation"})),
    MassRule("hydroxylation_net_zero", 0.0, frozenset({"Hydroxylation", "Oxidation", "Isomerization", "Other"}), tolerance=0.35),
    MassRule("ketone_from_alcohol", -2.0157, frozenset({"Hydroxylation", "Oxidation", "Reduction"})),
    MassRule("epoxide_to_diol", 18.0106, frozenset({"Epoxidation", "Hydroxylation", "Hydrolysis"}), tolerance=0.45),
    # CYP79 氨基酸肟化：Phe → PAOx，Δ ≈ -30.01 Da
    MassRule("cyp79_oximation", -30.0106, frozenset({"Oxidation", "Other"}), tolerance=0.5),
    # C19 甲基 → 羧酸（carlactone → carlactonoic acid，MAX1 类氧化）
    MassRule("methyl_to_carboxyl", 29.9742, frozenset({"Oxidation"}), tolerance=0.5),
    MassRule("demethylation", -14.0157, frozenset({"Demethylation", "Dealkylation"})),
    MassRule("dealkylation", -14.0157, frozenset({"Dealkylation"})),
    MassRule("ketone_formation", -2.0157, frozenset({"Oxidation", "Reduction"})),
    MassRule("hydrogenation", 2.0157, frozenset({"Reduction"})),
    MassRule("carboxylation", 43.9898, frozenset({"Other"}), tolerance=0.6),
]

# 无 reaction_type 匹配时，按 |Δ| 接近常见修饰兜底
_FALLBACK_DELTAS: list[tuple[str, float, float]] = [
    ("~0 Da (重排/净零羟基化)", 0.0, 0.35),
    ("~+18 Da (环氧化物开环二醇)", 18.0106, 0.45),
    ("~-30 Da (CYP79 肟化)", -30.0106, 0.5),
    ("~-14 Da (脱甲基/脱烷基)", -14.0157, 0.5),
    ("~-2 Da (成酮/脱氢)", -2.0157, 0.35),
    ("~+2 Da (加氢)", 2.0157, 0.35),
]


def _mw(smiles: str) -> float | None:
    try:
        from rdkit import Chem  # type: ignore
        from rdkit.Chem import Descriptors  # type: ignore

        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        return float(Descriptors.ExactMolWt(mol))
    except Exception:
        return None


def _match_delta(
    delta: float,
    reaction_type: str,
    *,
    enzyme: str = "",
    gene: str = "",
) -> tuple[bool, str, float]:
    from cyp_family_mass import cyp79_oximation_match, is_cyp79_enzyme

    if is_cyp79_enzyme(enzyme, gene):
        ok, name, exp = cyp79_oximation_match(delta)
        if ok:
            return True, name, exp
    rt = (reaction_type or "").strip()
    for rule in MASS_RULES:
        if rt in rule.reaction_types and abs(delta - rule.delta_da) <= rule.tolerance:
            return True, f"{rule.name}({rule.delta_da:+.4f})", rule.delta_da
    for label, exp, tol in _FALLBACK_DELTAS:
        if abs(delta - exp) <= tol:
            return True, f"fallback:{label}", exp
    return False, "", 0.0


def validate_row_relaxed(
    substrate_smiles: str,
    product_smiles: str,
    reaction_type: str,
    *,
    enzyme: str = "",
    gene: str = "",
    enzyme_class: str = "",
) -> dict[str, str]:
    from atypical_p450 import is_atypical_p450_enzyme

    if enzyme_class == "atypical_cleavage" or is_atypical_p450_enzyme(enzyme, gene):
        return {
            "mass_delta_da": "",
            "mass_expected_da": "",
            "mass_check": "Exempt",
            "mass_rule": "atypical_cleavage_exempt",
            "mass_check_note": "CYP74 等非典型 P450：氢过氧化物裂解，ΔMass 豁免",
            "gold_tier": "",
        }
    sub = (substrate_smiles or "").strip()
    prod = (product_smiles or "").strip()
    if not sub or not prod:
        return {
            "mass_delta_da": "",
            "mass_expected_da": "",
            "mass_check": "no_smiles",
            "mass_rule": "",
            "mass_check_note": "缺少底物或产物 SMILES",
            "gold_tier": "",
        }
    mw_s = _mw(sub)
    mw_p = _mw(prod)
    if mw_s is None or mw_p is None:
        return {
            "mass_delta_da": "",
            "mass_expected_da": "",
            "mass_check": "rdkit_fail",
            "mass_rule": "",
            "mass_check_note": "RDKit 无法解析 SMILES",
            "gold_tier": "",
        }
    delta = mw_p - mw_s
    ok, rule_name, expected = _match_delta(
        delta, reaction_type, enzyme=enzyme, gene=gene
    )
    note = f"Δ={delta:.4f} Da"
    if ok:
        return {
            "mass_delta_da": f"{delta:.4f}",
            "mass_expected_da": f"{expected:.4f}",
            "mass_check": "pass",
            "mass_rule": rule_name,
            "mass_check_note": f"{note}；匹配 {rule_name}",
            "gold_tier": "gold",
        }
    return {
        "mass_delta_da": f"{delta:.4f}",
        "mass_expected_da": "",
        "mass_check": "mismatch",
        "mass_rule": "",
        "mass_check_note": f"{note}；未匹配放宽规则（{reaction_type or 'Unknown'}）",
        "gold_tier": "",
    }


def _default_enriched_csv(repo_root: Path) -> Path:
    """与 bio_enrich 对齐：优先环境变量，其次较新的 enriched 表。"""
    for env_name in ("P450_MASS_INPUT", "P450_ENRICH_OUTPUT", "P450_ENRICH_INPUT"):
        raw = (os.environ.get(env_name) or "").strip()
        if raw:
            p = Path(raw).expanduser()
            return p if p.is_absolute() else (repo_root / p)
    latest = repo_root / "output" / "reactions_enriched_latest.csv"
    if latest.is_file():
        return latest
    candidates = [
        repo_root / "output" / "reactions_enriched.csv",
        repo_root / "output" / "reactions_enriched_1227.csv",
        repo_root / "output" / "reactions_cleaned.csv",
    ]
    existing = [p for p in candidates if p.is_file()]
    if not existing:
        return latest
    return max(existing, key=lambda p: p.stat().st_mtime)


def run_mass_validation(
    repo_root: Path,
    *,
    input_csv: Path | None = None,
    output_csv: Path | None = None,
) -> Path:
    raw_in = (os.environ.get("P450_MASS_INPUT") or "").strip()
    raw_out = (os.environ.get("P450_MASS_OUTPUT") or "").strip()
    if input_csv is not None:
        inp = input_csv
    elif raw_in:
        p = Path(raw_in).expanduser()
        inp = p if p.is_absolute() else (repo_root / p)
    else:
        inp = _default_enriched_csv(repo_root)
    if output_csv is not None:
        out = output_csv
    elif raw_out:
        p = Path(raw_out).expanduser()
        out = p if p.is_absolute() else (repo_root / p)
    else:
        out = repo_root / "output" / "reactions_mass_validated.csv"

    with inp.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    extra = (
        "mass_delta_da",
        "mass_expected_da",
        "mass_check",
        "mass_rule",
        "mass_check_note",
        "gold_tier",
    )
    fields = list(rows[0].keys()) + [c for c in extra if c not in rows[0]]
    stats: dict[str, int] = {}
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            v = validate_row_relaxed(
                r.get("substrate_smiles", ""),
                r.get("product_smiles", ""),
                r.get("reaction_type", ""),
                enzyme=r.get("酶", "") or r.get("enzyme", ""),
                gene=r.get("基因", "") or r.get("gene", ""),
                enzyme_class=r.get("enzyme_class", ""),
            )
            r.update(v)
            w.writerow(r)
            k = v.get("mass_check", "other")
            stats[k] = stats.get(k, 0) + 1

    summary = repo_root / "output" / "mass_validation_summary.json"
    summary.write_text(json.dumps(stats, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"输入: {inp.resolve()}（{len(rows)} 行）")
    print(f"分子量验证 → {out.resolve()}")
    print(f"统计: {stats}")
    return out


def export_gold_standard(
    repo_root: Path,
    *,
    validated_csv: Path | None = None,
    output_csv: Path | None = None,
) -> tuple[Path, dict[str, int]]:
    """导出 mass_check=pass 的黄金标准反应表。"""
    inp = validated_csv or (repo_root / "output" / "reactions_mass_validated.csv")
    if not inp.is_file():
        run_mass_validation(repo_root, input_csv=_default_enriched_csv(repo_root))
        inp = repo_root / "output" / "reactions_mass_validated.csv"

    with inp.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))

    gold = [r for r in rows if r.get("mass_check") == "pass"]
    out = output_csv or (repo_root / "output" / "reactions_gold_standard.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    if gold:
        fields = list(gold[0].keys())
        with out.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(gold)
    else:
        out.write_text("", encoding="utf-8")

    rules = {}
    for r in gold:
        rules[r.get("mass_rule", "?")] = rules.get(r.get("mass_rule", "?"), 0) + 1
    stats = {"total_rows": len(rows), "gold_rows": len(gold), "rules": rules}
    (repo_root / "output" / "gold_standard_summary.json").write_text(
        json.dumps(stats, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"黄金标准集 → {out.resolve()}（{len(gold)} 行 / 全量 {len(rows)} 行）")
    print(f"规则分布: {rules}")
    return out, stats
