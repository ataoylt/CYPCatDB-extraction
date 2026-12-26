#!/usr/bin/env python3
"""PCYPCatDB chemical rule extension V2 (work layer).

This module adds the two rule families that the 2026-11-24 adjudication
found to be missing, and it does so as a *predictive* layer: it computes
a suggested status for every event and never writes to the formal
library, Gold, G6, the training sets, the published table or the freeze
hashes.

R1, the CYP74 lipid hydroperoxide rules
    CYP74 enzymes rearrange lipid hydroperoxides. The products are an
    epoxide, a divinyl ether or an alcohol, all of which lose one
    oxygen. The old rules read that as a hydroxylation that did not
    happen, so every one of these records came back CONFLICT.

    The curator's correction is important and is implemented as stated:
    a rule hit does NOT become PASS. It becomes RULE_COMPATIBLE_REVIEW.
    A delta formula of -O, an MCS above 0.5 and a product functional
    group are not sufficient to prove the reaction. Atom connectivity,
    stereochemistry and the full reaction rule still have to be checked,
    and only a record with original evidence that passes the full
    check may be upgraded to PASS later.

R2, the pre-checks
    Three pre-checks run before the structure comparison, because each
    of them makes the structure comparison meaningless:

      NON_CYP_ENZYME_SUSPECT
          the enzyme is a reductase (CPR and friends), not a P450.
          A reductase transfers an electron; it does not catalyse a
          substrate into a product.

      COFACTOR_ROLE_SUSPECT
          the substrate is a cofactor or a metal complex (haem, NADP,
          NADPH, FAD, coenzyme A). A cofactor in the substrate slot is
          a role error, not a substrate.

      REDOX_STATE_ONLY
          the two structures differ only in oxidation state or charge.
          Fe(III) to Fe(II) is a genuine one-electron reduction, and
          CPR does exactly that when it passes electrons to P450. So
          this is NOT "no reaction": it is a redox state change that
          cannot be modelled as a substrate-to-product transformation
          and needs a human.

      PRODUCT_ENTITY_MISRESOLVED
          the product structure is a different compound entirely
          (NADP standing in for haem). The entity was resolved to the
          wrong molecule, which is an identity error and cannot be
          fixed by changing the reaction type.

R3, the event level chemistry record
    delta formula, MCS and the atom mapping result are saved per event
    in one table so that any later adjudication can be done from a
    single row.

R4, script generated counts
    every number in the report comes from the script.

R5, external evidence only
    a record whose only evidence is an external database listing may be
    moved to a review queue, but never to a terminal status.
"""
from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass, field
from typing import Any

# ---------------------------------------------------------------------
# thresholds, taken from the existing rule module so that the two agree
# ---------------------------------------------------------------------
MCS_PASS_MIN = 0.75
MCS_REVIEW_MIN = 0.50
MCS_CONFLICT_MIN = 0.25

# ---------------------------------------------------------------------
# R1: the CYP74 lipid hydroperoxide rule family
# ---------------------------------------------------------------------
# The three outcomes of a CYP74 hydroperoxide rearrangement. Each entry
# says which product features the reaction must produce.
R1_SUBTYPES = {
    "hydroperoxide_to_epoxide": {
        "label_zh": "Hydroperoxide → Epoxide (脱水/重排)",
        "product_features": ("epoxide",),
        "note_zh": "CYP74 催化脂质氢过氧化物脱水重排生成环氧基",
    },
    "hydroperoxide_to_divinyl_ether": {
        "label_zh": "Hydroperoxide → Divinyl ether (烯醇醚生成)",
        "product_features": ("divinyl_ether",),
        "note_zh": "CYP74 催化脂质氢过氧化物脱水重排生成烯醇醚",
    },
    "hydroperoxide_to_alcohol": {
        "label_zh": "Hydroperoxide → Alcohol (过氧化物还原)",
        "product_features": ("alcohol",),
        "note_zh": "脂质氢过氧化物还原为醇, 失去一个氧",
    },
}

# The enzyme families that carry out this chemistry. A rule hit needs
# both the chemistry and a plausible enzyme.
R1_ENZYME_FAMILIES = ("CYP74", "AOS", "AOS2", "CYP74A", "CYP74A2",
                      "CYP74D2", "CYP74D3", "CYP5164B1", "CYP74C")

# The characters that mark a peroxide: -O-O-
PEROXIDE_SMARTS = "[OX2][OX2]"
PEROXIDE_SMARTS_H = "[OX2H][OX2]"

# ---------------------------------------------------------------------
# R2: the pre-check markers
# ---------------------------------------------------------------------
# A reductase is not a P450. It passes electrons; it does not turn a
# substrate into a product.
NON_CYP_ENZYME_PATTERNS = (
    re.compile(r"^CPR\d*$", re.I),
    re.compile(r"\bcytochrome\s+P450\s+reductase\b", re.I),
    re.compile(r"\bP450\s+reductase\b", re.I),
    re.compile(r"\bfd\b|\bfnr\b|\bnadph[- ]cytochrome\b", re.I),
)

# Cofactors and metal complexes that must not sit in the substrate slot.
#
# The test is whether the substrate IS the cofactor, not whether the
# substrate carries a cofactor group. A coumaroyl-CoA or a farnesyl
# diphosphate carries a CoA or a diphosphate group and is a perfectly
# ordinary P450 substrate; bare haem b or bare NADPH in the substrate
# slot is a role error.
BARE_COFACTOR_PATTERNS = (
    re.compile(r"^\(?\s*(proto)?(porphyrin|heme|h[aem]m)\s*"
               r"(IX|b)?\s*\)?(\s*\(?\w{3}\)?\s*)?$", re.I),
    re.compile(r"^\(?\s*(NADPH|NADP|HNADP|NADH|NAD)\s*\)?$", re.I),
    re.compile(r"^\(?\s*(FAD|FADH2|FMN)\s*\)?$", re.I),
    re.compile(r"^\(?\s*coenzyme\s+A\s*\)?$", re.I),
    re.compile(r"^\(?\s*cytochrome\s+[bc]\s*\)?$", re.I),
)

# A cofactor group attached to a real substrate: these are legitimate.
COFACTOR_GROUP_MARKERS = (
    re.compile(r"-CoA\b|\bCoA\b", re.I),
    re.compile(r"diphosphate|pyrophosphate|\bGDP\b|\bGTP\b|\bADP\b",
               re.I),
    re.compile(r"\bNADP(H)?\b|\bNAD(P)?\b", re.I),
)


@dataclass
class Precheck:
    """The outcome of the pre-checks that run before the structure check."""
    markers: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    @property
    def blocked(self) -> bool:
        return bool(self.markers)

    def as_dict(self) -> dict[str, Any]:
        return {"precheck_markers": ";".join(self.markers),
                "precheck_notes": "；".join(self.notes)}


def _formula_counts(mol) -> Counter:
    from collections import Counter as C
    c: C = C()
    if mol is None:
        return c
    for a in mol.GetAtoms():
        c[a.GetSymbol()] += 1
    return c


def _delta_formula(sub, prod) -> dict[str, int]:
    a = _formula_counts(sub)
    b = _formula_counts(prod)
    keys = set(a) | set(b)
    return {k: b.get(k, 0) - a.get(k, 0) for k in sorted(keys)
            if b.get(k, 0) != a.get(k, 0)}


def _has_epoxide(mol) -> bool:
    if mol is None:
        return False
    try:
        from rdkit import Chem
        patt = Chem.MolFromSmarts("C1OC1")
        return patt is not None and len(mol.GetSubstructMatches(patt)) > 0
    except Exception:
        return False


def _has_alcohol(mol) -> bool:
    if mol is None:
        return False
    try:
        from rdkit import Chem
        patt = Chem.MolFromSmarts("[CX4][OX2H]")
        return patt is not None and len(mol.GetSubstructMatches(patt)) > 0
    except Exception:
        return False


def _has_divinyl_ether(mol) -> bool:
    """A divinyl ether is C=C-O-C=C."""
    if mol is None:
        return False
    try:
        from rdkit import Chem
        patt = Chem.MolFromSmarts("[CX3]=[CX3][OX2][CX3]=[CX3]")
        return patt is not None and len(mol.GetSubstructMatches(patt)) > 0
    except Exception:
        return False


def _peroxide_count(mol) -> int:
    if mol is None:
        return 0
    try:
        from rdkit import Chem
        patt = Chem.MolFromSmarts(PEROXIDE_SMARTS)
        return len(mol.GetSubstructMatches(patt)) if patt is not None else 0
    except Exception:
        return 0


# The elements that count as a metal here. Halogens are not metals,
# and an asterisk is a substituent placeholder, not an atom.
METAL_ELEMENTS = {
    "Fe", "Co", "Ni", "Cu", "Zn", "Mn", "Mo", "W", "Cd", "Ag", "Au",
    "Hg", "Pt", "Pd", "Ru", "Rh", "Os", "Ir", "V", "Cr", "Na", "K",
    "Ca", "Mg", "Fe",
}


def _has_metal(mol) -> bool:
    if mol is None:
        return False
    for a in mol.GetAtoms():
        if a.GetSymbol() in METAL_ELEMENTS:
            return True
    return False


def _same_connectivity(sub, prod) -> bool:
    """True when the two structures differ only in charge or oxidation.

    This has to be strict, because a hydroxylation keeps the heavy atom
    count, the element counts and the hydrogen count all identical:
    C-H becomes C-OH, so one C turns into one O and the hydrogen moves
    across. Atom counts alone therefore cannot tell a hydroxylation from
    a redox state change.

    The only thing left that can distinguish them is the formal charge.
    An oxidation state change (Fe(III) to Fe(II), a quinone reduced to
    a hydroquinone) changes the charge; a hydroxylation does not.
    """
    if sub is None or prod is None:
        return False
    try:
        from rdkit import Chem
        a = Chem.MolFromSmiles(Chem.MolToSmiles(sub))
        b = Chem.MolFromSmiles(Chem.MolToSmiles(prod))
        if a is None or b is None:
            return False
        if a.GetNumHeavyAtoms() != b.GetNumHeavyAtoms():
            return False
        ca = Counter(atom.GetSymbol() for atom in a.GetAtoms())
        cb = Counter(atom.GetSymbol() for atom in b.GetAtoms())
        if ca != cb:
            return False
        ha = sum(atom.GetTotalNumHs() for atom in a.GetAtoms())
        hb = sum(atom.GetTotalNumHs() for atom in b.GetAtoms())
        if ha != hb:
            return False

        def bonds(m):
            return sorted(
                (min(x.GetBeginAtomIdx(), x.GetEndAtomIdx()),
                 max(x.GetBeginAtomIdx(), x.GetEndAtomIdx()),
                 str(x.GetBondType())) for x in m.GetBonds())
        if bonds(a) != bonds(b):
            return False

        def sites(m):
            return sorted((atom.GetSymbol(), atom.GetDegree(),
                           atom.GetTotalNumHs(),
                           atom.GetIsAromatic())
                          for atom in m.GetAtoms())
        if sites(a) != sites(b):
            return False

        # the decisive test: the formal charge has to differ
        qa = sum(atom.GetFormalCharge() for atom in a.GetAtoms())
        qb = sum(atom.GetFormalCharge() for atom in b.GetAtoms())
        return qa != qb
    except Exception:
        return False


def run_prechecks(
    *,
    enzyme_name: str = "",
    substrate_name: str = "",
    product_name: str = "",
    substrate_smiles: str = "",
    product_smiles: str = "",
    evidence_type: str = "",
) -> Precheck:
    """The R2 pre-checks, run before any structure comparison."""
    pc = Precheck()
    en = (enzyme_name or "").strip()
    sn = (substrate_name or "").strip()
    pn = (product_name or "").strip()

    # --- NON_CYP_ENZYME_SUSPECT
    for pat in NON_CYP_ENZYME_PATTERNS:
        if pat.search(en):
            pc.markers.append("NON_CYP_ENZYME_SUSPECT")
            pc.notes.append(
                f"酶 {en} 是还原酶 (CPR 类), 不是 P450; "
                f"还原酶传递电子, 不催化底物转化为产物")
            break

    # --- COFACTOR_ROLE_SUSPECT
    # The substrate must be the cofactor itself, not a molecule that
    # carries a cofactor group.
    cof = False
    for pat in BARE_COFACTOR_PATTERNS:
        if pat.match(sn) or pat.match(pn):
            cof = True
            break
    if not cof and substrate_smiles:
        # a bare metal complex: the metal has to be there and the
        # organic part has to be a porphyrin-sized ligand, not a small
        # molecule that happens to have few carbons.
        try:
            from rdkit import Chem
            m = Chem.MolFromSmiles(substrate_smiles)
            if m is not None and _has_metal(m):
                carb = sum(1 for a in m.GetAtoms() if a.GetSymbol() == "C")
                # a porphyrin ligand has roughly twenty carbons; a
                # bare metal salt has almost none but also no ring
                # system worth calling a substrate
                rings = m.GetRingInfo().NumRings()
                if carb >= 10 and rings >= 3:
                    cof = True
        except Exception:
            pass
    if cof:
        pc.markers.append("COFACTOR_ROLE_SUSPECT")
        pc.notes.append(
            f"底物 {sn or '(无名称)'} 疑似辅因子或金属复合物本身 "
            f"(血红素/NADP/FAD/辅酶A), 可能被错误登记为普通底物")

    # --- structure level checks
    try:
        from rdkit import Chem
        sub = Chem.MolFromSmiles(substrate_smiles) if substrate_smiles else None
        prod = Chem.MolFromSmiles(product_smiles) if product_smiles else None
    except Exception:
        sub = prod = None

    if sub is not None and prod is not None:
        # --- REDOX_STATE_ONLY
        if _same_connectivity(sub, prod):
            pc.markers.append("REDOX_STATE_ONLY")
            pc.notes.append(
                "底物与产物骨架与连接性相同, 仅氧化态/电荷表述不同 "
                "(如 Fe(III)→Fe(II)); 这是真实的单电子还原, "
                "但不能按底物→产物的骨架转化建模, 需人工判断")

        # --- PRODUCT_ENTITY_MISRESOLVED
        # the product is a different chemical entity: a nicotinamide
        # dinucleotide standing in for a haem, for instance.
        up = (product_smiles or "").upper()
        if "P(=O)(O)" in up and "C1=CC(=C[N+]" in up:
            pc.markers.append("PRODUCT_ENTITY_MISRESOLVED")
            pc.notes.append(
                "产物结构解析成了 NADP (烟酰胺腺嘌呤二核苷酸磷酸), "
                "不是记录所写的产物; 这是实体身份错误, "
                "不是反应类型问题")
        elif _has_metal(sub) and not _has_metal(prod) and \
                pc.markers == [] and _peroxide_count(sub) == 0:
            # the product lost the metal: could be a legitimate reduction
            # or a mis-resolution. Only flag when the skeletons differ
            # wildly.
            pass

    return pc


def match_r1_subtype(
    *,
    enzyme_name: str = "",
    substrate_smiles: str = "",
    product_smiles: str = "",
) -> tuple[str, str]:
    """Which CYP74 rule, if any, fits. Returns (subtype, note)."""
    en = (enzyme_name or "").strip().upper()
    if not any(f in en for f in R1_ENZYME_FAMILIES):
        return "", ""

    try:
        from rdkit import Chem
        sub = Chem.MolFromSmiles(substrate_smiles) if substrate_smiles else None
        prod = Chem.MolFromSmiles(product_smiles) if product_smiles else None
    except Exception:
        return "", ""

    if sub is None or prod is None:
        return "", ""

    # the substrate must actually carry a peroxide
    if _peroxide_count(sub) == 0:
        return "", ""

    # The transformation conserves the heavy atoms. A hydroperoxide
    # rearrangement either loses one oxygen (epoxide, divinyl ether) or
    # keeps the oxygen count while moving it (hydroperoxide to
    # hydroxy-epoxide). Both are legitimate outcomes, so the test is
    # the atom economy of the reaction, not a fixed delta.
    d = _delta_formula(sub, prod)
    heavy_ok = all(k in ("O", "H") for k, v in d.items() if v != 0)
    if not heavy_ok:
        return "", ""
    dO = d.get("O", 0)
    if dO not in (-1, 0):
        return "", ""

    if _has_epoxide(prod):
        return "hydroperoxide_to_epoxide", (
            "产物含环氧基, 与过氧化物脱水重排一致"
            + ("" if dO == -1 else " (氧原子数守恒, 环氧与羟基同时出现)"))
    if _has_divinyl_ether(prod):
        return "hydroperoxide_to_divinyl_ether", (
            "产物含烯醇醚, 与过氧化物脱水重排一致")
    if _has_alcohol(prod):
        return "hydroperoxide_to_alcohol", (
            "产物含醇羟基, 与过氧化物还原一致"
            + ("" if dO == -1 else " (氧原子数守恒)"))
    return "", ""


def predict_status(
    *,
    row: dict[str, Any],
    sub_smiles: str = "",
    prod_smiles: str = "",
    old_status: str = "",
    evidence_type: str = "",
) -> dict[str, Any]:
    """The predicted status under the extended rules.

    Returns the predicted status, the rule that fired, the reason and
    the precheck markers. This is a prediction for the work layer; the
    formal library keeps its own chemical_status_frozen untouched.
    """
    sub = (sub_smiles or row.get("substrate_smiles") or "").strip()
    prod = (prod_smiles or row.get("product_smiles") or "").strip()
    enzyme = (row.get("enzyme") or row.get("酶") or
              row.get("enzyme_name") or row.get("酶基因符号") or "").strip()
    sname = (row.get("substrate_name") or row.get("底物名称") or "").strip()
    pname = (row.get("product_name") or row.get("产物名称") or "").strip()
    etype = (evidence_type or row.get("evidence_type") or
             row.get("原文证据类型") or "").strip()

    pc = run_prechecks(
        enzyme_name=enzyme,
        substrate_name=sname,
        product_name=pname,
        substrate_smiles=sub,
        product_smiles=prod,
        evidence_type=etype,
    )

    out: dict[str, Any] = {
        "predicted_chem_status": "",
        "fired_rule": "",
        "prediction_reason": "",
        "precheck_markers": pc.as_dict()["precheck_markers"],
        "precheck_notes": pc.as_dict()["precheck_notes"],
        "r1_subtype": "",
        "old_chem_status": old_status,
    }

    # ---- R2 takes precedence: a precheck makes the structure
    # comparison meaningless, so nothing else is evaluated.
    if pc.blocked:
        # Every marker that fired is kept. A haem record can be both a
        # cofactor role problem and a redox state change, and the two
        # say different things, so the record has to carry both.
        order = ("PRODUCT_ENTITY_MISRESOLVED",
                 "NON_CYP_ENZYME_SUSPECT",
                 "COFACTOR_ROLE_SUSPECT",
                 "REDOX_STATE_ONLY")
        fired = [m for m in order if m in pc.markers]
        status_for = {
            "PRODUCT_ENTITY_MISRESOLVED": "REVIEW_ENTITY_ERROR",
            "NON_CYP_ENZYME_SUSPECT": "REVIEW_NON_CYP_ENZYME",
            "COFACTOR_ROLE_SUSPECT": "REVIEW_COFACTOR_ROLE",
            "REDOX_STATE_ONLY": "REVIEW_REDOX_STATE",
        }
        out["fired_rule"] = "R2:" + "+".join(fired)
        out["predicted_chem_status"] = status_for[fired[0]]
        out["prediction_reason"] = pc.notes
        return out

    # ---- R1
    subtype, note = match_r1_subtype(
        enzyme_name=enzyme,
        substrate_smiles=sub,
        product_smiles=prod,
    )
    if subtype:
        out["r1_subtype"] = subtype
        out["fired_rule"] = f"R1:{subtype}"
        out["predicted_chem_status"] = "RULE_COMPATIBLE_REVIEW"
        out["prediction_reason"] = (
            f"{R1_SUBTYPES[subtype]['label_zh']}; {note}. "
            f"规则兼容但未确认: ΔFormula=-O 与 MCS 门槛不能单独证明"
            f"反应正确, 仍需核对原子连接、立体化学与完整反应规则; "
            f"取得原文证据并通过完整规则验证后方可升级 PASS")
        return out

    return out
