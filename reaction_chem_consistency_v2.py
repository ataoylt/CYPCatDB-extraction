#!/usr/bin/env python3
"""PCYPCatDB chemical rules, version 2 (work layer).

This is a new module. The existing
``reaction_chem_consistency.validate_chem_consistency_row`` is left
untouched so that the old and the new rules can be run side by side and
the difference reported. Nothing here writes to the formal library:
the module only produces a *predicted* chemical status.

Three additions over the old rules.

R1, the CYP74 lipid hydroperoxide rules
    A plant lipoxygenase pathway enzyme turns a lipid hydroperoxide into
    three different products, and none of them is a hydroxylation:

      hydroperoxide -> epoxide           dehydration and rearrangement
      hydroperoxide -> divinyl ether     a hemiacetal rearrangement
      hydroperoxide -> alcohol           reduction of the peroxide

    The old rule read a loss of one oxygen as a hydroxylation that did
    not happen and called every one of them a conflict. The new rule
    recognises the three chemistry types.

    A match does NOT become PASS. It becomes RULE_COMPATIBLE_REVIEW:
    a delta formula, a coverage number and a functional group do not
    prove a reaction. Atom connectivity, stereochemistry and the full
    rule set still have to be checked, and with original evidence in
    hand the record can then be promoted.

R2, the pre-checks
    Four things have to be settled before the structure comparison can
    say anything:

      NON_CYP_ENZYME_SUSPECT
          the enzyme is a cytochrome P450 reductase, not a P450. A
          reductase passes electrons and produces no catalytic product.

      COFACTOR_ROLE_SUSPECT
          the substrate is a haem or another cofactor. It may have been
          recorded as an ordinary substrate when it is really the
          prosthetic group of the enzyme.

      REDOX_STATE_ONLY
          substrate and product differ only in oxidation state or
          formal charge. Ferric to ferrous haem IS a real one electron
          reduction, so this is NOT the same as no reaction.

      PRODUCT_ENTITY_MISRESOLVED
          the product structure resolves to a different compound
          altogether. A haem record whose product came out as NADP is
          an entity resolution failure, not a chemistry failure.

R3, the event level chemistry record
    The delta formula, the maximum common substructure and the atom
    mapping belong next to the event, in one place, so that any review
    can be done from a single row.

The statuses produced here are predictions. They never overwrite
``event.chemical_status_frozen``.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field, asdict
from typing import Optional

from rdkit import Chem, RDLogger
from rdkit.Chem import rdFMCS, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

# --------------------------------------------------------------------------
# status vocabulary
# --------------------------------------------------------------------------

# the old checker
OLD_STATUSES = ("PASS", "REVIEW", "FAIL", "CONFLICT", "SKIP")

# the new predicted status. RULE_COMPATIBLE_REVIEW replaces the old
# CONFLICT for the lipid hydroperoxide cases: the rule no longer
# contradicts the record, but the record has not been proven either.
NEW_RULE_COMPATIBLE_REVIEW = "RULE_COMPATIBLE_REVIEW"

# the R2 pre-check outcomes. These are not chemical verdicts at all:
# they say the record must not be judged as a CYP catalytic reaction
# until a human has looked at it.
PRECHECK_NON_CYP_ENZYME = "NON_CYP_ENZYME_SUSPECT"
PRECHECK_COFACTOR_ROLE = "COFACTOR_ROLE_SUSPECT"
PRECHECK_REDOX_ONLY = "REDOX_STATE_ONLY"
PRECHECK_PRODUCT_ENTITY = "PRODUCT_ENTITY_MISRESOLVED"

PRECHECK_STATUSES = (
    PRECHECK_NON_CYP_ENZYME,
    PRECHECK_COFACTOR_ROLE,
    PRECHECK_REDOX_ONLY,
    PRECHECK_PRODUCT_ENTITY,
)

ALL_STATUSES = OLD_STATUSES + (NEW_RULE_COMPATIBLE_REVIEW,) + \
    PRECHECK_STATUSES

# enzymes that transfer electrons rather than catalysing a conversion
NON_CYP_ENZYME_PATTERN = re.compile(
    r"^(CPR|NADPH[- ]?cytochrome\s*P450\s*reductase|"
    r"cytochrome\s*P450\s*reductase|PDA|POR|FNR|ferredoxin[- ]"
    r"NAD(P)?H?\s*reductase)", re.I)

# cofactors that must never be an ordinary substrate
COFACTOR_HINTS = (
    "heme", "haem", "hemin", "cytochrome c", "ferredoxin", "nadp",
    "nadph", "nad+", "fmn", "fad", "coenzyme a", "coa", "ubiquinone",
    "plastoquinone", "ascorbate", "glutathione", "gsH",
)

# a metal in the substrate is the giveaway for a prosthetic group
METAL_TOKENS = ("[Fe", "[Fe-", "[fe", "[Cu", "[Mn", "[Zn", "[Mg", "[Co",
                "[Mo", "[Ni", "[Na", "[K", "[Ca")

# nicotinamide cofactor signature: the pyridinium ring plus phosphates
NAD_SIG = re.compile(r"C1=CC\(=C\[N\+\]\(=C1\)|c1cc\[n\]|\[n\+\]", re.I)


# --------------------------------------------------------------------------
# data holders
# --------------------------------------------------------------------------

@dataclass
class ChemistryRecord:
    """The event level chemistry record (R3)."""
    event_id: str
    substrate_smiles: str = ""
    product_smiles: str = ""
    reaction_type: str = ""
    enzyme: str = ""
    substrate_name: str = ""
    product_name: str = ""
    delta_formula: str = ""
    mcs: str = ""
    atom_mapping: str = ""
    formula_substrate: str = ""
    formula_product: str = ""
    status: str = ""
    old_status: str = ""
    rules_hit: list = field(default_factory=list)
    reason: str = ""
    confidence: str = ""
    precheck: str = ""


@dataclass
class AdjudicationResult:
    status: str
    reason: str
    rules_hit: list
    confidence: str = ""
    precheck: str = ""
    chemistry: Optional[ChemistryRecord] = None


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

def mol(smiles: str):
    if not smiles:
        return None
    return Chem.MolFromSmiles(smiles)


def formula(smiles: str) -> str:
    m = mol(smiles)
    if m is None:
        return ""
    return rdMolDescriptors.CalcMolFormula(m)


def mcs_coverage(sub: str, pro: str) -> str:
    """The fraction of the substrate covered by the common substructure."""
    a, b = mol(sub), mol(pro)
    if a is None or b is None:
        return ""
    try:
        res = rdFMCS.FindMCS([a, b], timeout=10)
    except Exception:
        return ""
    if res.numAtoms == 0:
        return "0.000"
    return f"{res.numAtoms / a.GetNumAtoms():.3f}"


def atom_map(sub: str, pro: str) -> str:
    """The heavy atom mapping of the common substructure.

    Reported as the number of heavy atoms that map onto each other and
    the count of substrate heavy atoms that do not. A reaction that only
    rearranges the skeleton maps nearly everything.
    """
    a, b = mol(sub), mol(pro)
    if a is None or b is None:
        return ""
    try:
        res = rdFMCS.FindMCS([a, b], timeout=10)
    except Exception:
        return ""
    if res.numAtoms == 0:
        return "mapped=0;unmapped=" + str(a.GetNumHeavyAtoms())
    smarts = res.smartsString
    try:
        patt = Chem.MolFromSmarts(smarts)
    except Exception:
        return ""
    if patt is None:
        return ""
    match_a = a.GetSubstructMatches(patt)
    match_b = b.GetSubstructMatches(patt)
    if not match_a or not match_b:
        return "mapped=0;unmapped=" + str(a.GetNumHeavyAtoms())
    best = max((len(m) for m in match_a), default=0)
    unmapped = a.GetNumHeavyAtoms() - best
    return f"mapped={best};unmapped={unmapped}"


def heavy_atom_count(smiles: str) -> int:
    m = mol(smiles)
    return m.GetNumHeavyAtoms() if m is not None else 0


def has_metal(smiles: str) -> bool:
    if not smiles:
        return False
    return any(tok in smiles for tok in METAL_TOKENS)


def is_nad_like(smiles: str) -> bool:
    """NADP / NADPH / NAD / FAD: a nicotinamide or flavin cofactor."""
    if not smiles:
        return False
    s = smiles.upper()
    if "P(=O)(O)" in s and NAD_SIG.search(smiles):
        return True
    # FAD: isoalloxazine ring
    if "C1=CC2=NC3=C" in s and "N1C=CC2" in s:
        return True
    return False


def is_heme_like(smiles: str) -> bool:
    """A porphyrin with an iron."""
    if not smiles:
        return False
    s = smiles.upper()
    return "[FE" in s and ("C2=[N+]3C1=C" in s or "C2=N3" in s or
                           "[N+]3" in s)


def is_cofactor_name(name: str) -> bool:
    n = (name or "").lower()
    return any(h in n for h in COFACTOR_HINTS)


def element_profile(smiles: str) -> dict:
    """The element counts of a structure, ignoring hydrogens."""
    m = mol(smiles)
    if m is None:
        return {}
    prof = {}
    for atom in m.GetAtoms():
        sym = atom.GetSymbol()
        prof[sym] = prof.get(sym, 0) + 1
    return prof


def redox_only_change(sub: str, pro: str) -> bool:
    """True when the two structures differ only in charge or oxidation.

    The heavy atom skeleton, the element profile and the bond orders of
    the heavy atom framework are compared. A ferric to ferrous haem
    has the same atoms and the same bonds and differs only in the
    formal charge on the iron.
    """
    a, b = mol(sub), mol(pro)
    if a is None or b is None:
        return False
    if a.GetNumHeavyAtoms() != b.GetNumHeavyAtoms():
        return False
    if element_profile(sub) != element_profile(pro):
        return False
    # compare the heavy atom graph ignoring charges
    def skeleton(m):
        adj = {}
        for atom in m.GetAtoms():
            idx = atom.GetIdx()
            nbrs = []
            for nb in atom.GetNeighbors():
                bond = m.GetBondBetweenAtoms(idx, nb.GetIdx())
                nbrs.append((nb.GetIdx(),
                             str(bond.GetBondType()),
                             nb.GetSymbol()))
            adj[idx] = (atom.GetSymbol(),
                        atom.GetTotalDegree(),
                        atom.GetIsAromatic(),
                        tuple(sorted(nbrs)))
        return adj
    try:
        if skeleton(a) != skeleton(b):
            return False
    except Exception:
        return False
    # the only difference allowed is the formal charge
    ca = sum(atom.GetFormalCharge() for atom in a.GetAtoms())
    cb = sum(atom.GetFormalCharge() for atom in b.GetAtoms())
    return ca != cb or _has_charge_difference(a, b)


def _has_charge_difference(a, b) -> bool:
    try:
        ca = sorted(atom.GetFormalCharge() for atom in a.GetAtoms())
        cb = sorted(atom.GetFormalCharge() for atom in b.GetAtoms())
    except Exception:
        return False
    return ca != cb


# --------------------------------------------------------------------------
# R1: the CYP74 lipid hydroperoxide rules
# --------------------------------------------------------------------------

# the three chemistry types of the plant lipoxygenase pathway
LIPOXYGENASE_BRANCHES = (
    ("EPOXIDE", (
        "epoxy", "epoxyoctadeca", "epoxyoctadecatrienoate",
        "epoxyoctadecadienoate", "epoxyoleate", "epoxyalkane",
        "9,10-epoxy", "12,13-epoxy", "15,16-epoxy",
    )),
    ("DIVINYL_ETHER", (
        "divinyl", "ether", "colneleate", "colneleic", "colnelenic",
        "heptadienyl", "vinyl ether", "enyol ether",
    )),
    ("ALCOHOL", (
        "hydroxy-octadec", "hydroxyoctadec", "octadecanol",
        "octadienol", "octadecatrienol", "alcohol",
    )),
)


def classify_lipoxygenase_branch(sub_name: str, pro_name: str,
                                 sub_smiles: str, pro_smiles: str) -> str:
    """Which of the three lipoxygenase chemistry types this record is.

    The three types are distinct reactions with distinct products:
      hydroperoxide -> epoxide        dehydration and rearrangement
      hydroperoxide -> divinyl ether  a hemiacetal rearrangement
      hydroperoxide -> alcohol        reduction of the peroxide

    A product can carry more than one word ("11-hydroxy-12,13-epoxy"),
    so the most specific branch is chosen first: the divinyl ether
    markers, then the alcohol markers, then the epoxide markers.
    """
    p = (pro_name or "").lower()
    s = (sub_name or "").lower()
    if "hydroperoxy" not in s and "hydroperoxy" not in p:
        return ""

    # the product name is the primary signal. The branch order is
    # deliberate: the divinyl ether markers are unambiguous, the
    # alcohol markers are checked before the epoxide markers because
    # "11-hydroxy-12,13-epoxy" names both a hydroxyl and an epoxide
    # and is a reduction followed by a rearrangement.
    order = ("DIVINYL_ETHER", "ALCOHOL", "EPOXIDE")
    lookup = dict(LIPOXYGENASE_BRANCHES)
    for branch in order:
        for m in lookup[branch]:
            if m in p:
                return branch

    # fall back on the product structure
    pro = mol(pro_smiles)
    if pro is not None:
        smi = Chem.MolToSmiles(pro).lower()
        # a divinyl ether has a C=C-O-C=C fragment
        if re.search(r"C=COCC=C|C=COCCC=C", smi):
            return "DIVINYL_ETHER"
        # an epoxide is a three membered ring with one oxygen
        for ring in pro.GetRingInfo().AtomRings():
            if len(ring) == 3:
                syms = [pro.GetAtomWithIdx(i).GetSymbol() for i in ring]
                if syms.count("O") == 1:
                    return "EPOXIDE"
        # an alcohol has a free OH and no peroxide left
        if "OO" not in smi:
            n_o = sum(1 for at in pro.GetAtoms() if at.GetSymbol() == "O")
            if n_o >= 1:
                return "ALCOHOL"
    return "UNCLASSIFIED"


def rule_r1_lipoxygenase(rec: ChemistryRecord) -> Optional[AdjudicationResult]:
    """R1: the CYP74 lipid hydroperoxide branch.

    Returns a RULE_COMPATIBLE_REVIEW, never a PASS. The record is
    compatible with a known reaction type, which is enough to take it
    out of the conflict bucket, but not enough to call it proven.
    """
    branch = classify_lipoxygenase_branch(
        rec.substrate_name, rec.product_name,
        rec.substrate_smiles, rec.product_smiles)
    if not branch:
        return None

    # the substrate has to be a peroxide
    sub = mol(rec.substrate_smiles)
    if sub is None:
        return None
    smi_sub = Chem.MolToSmiles(sub)
    if "OO" not in smi_sub:
        return None

    cov = rec.mcs or mcs_coverage(rec.substrate_smiles, rec.product_smiles)
    reason = {
        "EPOXIDE": ("CYP74 型脂质过氧化物脱水重排: 底物为脂质氢过氧化物, "
                    "产物为环氧化物. ΔFormula=-O 对应失去 H2O, "
                    "不是羟化反应. 新规则与该记录相容."),
        "DIVINYL_ETHER": ("CYP74 型脂质过氧化物烯醇醚生成: 底物为脂质氢过"
                          "氧化物, 产物为二烯醚 (divinyl ether). "
                          "ΔFormula=-O 对应失去 H2O, 不是羟化反应. "
                          "新规则与该记录相容."),
        "ALCOHOL": ("CYP74 型脂质过氧化物还原为醇: 底物为脂质氢过氧化物, "
                    "产物为醇. ΔFormula=-O 对应过氧键的还原, "
                    "不是羟化反应. 新规则与该记录相容."),
        "UNCLASSIFIED": ("底物为脂质氢过氧化物, 但产物类型无法归入 "
                         "环氧/二烯醚/醇三类中的任何一类. "
                         "需人工判定."),
    }[branch]

    return AdjudicationResult(
        status=NEW_RULE_COMPATIBLE_REVIEW,
        reason=reason + f" [覆盖度 MCS={cov}, 原子映射 {rec.atom_mapping or '未计算'}. "
                        "规则相容不等于已证实: 原子连接、立体化学与完整规则"
                        "仍需核验, 取得原文证据并通过完整验证后方可升级 PASS.]",
        rules_hit=["R1_LIPOXYGENASE_" + branch],
        confidence="MEDIUM",
        chemistry=rec,
    )


# --------------------------------------------------------------------------
# R2: the pre-checks
# --------------------------------------------------------------------------

def rule_r2_prechecks(rec: ChemistryRecord) -> Optional[AdjudicationResult]:
    """R2: the four pre-checks that run before the structure comparison.

    The order matters. The enzyme check comes first because a record
    whose enzyme is a reductase is not a CYP catalytic reaction whatever
    the structures say. The entity check comes before the redox check
    because a product that resolved to a different compound is an
    entity failure, not an oxidation state difference.
    """
    sub, pro = rec.substrate_smiles, rec.product_smiles

    # --- entity resolution check, independent of the enzyme ----------
    # A product that resolved to a nicotinamide cofactor when the
    # substrate is a haem is an entity failure. This is checked on its
    # own so that the flag survives even when the enzyme check fires
    # first: a record can be both a non-CYP enzyme record and an
    # entity resolution failure.
    entity_problem = None
    if is_nad_like(pro) and not is_nad_like(sub):
        entity_problem = (
            "产物结构解析成了烟酰胺类辅因子 (NADP/NADPH), "
            "与底物不是同一化学实体. 这是产物实体解析错误, "
            "不是化学一致性问题. 需回原文重新解析产物.")

    # --- 1. the enzyme is not a P450 --------------------------------
    enz = (rec.enzyme or "").strip()
    if enz and NON_CYP_ENZYME_PATTERN.match(enz):
        hits = ["R2_NON_CYP_ENZYME"]
        reason = (f"酶为 {enz}, 属于细胞色素 P450 还原酶或同类电子供体, "
                  "不是 P450 催化酶. 还原酶只传递电子, 不产生催化产物. "
                  "该记录不应作为 CYP 催化反应进入训练或发布层. "
                  "需回原文确认其角色.")
        if entity_problem:
            hits.append("R2_PRODUCT_ENTITY_MISRESOLVED")
            reason += " 另: " + entity_problem
        return AdjudicationResult(
            status=PRECHECK_NON_CYP_ENZYME,
            reason=reason,
            rules_hit=hits,
            confidence="HIGH",
            precheck=PRECHECK_NON_CYP_ENZYME,
            chemistry=rec,
        )

    # --- 2. the product resolved to a different compound ------------
    if entity_problem:
        return AdjudicationResult(
            status=PRECHECK_PRODUCT_ENTITY,
            reason=entity_problem,
            rules_hit=["R2_PRODUCT_ENTITY_MISRESOLVED"],
            confidence="HIGH",
            precheck=PRECHECK_PRODUCT_ENTITY,
            chemistry=rec,
        )

    # --- 3. the substrate is a cofactor -----------------------------
    name_is_cofactor = is_cofactor_name(rec.substrate_name)
    struct_is_haem = is_heme_like(sub) or has_metal(sub)
    if name_is_cofactor or struct_is_haem:
        # a redox state only change on a cofactor is its own case
        if struct_is_haem and redox_only_change(sub, pro):
            return AdjudicationResult(
                status=PRECHECK_REDOX_ONLY,
                reason=("底物为血红素 (含铁的卟啉), 产物与其差别仅在铁的"
                        "氧化态或形式电荷 (Fe(III) 与 Fe(II)). "
                        "这本身可以是一次真实的单电子还原, "
                        "不能仅凭骨架相同或 MCS=1.0 判为无反应. "
                        "但血红素是酶的辅基, 不是普通底物, "
                        "且该记录不应作为 CYP 催化反应进入训练或发布层. "
                        "需回原文确认底物角色与电子传递过程."),
                rules_hit=["R2_COFACTOR_ROLE", "R2_REDOX_STATE_ONLY"],
                confidence="MEDIUM",
                precheck=PRECHECK_REDOX_ONLY,
                chemistry=rec,
            )
        return AdjudicationResult(
            status=PRECHECK_COFACTOR_ROLE,
            reason=("底物是血红素或其他辅因子 (含金属或名称属于辅因子), "
                    "可能是酶的辅基被误登记为普通底物. "
                    "需回原文核对底物角色."),
            rules_hit=["R2_COFACTOR_ROLE"],
            confidence="MEDIUM",
            precheck=PRECHECK_COFACTOR_ROLE,
            chemistry=rec,
        )

    # --- 4. the change is only the oxidation state -------------------
    if redox_only_change(sub, pro):
        return AdjudicationResult(
            status=PRECHECK_REDOX_ONLY,
            reason=("底物与产物的差别仅在氧化态或形式电荷, 重原子骨架与"
                    "键级完全一致. 这可能是一次真实的氧化还原过程, "
                    "不应仅因 MCS=1.0 判为无反应. 需人工确认."),
            rules_hit=["R2_REDOX_STATE_ONLY"],
            confidence="MEDIUM",
            precheck=PRECHECK_REDOX_ONLY,
            chemistry=rec,
        )

    return None


# --------------------------------------------------------------------------
# the entry point
# --------------------------------------------------------------------------

def predict_chemical_status(rec: ChemistryRecord) -> AdjudicationResult:
    """The predicted chemical status for one event.

    The pre-checks run first. A record that trips one of them is not
    judged as a CYP catalytic reaction at all, whatever the structure
    comparison would say.
    """
    rec.formula_substrate = formula(rec.substrate_smiles)
    rec.formula_product = formula(rec.product_smiles)
    if rec.formula_substrate and rec.formula_product:
        rec.delta_formula = (f"{rec.formula_substrate} -> "
                             f"{rec.formula_product}")
    if not rec.mcs:
        rec.mcs = mcs_coverage(rec.substrate_smiles, rec.product_smiles)
    if not rec.atom_mapping:
        rec.atom_mapping = atom_map(rec.substrate_smiles, rec.product_smiles)

    pre = rule_r2_prechecks(rec)
    if pre is not None:
        rec.status = pre.status
        rec.rules_hit = pre.rules_hit
        rec.reason = pre.reason
        rec.confidence = pre.confidence
        rec.precheck = pre.precheck
        pre.chemistry = rec
        return pre

    r1 = rule_r1_lipoxygenase(rec)
    if r1 is not None:
        rec.status = r1.status
        rec.rules_hit = r1.rules_hit
        rec.reason = r1.reason
        rec.confidence = r1.confidence
        r1.chemistry = rec
        return r1

    # no new rule applies: the old checker decides
    from reaction_chem_consistency import validate_chem_consistency_row
    out = validate_chem_consistency_row(
        {"reaction_type": rec.reaction_type or "", "enzyme_class": ""},
        sub_smiles=rec.substrate_smiles, prod_smiles=rec.product_smiles)
    old = out.get("chem_consistency_status", "SKIP")
    rec.status = old
    rec.reason = out.get("chem_consistency_note", "")
    rec.confidence = ""
    rec.rules_hit = ["OLD_RULE"]
    return AdjudicationResult(status=old, reason=rec.reason,
                              rules_hit=["OLD_RULE"], chemistry=rec)
