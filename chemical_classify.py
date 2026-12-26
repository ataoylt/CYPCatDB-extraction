"""化学与代谢通路维度：大类 + 化学本体（关键词 + 可选 RDKit）。"""

from __future__ import annotations

import re

# (metabolic_class, chemical_ontology, patterns)
_RULES: list[tuple[str, str, tuple[str, ...]]] = [
    (
        "Terpenoids",
        "Triterpenoid",
        ("amyrin", "oleanane", "ursane", "ginsenoside", "triterpene", "betulin", "lupeol"),
    ),
    (
        "Terpenoids",
        "Diterpenoid",
        ("artemisinin", "taxol", "paclitaxel", "diterpene", "kaurene", "miltiradiene", "tanshinone"),
    ),
    (
        "Terpenoids",
        "Monoterpenoid",
        ("limonene", "pinene", "menthol", "monoterpene", "geraniol", "linalool"),
    ),
    (
        "Terpenoids",
        "Sesquiterpenoid",
        ("sesquiterpene", "valencene", "parthenolide", "costunolide"),
    ),
    (
        "Alkaloids",
        "Isoquinoline alkaloid",
        ("berberine", "morphine", "codeine", "sanguinarine", "isoquinoline"),
    ),
    (
        "Alkaloids",
        "Indole alkaloid",
        ("vinblastine", "vincristine", "strictosidine", "indole alkaloid"),
    ),
    (
        "Phenylpropanoids",
        "Flavonoid",
        ("flavonoid", "flavone", "flavonol", "apigenin", "luteolin", "quercetin", "kaempferol", "naringenin"),
    ),
    (
        "Phenylpropanoids",
        "Lignan",
        ("lignan", "pinoresinol", "matairesinol", "podophyllotoxin"),
    ),
    (
        "Phenylpropanoids",
        "Coumarin",
        ("coumarin", "umbelliferone", "scopoletin", "psoralen"),
    ),
    (
        "Phenylpropanoids",
        "Hydroxycinnamate",
        ("caffeic", "ferulic", "p-coumaric", "sinapic", "cinnamic", "rosmarinic"),
    ),
    (
        "Glucosinolates",
        "Glucosinolate",
        ("glucosinolate", "glucobrassicin", "sinigrin", "gluconasturtiin"),
    ),
    (
        "Cyanogenic glycosides",
        "Cyanogenic glycoside",
        ("amygdalin", "dhurrin", "linamarin", "cyanogenic"),
    ),
    (
        "Steroids",
        "Phytosterol",
        ("sitosterol", "campesterol", "stigmasterol", "cholesterol", "ergosterol"),
    ),
    (
        "Lipids",
        "Fatty acid",
        ("fatty acid", "palmitic", "oleic", "linoleic", "stearic", "lipid"),
    ),
]


def _mw_from_smiles(smiles: str | None) -> str:
    s = (smiles or "").strip()
    if not s:
        return ""
    try:
        from rdkit import Chem  # type: ignore
        from rdkit.Chem import Descriptors  # type: ignore

        mol = Chem.MolFromSmiles(s)
        if mol is None:
            return ""
        return f"{Descriptors.ExactMolWt(mol):.4f}"
    except Exception:
        return ""


def classify_compound(name: str | None, smiles: str | None = None) -> dict[str, str]:
    n = (name or "").strip()
    nu = n.lower()
    metabolic = "Other"
    ontology = ""

    for mclass, ont, pats in _RULES:
        if any(p in nu for p in pats):
            metabolic = mclass
            ontology = ont
            break

    if not ontology and metabolic == "Other":
        if re.search(r"glucoside|glycoside|udp|glc", nu):
            metabolic = "Glycosides"
            ontology = "Glycoside"
        elif re.search(r"acid$|oate$", nu):
            metabolic = "Organic acids"
            ontology = "Carboxylic acid derivative"

    return {
        "metabolic_class": metabolic,
        "chemical_ontology": ontology,
        "exact_mass": _mw_from_smiles(smiles),
    }
