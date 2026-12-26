"""Natural-product biosynthesis catalog: event schema, classes, pathway queue, species pool.

The database unit is a catalytic event (organism → P450 → substrate → reaction → product),
not an enzyme catalog and not a species CYPome.
"""

from __future__ import annotations

import re

# Incomplete E–S–P is allowed. Pharmacology / primary metabolism / hormone signalling is not.
ABSTRACT_TRIAGE_PROMPT = """Evaluate if this abstract links a named cytochrome P450 (CYP number or BGC P450 gene such as orf4/EmeO) to NATURAL PRODUCT BIOSYNTHESIS (a named metabolite, scaffold, or biosynthetic gene cluster).
Output KEEP if a specific P450 is associated with biosynthesis of a natural product, even without a named substrate/product pair (cluster papers, knockouts, heterologous BGCs are KEEP).
Output DROP if it is human/mammalian drug metabolism, pharmacokinetics, primary metabolism only (fatty acids, housekeeping sterols), hormone signalling without a specialized metabolite, detoxification of xenobiotics, or there is no named P450.
Reply with only KEEP or DROP."""

BIOSYNTHETIC_EVENT_EXTRACT_PROMPT = """You extract natural-product biosynthetic P450 events from a reconstructed scientific paper.

This is a provenance knowledge base for NATURAL PRODUCT BIOSYNTHESIS only.
Do NOT extract human/mammalian drug-metabolizing CYPs, fatty-acid/cutin housekeeping CYPs, or hormone-only CYPs (brassinosteroid/ABA) unless they act on a specialized natural-product scaffold.

A complete enzyme–substrate–product triple is preferred but NOT required.
If the paper says a named P450 belongs to a named natural-product pathway or biosynthetic gene cluster, extract the event even when substrate and product are unknown.

Output JSON only:
{"events":[
  {
    "organism": "Latin binomial of the native producer, not the E. coli/yeast host",
    "enzyme": "specific CYP number or BGC P450 gene (CYP105A1, EmeO, orf4). Never bare 'P450'",
    "substrate": "direct substrate if stated; else empty string",
    "product": "direct product if stated; else empty string",
    "reaction_type": "Hydroxylation|Epoxidation|O-demethylation|C-C cleavage|Aryl-aryl ether formation|Other|Unknown",
    "natural_product_pathway": "REQUIRED: named natural product or pathway (natamycin, taxol, aflatoxin, stambomycin…)",
    "biosynthetic_class": "terpenoid|alkaloid|polyketide|macrolide|meroterpenoid|mycotoxin|peptide_nrp|phenylpropanoid_flavonoid|glycoside|other_np",
    "evidence_tier": "Gold|Silver|Bronze|Inferred",
    "evidence_level": "L1_direct|L2_pathway|L3_bgc|L4_inferred",
    "evidence_span": "ONE contiguous verbatim passage (1–3 consecutive sentences)"
  }
]}

L1_direct / Gold = in-vitro purified/recombinant assay or precise in-vivo conversion with named substrate AND product.
L2_pathway / Silver = knockout/mutant accumulation or feeding that locks the step; substrate/product mostly identified.
L3_bgc / Bronze = BGC-associated: bioinformatics or heterologous cluster expression places the CYP in that natural-product pathway without resolved intermediates.
L4_inferred / Inferred = co-expression or transcriptome 'proposed' involvement in a named NP pathway; quarantine-grade.

Required: organism, enzyme, natural_product_pathway, evidence_span.
Optional (may be empty): substrate, product, reaction_type.
DROP if the catalyst is not a P450, the claim is not natural-product biosynthesis, or you cannot copy evidence_span verbatim.
If nothing qualifies, output {"events":[]}.
"""

BIOSYNTHETIC_EVENT_JSON_KEYS = (
    "organism",
    "enzyme",
    "substrate",
    "product",
    "reaction_type",
    "natural_product_pathway",
    "biosynthetic_class",
    "evidence_tier",
    "evidence_level",
    "evidence_span",
)

BIOSYNTHETIC_EVENT_FIELDS = (
    "organism",
    "kingdom",
    "enzyme",
    "enzyme_family",
    "substrate",
    "product",
    "reaction_type",
    "natural_product",
    "biosynthetic_pathway",
    "biosynthetic_class",
    "evidence_level",  # L1_direct | L2_pathway | L3_bgc | L4_inferred | quarantine
    "evidence_type",
    "evidence_span",
    "publication",
)

BIOSYNTHETIC_CLASSES = (
    "terpenoid",
    "alkaloid",
    "polyketide",
    "phenylpropanoid_flavonoid",
    "macrolide",
    "meroterpenoid",
    "mycotoxin",
    "peptide_nrp",
    "glycoside",
    "steroid_np",
    "other_np",
    "not_np",
)

# Class → representative pathways → organisms (not species-first).
PATHWAY_QUEUE: list[dict[str, str]] = [
    {
        "pathway_id": "artemisinin",
        "priority": "S",
        "biosynthetic_class": "terpenoid",
        "natural_product": "artemisinin",
        "core_organisms": "Artemisia annua",
        "query": "artemisinin biosynthesis CYP OR CYP71AV1 amorpha-4,11-diene",
    },
    {
        "pathway_id": "taxol",
        "priority": "S",
        "biosynthetic_class": "terpenoid",
        "natural_product": "paclitaxel",
        "core_organisms": "Taxus",
        "query": "taxol OR paclitaxel biosynthesis P450 CYP725 taxadiene",
    },
    {
        "pathway_id": "tanshinone",
        "priority": "S",
        "biosynthetic_class": "terpenoid",
        "natural_product": "tanshinone",
        "core_organisms": "Salvia miltiorrhiza",
        "query": "tanshinone biosynthesis cytochrome P450 Salvia",
    },
    {
        "pathway_id": "mia_vinblastine",
        "priority": "S",
        "biosynthetic_class": "alkaloid",
        "natural_product": "vinblastine / catharanthine / vindoline",
        "core_organisms": "Catharanthus roseus",
        "query": "indole alkaloid biosynthesis P450 Catharanthus CYP71",
    },
    {
        "pathway_id": "bia_morphine",
        "priority": "S",
        "biosynthetic_class": "alkaloid",
        "natural_product": "morphine / reticuline alkaloids",
        "core_organisms": "Papaver somniferum; Coptis; Eschscholzia",
        "query": "benzylisoquinoline alkaloid biosynthesis P450 CYP719 CYP80",
    },
    {
        "pathway_id": "aflatoxin",
        "priority": "S",
        "biosynthetic_class": "polyketide",
        "natural_product": "aflatoxin",
        "core_organisms": "Aspergillus flavus; Aspergillus parasiticus",
        "query": "aflatoxin biosynthesis cytochrome P450",
    },
    {
        "pathway_id": "trichothecene",
        "priority": "S",
        "biosynthetic_class": "terpenoid",
        "natural_product": "trichothecene",
        "core_organisms": "Fusarium graminearum; Fusarium sporotrichioides",
        "query": "trichothecene biosynthesis CYP TRI4",
    },
    {
        "pathway_id": "lovastatin",
        "priority": "S",
        "biosynthetic_class": "polyketide",
        "natural_product": "lovastatin",
        "core_organisms": "Aspergillus terreus",
        "query": "lovastatin biosynthesis P450 Aspergillus",
    },
    {
        "pathway_id": "macrolide",
        "priority": "S",
        "biosynthetic_class": "macrolide",
        "natural_product": "erythromycin / filipin / rapamycin-type",
        "core_organisms": "Streptomyces; Saccharopolyspora; Sorangium",
        "query": "macrolide biosynthesis cytochrome P450 eryF OR filC OR epoK",
    },
    {
        "pathway_id": "ergot",
        "priority": "A",
        "biosynthetic_class": "alkaloid",
        "natural_product": "ergot alkaloids",
        "core_organisms": "Claviceps purpurea",
        "query": "ergot alkaloid biosynthesis P450 cloA",
    },
    {
        "pathway_id": "meroterpenoid",
        "priority": "A",
        "biosynthetic_class": "meroterpenoid",
        "natural_product": "fungal meroterpenoids",
        "core_organisms": "Aspergillus nidulans; Penicillium",
        "query": "meroterpenoid biosynthesis cytochrome P450",
    },
]

CORE_SPECIES = {
    "plant": (
        "Artemisia annua",
        "Salvia miltiorrhiza",
        "Catharanthus roseus",
        "Papaver somniferum",
        "Taxus",
        "Nicotiana tabacum",
        "Glycine max",
        "Scutellaria baicalensis",
        "Arabidopsis thaliana",
        "Oryza sativa",
        "Vitis vinifera",
        "Coptis japonica",
        "Mentha",
    ),
    "fungi": (
        "Aspergillus nidulans",
        "Aspergillus terreus",
        "Aspergillus flavus",
        "Penicillium chrysogenum",
        "Penicillium expansum",
        "Fusarium graminearum",
        "Fusarium sporotrichioides",
        "Claviceps purpurea",
        "Trichoderma",
        "Sorangium cellulosum",
    ),
    "bacteria": (
        "Streptomyces coelicolor",
        "Streptomyces avermitilis",
        "Streptomyces venezuelae",
        "Streptomyces hygroscopicus",
        "Streptomyces filipinensis",
        "Saccharopolyspora erythraea",
        "Nocardia",
        "Rhodococcus",
        "Bacillus megaterium",
    ),
}

_FUNGI_GENUS = re.compile(
    r"\b(Aspergillus|Penicillium|Fusarium|Claviceps|Trichoderma|Saccharomyces|"
    r"Pichia|Komagataella|Sorangium|Gibberella|Emericella)\b",
    re.I,
)
_BACTERIA_GENUS = re.compile(
    r"\b(Streptomyces|Saccharopolyspora|Nocardia|Rhodococcus|Bacillus|Priestia|"
    r"Mycobacterium|Actinoplanes|Micromonospora)\b",
    re.I,
)

_PROPOSED = re.compile(
    r"\b(propos(?:ed|e)|putative|might|may be involved|suggested to|"
    r"predicted to participate|thought to|possibly involved|inferred from homology|"
    r"pathway context|not explicitly)\b",
    re.I,
)

# Map pathway_family from the current merge table onto biosynthetic_class.
_FAMILY_TO_CLASS = {
    "terpenoids": "terpenoid",
    "triterpene_saponins": "terpenoid",
    "diterpene_taxane": "terpenoid",
    "diterpene_resin": "terpenoid",
    "strigolactones": "terpenoid",
    "alkaloids": "alkaloid",
    "glucosinolates": "other_np",
    "phenylpropanoids": "phenylpropanoid_flavonoid",
    "isoflavonoids": "phenylpropanoid_flavonoid",
    "microbial_np_bgc": "polyketide",
    "bm3_benchmark": "not_np",
    "carotenoid_np": "terpenoid",
}

_PATHWAY_KEYWORDS: list[tuple[str, tuple[str, ...]]] = [
    ("artemisinin", ("artemisin", "amorpha-4,11-diene", "artemisinic", "cyp71av1")),
    ("taxol", ("paclitaxel", "taxol", "taxadiene", "taxoid", "cyp725")),
    ("tanshinone", ("tanshin", "miltiradiene", "ferruginol")),
    ("mia_vinblastine", (
        "vinblastine",
        "vindoline",
        "catharanthine",
        "strictosidine",
        "tabersonine",
        "secologanin",
        "loganin",
        "geraniol 10",
        "geraniol-10",
        "cyp76b6",
        "cyp71d12",
        "cyp71d351",
        "cyp72a224",
    )),
    ("bia_morphine", ("morphine", "reticuline", "salutaridine", "stylopine", "canadine", "berberine", "scoulerine", "cheilanthifoline")),
    ("aflatoxin", ("aflatoxin", "sterigmatocystin", "versicolorin", "orda", "avna")),
    ("trichothecene", ("trichothecene", "deoxynivalenol", "nivalenol", "t-2 toxin", "tri4", "tri1", "tri11")),
    ("lovastatin", ("lovastatin", "compactin", "monacolin", "lova")),
    ("meroterpenoid", ("meroterpen", "andrastin", "terretonin", "mycophenolic", "pyripyropene", "oxalicine", "decaturin")),
    ("macrolide", ("erythromycin", "filipin", "epothilone", "rapamycin", "avermectin", "eryf", "filc", "epok", "pikromycin", "methymycin", "narbomycin", "rosamicin", "largimycin", "pikc")),
    ("ergot", ("ergot", "lyserg", "agroclavine", "cloa")),
    ("meroterpenoid", ("meroterpen", "andrastin", "terretonin", "mycophenolic")),
]


def kingdom_for(organism: str) -> str:
    s = organism or ""
    if _BACTERIA_GENUS.search(s):
        return "bacteria"
    if _FUNGI_GENUS.search(s):
        return "fungi"
    if s.strip():
        return "plant"
    return "unknown"


def in_core_species_pool(organism: str) -> bool:
    s = (organism or "").lower()
    if not s:
        return False
    for names in CORE_SPECIES.values():
        for n in names:
            if n.lower() in s or s in n.lower():
                return True
    return False


def biosynthetic_class_from_family(pathway_family: str) -> str:
    return _FAMILY_TO_CLASS.get((pathway_family or "").strip(), "other_np")


def match_named_pathway(*texts: str) -> str:
    blob = " ".join(t or "" for t in texts).lower()
    if not blob.strip():
        return ""
    for pid, keys in _PATHWAY_KEYWORDS:
        if any(k in blob for k in keys):
            return pid
    return ""


_BGC_HINT = re.compile(
    r"\b(bgc|gene cluster|biosynthetic gene cluster|mibig|heterologous.{0,40}cluster)\b",
    re.I,
)
_KO_HINT = re.compile(
    r"\b(knock[- ]?out|disruption|deletion mutant|insertional mutant|accumulation of)\b",
    re.I,
)
_COEXPR_HINT = re.compile(
    r"\b(co-?express|transcriptom|proposed to|putative(?:ly)? involved|might be involved|"
    r"suggested to participate|inferred from)\b",
    re.I,
)
_HORMONE_CYP = re.compile(
    r"^CYP(?:51A|85A|90[A-D]|707A|724A|734A|749A|714A|722C|711A)\d*",
    re.I,
)
_PRIMARY_CYP = re.compile(
    r"^CYP(?:51|86[AB]|94[ABC]|703A|704B|710A|97[ABC])\d*",
    re.I,
)
_XENO_CYP = re.compile(
    r"^CYP(?:1A|1B|2A|2B|2C|2D|2E|2F|2J|2R|2S|2U|2W|3A|4A|4B|4F|4V|4X|4Z|"
    r"11A|11B|17A|19A|21A|24A|27A|27B|46A)\d",
    re.I,
)
_NP_HINT = re.compile(
    r"\b(natural product|biosynthetic gene cluster|gene cluster|bgc|mibig|"
    r"alkaloid|terpenoid|terpene|polyketide|macrolide|mycotoxin|saponin|"
    r"flavonoid|isoflavon|meroterpen|nrps|pks|paclitaxel|taxol|taxane|"
    r"aflatoxin|vinblastine|vindoline|tanshinone|artemisin|stambomycin|"
    r"natamycin|erythromycin|lovastatin|trichothecene|emestrin)\b",
    re.I,
)
_NOT_NP_HINT = re.compile(
    r"\b(pharmacokinet|drug metabol|xenobiotic|human liver|homo sapiens|"
    r"brassinosteroid|abscisic acid|gibberellin|strigolactone|"
    r"fatty acid hydroxylase|cutin|suberin)\b",
    re.I,
)


def is_natural_product_event(
    *,
    enzyme: str = "",
    pathway: str = "",
    biosynthetic_class: str = "",
    title: str = "",
    claim: str = "",
    organism: str = "",
    pathway_family: str = "",
) -> bool:
    """Hard fence: NP biosynthesis only. Incomplete E–S–P is allowed; pharmacology is not."""
    if _XENO_CYP.match(enzyme or ""):
        return False
    if _PRIMARY_CYP.match(enzyme or "") and not _NP_HINT.search(
        f"{pathway} {title} {claim}"
    ):
        return False
    if _HORMONE_CYP.match(enzyme or "") and not _NP_HINT.search(
        f"{pathway} {title} {claim}"
    ):
        return False
    bclass = (biosynthetic_class or "").strip().lower()
    if bclass in {"not_np", "primary", "hormone"}:
        return False
    blob = f"{pathway} {biosynthetic_class} {title} {claim} {organism} {pathway_family}"
    if _NOT_NP_HINT.search(blob) and not _NP_HINT.search(blob):
        return False
    if (pathway or "").strip() and _NP_HINT.search(pathway):
        return True
    if pathway_family in {
        "terpenoids",
        "alkaloids",
        "phenylpropanoids",
        "isoflavonoids",
        "glucosinolates",
        "diterpene_taxane",
        "diterpene_resin",
        "triterpene_saponins",
        "microbial_np_bgc",
        "carotenoid_np",
    }:
        return True
    if bclass in {
        "terpenoid",
        "alkaloid",
        "polyketide",
        "macrolide",
        "meroterpenoid",
        "mycotoxin",
        "peptide_nrp",
        "phenylpropanoid_flavonoid",
        "glycoside",
        "other_np",
        "steroid_np",
    }:
        if bclass == "other_np":
            return bool((pathway or "").strip() or _NP_HINT.search(blob))
        return True
    return bool(_NP_HINT.search(blob))


def metabolism_category(
    enzyme: str = "",
    *,
    pathway_family: str = "",
    title: str = "",
    claim: str = "",
    organism: str = "",
) -> str:
    """Partition label only. NP-only keep/drop is is_natural_product_event."""
    enz = (enzyme or "").strip()
    blob = f"{pathway_family} {title} {claim} {organism}".lower()
    if _XENO_CYP.match(enz) or any(
        x in blob for x in ("homo sapiens", "human liver", "xenobiotic", "drug metabol")
    ):
        return "Xenobiotic/Detox"
    if _HORMONE_CYP.match(enz) or any(
        x in blob
        for x in ("brassinosteroid", "abscisic acid", "gibberellin", "strigolactone")
    ):
        return "Hormone Regulation"
    if pathway_family == "bm3_benchmark":
        return "Xenobiotic/Detox"
    if pathway_family in {"strigolactones", "sterol_hormones"}:
        return "Hormone Regulation"
    if pathway_family in {
        "terpenoids",
        "alkaloids",
        "phenylpropanoids",
        "isoflavonoids",
        "glucosinolates",
        "diterpene_taxane",
        "diterpene_resin",
        "triterpene_saponins",
        "microbial_np_bgc",
        "carotenoid_np",
    } or any(
        x in blob
        for x in (
            "biosynthesis",
            "natural product",
            "alkaloid",
            "terpenoid",
            "polyketide",
            "taxol",
            "aflatoxin",
        )
    ):
        return "Natural Product Biosynthesis"
    if _PRIMARY_CYP.match(enz) or any(
        x in blob for x in ("fatty acid", "sterol 14", "cutin", "suberin")
    ):
        return "Primary Metabolism"
    return "Unknown"


def evidence_level(
    *,
    evidence_type: str,
    substrate: str,
    product: str,
    polarity: str,
    notes: str,
    claim: str,
    evidence_tier: str = "",
) -> str:
    """L1 Gold / L2 Silver / L3 BGC bronze / L4 co-expression inferred."""
    if (polarity or "").lower() == "negative":
        return "quarantine"
    sub, prod = (substrate or "").strip(), (product or "").strip()
    blob = f"{notes} {claim} {evidence_tier}"
    tier = (evidence_tier or "").strip().lower()
    if any(x in tier for x in ("l4", "co-expression", "coexpression")) or (
        "inferred" in tier and "pathway" not in tier and "l2" not in tier
    ):
        return "L4_inferred"
    if any(x in tier for x in ("l3", "bronze", "bgc")):
        return "L3_bgc"
    proposed = bool(_PROPOSED.search(blob) or _COEXPR_HINT.search(blob))
    ev = (evidence_type or "").strip()
    if not sub or not prod:
        if _COEXPR_HINT.search(blob) and not _KO_HINT.search(blob):
            return "L4_inferred"
        if _KO_HINT.search(blob):
            return "L2_pathway"
        return "L3_bgc"
    # Complete E–S–P: never quarantine-grade. Co-expression does not override a catalytic assay.
    if ev == "In vitro" and not proposed:
        return "L1_direct"
    if ev == "In vivo" and not proposed:
        return "L1_direct"
    if ev in {"In vitro", "In vivo"} and proposed:
        return "L2_pathway"
    if "co-express" in blob.lower() or "transcriptom" in blob.lower():
        return "L4_inferred"
    if ev == "Pathway_inference":
        return "L3_bgc" if _BGC_HINT.search(blob) else "L2_pathway"
    if proposed:
        return "L2_pathway"
    return "L1_direct"
