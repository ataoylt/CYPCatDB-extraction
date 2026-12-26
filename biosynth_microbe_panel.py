"""Biosynthesis-oriented microbial CYP panel — not a pan-species genome dump.

Collect enzyme–substrate–product (or BGC-context P450 genes) only from
named producers used in heterologous expression and natural-product chemistry.
"""

from __future__ import annotations

import os
import re
from typing import Literal

OrganismRole = Literal["native_producer", "heterologous_host_background"]

# Genera (and a few species) we actually want. Anything else is out of scope.
PANEL_GENERA: dict[str, dict[str, str]] = {
    "streptomyces": {
        "priority_species": "S. coelicolor; S. avermitilis; S. filipinensis",
        "collect": "macrolide/polyketide tailoring (CYP105, CYP107); hydroxylation, epoxidation, dealkylation",
        "skip": "unclustered genome-wide CYP ORFs with no substrate",
    },
    "sorangium": {
        "priority_species": "Sorangium cellulosum",
        "collect": "late-stage oxidation of complex scaffolds (EpoK / epothilone homologs)",
        "skip": "non-BGC hypothetical CYPs",
    },
    "actinoplanes": {
        "priority_species": "Actinoplanes spp.",
        "collect": "aminoglycoside / macrolactam BGC P450s",
        "skip": "unannotated chromosomal CYPs",
    },
    "micromonospora": {
        "priority_species": "Micromonospora rosaria",
        "collect": "macrolide tailoring P450s (RosC / rosamicin)",
        "skip": "unclustered CYPome lists",
    },
    "emericella": {
        "priority_species": "Emericella quadrilineata (Aspergillus teleomorph)",
        "collect": "ETP/emestrin cluster P450s (EmeE/EmeR/EmeO)",
        "skip": "predicted CYPome catalogs",
    },
    "saccharopolyspora": {
        "priority_species": "Saccharopolyspora erythraea",
        "collect": "erythromycin pathway P450s (e.g. EryF/CYP107A1); demethylation and hydroxylation",
        "skip": "host housekeeping CYPs unrelated to the BGC",
    },
    "aspergillus": {
        "priority_species": "A. nidulans; A. flavus",
        "collect": "characterized toxin/statin/terpene BGC P450s",
        "skip": "predicted CYPome catalogs",
    },
    "penicillium": {
        "priority_species": "P. chrysogenum",
        "collect": "BGC P450s with named products (alkaloid/polyketide)",
        "skip": "anonymous CYP ORFs",
    },
    "trichoderma": {
        "priority_species": "Trichoderma arundinaceum",
        "collect": "trichothecene/peptaibol BGC P450s with assays",
        "skip": "unassigned CYPome lists",
    },
    "fusarium": {
        "priority_species": "Fusarium spp.",
        "collect": "gibberellin and mycotoxin scaffold oxidations",
        "skip": "unassigned CYP clan lists",
    },
    "saccharomyces": {
        "priority_species": "Saccharomyces cerevisiae",
        "collect": "endogenous sterol CYPs (CYP51/ERG11) as expression-chassis background",
        "skip": "plant CYPs only expressed in yeast (those stay on the plant table)",
    },
    "komagataella": {
        "priority_species": "Pichia pastoris / Komagataella phaffii",
        "collect": "endogenous CYP51-type background for chassis subtraction",
        "skip": "heterologous plant inserts",
    },
    "pichia": {
        "priority_species": "Pichia pastoris",
        "collect": "endogenous CYP51-type background for chassis subtraction",
        "skip": "heterologous plant inserts",
    },
    "bacillus": {
        "priority_species": "Priestia megaterium (Bacillus megaterium)",
        "collect": "CYP102A1 (P450 BM3) and documented mutants; fatty-acid / probe substrates",
        "skip": "other Bacillus CYPs without assay",
    },
    "priestia": {
        "priority_species": "Priestia megaterium",
        "collect": "CYP102A1 (P450 BM3) benchmark reactions",
        "skip": "unassayed paralogs",
    },
    "nocardia": {
        "priority_species": "Nocardia spp.",
        "collect": "characterized BGC P450s with literature PMIDs",
        "skip": "unclustered genome-wide CYP ORFs",
    },
    "mycobacterium": {
        "priority_species": "M. tuberculosis",
        "collect": "characterized lipid/sterol CYPs (~20 functional genes with assays)",
        "skip": "NCBI 'all CYP-like' dumps",
    },
}

PRIORITY_SPECIES = (
    "Streptomyces coelicolor",
    "Streptomyces avermitilis",
    "Streptomyces filipinensis",
    "Sorangium cellulosum",
    "Saccharopolyspora erythraea",
    "Aspergillus nidulans",
    "Aspergillus flavus",
    "Penicillium chrysogenum",
    "Saccharomyces cerevisiae",
    "Komagataella phaffii",
    "Priestia megaterium",
    "Bacillus megaterium",
    "Mycobacterium tuberculosis",
)

# Per-species payloads — what to keep downloading / extracting next.
COLLECT_FIELDS = (
    "source_organism",  # natural producer binomial, not the yeast/E. coli host
    "organism_role",  # native_producer | heterologous_host_background
    "gene",
    "enzyme",  # CYP number or BGC name (epoK, eryF, filC)
    "substrate",
    "产物/product",
    "reaction_type",
    "pathway_end_product",  # BGC compound if the P450 step is not fully mapped
    "compound_class",  # polyketide, macrolide, terpene, sterol, fatty_acid
    "bgc_id",  # MIBiG accession
    "genbank_id",
    "uniprot_accession",
    "pmid",
    "doi",
    "evidence_origin",  # literature | database
    "source_db",  # pdf | mibig | brenda
    "self_sufficient",  # BM3 fusion reductase flag
    "mutant_id",  # BM3 variants used as ML benchmarks
)

# Directed-evolution / characterization papers — not a CYPome dump.
BM3_SEED_PMIDS = (
    "2217895",   # Narhi & Fulco, fatty-acid hydroxylation (WT)
    "9188726",   # Li & Poulos, BM3 heme-domain structure
    "12355064",  # Glieder, Farinas, Arnold Nat Biotechnol 2002
    "14535746",  # Peters et al. JACS 2003 regio/enantioselective alkane
    "16731622",  # Meinhold et al. directed evolution
    "19284730",  # Reetz et al. combinatorial active-site saturation
    "21866962",  # Whitehouse, Bell, Wong BM3 review/engineering
)

_GENUS_RE = re.compile(
    r"\b(" + "|".join(re.escape(g) for g in sorted(PANEL_GENERA, key=len, reverse=True)) + r")\b",
    re.I,
)


def organism_scope() -> str:
    return (os.environ.get("P450_ORGANISM_SCOPE") or "plant").strip().lower()


def panel_genus(organism: str | None) -> str:
    s = (organism or "").strip()
    if not s:
        return ""
    m = _GENUS_RE.search(s)
    return m.group(1).lower() if m else ""


def is_biosynth_microbe_organism(organism: str | None) -> bool:
    return bool(panel_genus(organism))


def organism_role_for(organism: str | None) -> str:
    g = panel_genus(organism)
    if g in ("saccharomyces", "pichia", "komagataella"):
        return "heterologous_host_background"
    return "native_producer"


_ENZYME_TO_GENUS = (
    (re.compile(r"\b(fil[cd]|pte[cd])\b", re.I), "streptomyces"),
    (re.compile(r"\b(epok|cyp167a1|cyp265a1|cyp266a1)\b", re.I), "sorangium"),
    (re.compile(r"\b(eryf|cyp107a1|rap[kn])\b", re.I), "saccharopolyspora"),
    (re.compile(r"\b(cyp102a1|bm3|p450[\s-]?bm3)\b", re.I), "bacillus"),
    (re.compile(r"\b(erg11)\b", re.I), "saccharomyces"),
)

_TITLE_TO_GENUS = (
    (re.compile(r"filipin", re.I), "streptomyces"),
    (re.compile(r"epothilone", re.I), "sorangium"),
    (re.compile(r"erythromycin|6-deoxyerythronolide", re.I), "saccharopolyspora"),
    (re.compile(r"rapamycin", re.I), "saccharopolyspora"),
)


def salvage_panel_organism(organism: str | None, title: str = "", enzyme: str = "") -> str:
    """Prefer a binomial already in the organism field; else recover from title/enzyme."""
    s = (organism or "").strip()
    if is_biosynth_microbe_organism(s) and len(s.split()) >= 2 and s.lower() not in {
        "this is",
        "enzyme is",
        "the enzyme",
    }:
        return s
    blob = f"{organism or ''} {title} {enzyme}"
    m = re.search(
        r"\b((?:Streptomyces|Sorangium|Actinoplanes|Saccharopolyspora|Aspergillus|"
        r"Penicillium|Fusarium|Saccharomyces|Komagataella|Pichia|Bacillus|Priestia|"
        r"Mycobacterium)\s+[a-z]+)\b",
        blob,
        re.I,
    )
    if m:
        return m.group(1)[0].upper() + m.group(1)[1:]
    g = panel_genus(blob) or enzyme_panel_genus(enzyme) or title_panel_genus(title)
    defaults = {
        "streptomyces": "Streptomyces filipinensis",
        "sorangium": "Sorangium cellulosum",
        "saccharopolyspora": "Saccharopolyspora erythraea",
        "bacillus": "Bacillus megaterium",
        "priestia": "Priestia megaterium",
        "saccharomyces": "Saccharomyces cerevisiae",
        "aspergillus": "Aspergillus nidulans",
        "mycobacterium": "Mycobacterium tuberculosis",
    }
    return defaults.get(g, "")


def enzyme_panel_genus(enzyme: str | None) -> str:
    e = (enzyme or "").strip()
    for rx, genus in _ENZYME_TO_GENUS:
        if rx.search(e):
            return genus
    return ""


def title_panel_genus(title: str | None) -> str:
    t = title or ""
    for rx, genus in _TITLE_TO_GENUS:
        if rx.search(t):
            return genus
    return panel_genus(t)


def is_biosynth_microbe_extraction_row(
    organism: str | None,
    title: str = "",
    enzyme: str = "",
    extra: str = "",
) -> bool:
    if is_biosynth_microbe_organism(organism):
        junk = (organism or "").strip().lower()
        if junk not in {"this is", "enzyme is", "the enzyme"}:
            return True
        # garbage organism field: fall through to title/enzyme
    if enzyme_panel_genus(enzyme):
        return True
    if title_panel_genus(title):
        return True
    return is_biosynth_microbe_organism(f"{organism or ''} {title} {enzyme} {extra}")


def is_p450_gene_annotation(name: str, product: str) -> bool:
    blob = f"{name} {product}".lower()
    if "p450" in blob or "cytochrome p450" in blob:
        return True
    if re.search(r"\bcyp\d", blob):
        return True
    if re.search(r"\b(epok|eryf|pikc|rap[kn]|fil[cd]|pte[cd]|crts|bm3)\b", blob):
        return True
    return False
