"""Decisions for P1 remaining-98, PMID 39589357 (CYP09, Chlamydomonas reinhardtii).

Evidence read from the local PDF: p.1 title and Abstract, p.3-4 Results on the
plastid-targeted sesquiterpenoid synthase and CYP co-expression, Fig. 2A-C and
the enumerated conversion list, p.5-6 Results and Discussion, p.7-12 Methods
and Supplementary information references.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "39589357"

EXCERPT_CONVERSION = (
    "(3) Santalene to bergamotol and santalol by CYP09\n(UniProt: VR5EU4) at 55\x0613% efficiency."
)
EXCERPT_STRAINS = (
    "For example, strains expressing santalene synthase (B06) with CYP06 to CYP09 showed new peaks consistent with "
    "santalol and bergamotol"
)
EXCERPT_METHOD = (
    "Transformants confirmed to express both\nsesquiterpenoid synthase-FPPS fusion and heterologous CYPs\nwere cultivated with solvent overlays, and the products were\n"
    "analyzed by GC-MS/FID."
)

DECISIONS = {
    # santalene -> bergamotol
    "PCYP_EVT_3825b73cf542a4b3": {
        "verdict": "VERIFIED",
        "basis": (
            "The conversion is demonstrated experimentally in this paper. A santalene "
            "synthase fused to farnesyl pyrophosphate synthase was expressed and targeted to "
            "the Chlamydomonas reinhardtii plastid, together with CYP09 modified for soluble "
            "stromal localisation, and transformants confirmed to express both were cultivated "
            "with solvent overlays and analysed by GC-MS/FID. The strain expressing "
            "santalene synthase B06 with CYP09 produced new chromatographic peaks consistent "
            "with santalol and bergamotol, and the paper enumerates the conversion explicitly as "
            "'Santalene to bergamotol and santalol by CYP09 (UniProt: VR5EU4) at 55 plus or minus "
            "3 per cent efficiency'. The enzyme member, the substrate, the product and the "
            "direction of the reaction are all closed within this paper, and no cytochrome P450 "
            "reductase was co-expressed, so the plastid photosynthetic redox potential drove the "
            "CYP reaction."
        ),
        "locator": (
            "PDF p. 1 title and Abstract (plastid-targeted sesquiterpenoid synthases and CYPs, "
            "hydroxylation, epoxidation and oxidation reactions without reductase partners); "
            "p. 3-4 Results, co-expression of sesquiterpenoid synthase-FPPS fusions with "
            "plastid-targeted CYPs and GC-MS/FID analysis of the products, Fig. 2A-C; p. 4 "
            "Results, the enumerated conversion list, item (3) 'Santalene to bergamotol and "
            "santalol by CYP09 (UniProt: VR5EU4) at 55 plus or minus 3 per cent efficiency'; "
            "p. 5-6 Results and Discussion; p. 7-12 Methods and Supplementary information"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP09 with santalene as "
            "substrate and bergamotol as product. Eligible for G6 review. Record that the "
            "enzyme is the algal CYP09 of Chlamydomonas reinhardtii, UniProt VR5EU4, and that "
            "the same reaction also yields santalol, so the enzyme is not product-exclusive. "
            "Note that the paper's subject is a synthetic chassis and the enzyme is a native "
            "algal P450 heterologously relocated to the plastid, which is legitimate catalytic "
            "evidence but should not be presented as plant pathway biochemistry."
        ),
        "limitation": (
            "The products were assigned by GC-MS retention-time shifts and mass-spectral "
            "comparison against NIST library entries, and the paper states explicitly that "
            "some newly formed compounds had low-probability library matches, so the product "
            "assignment is library-based rather than confirmed against authentic standards or "
            "by isolation and NMR. The system is an engineered algal plastid rather than a "
            "natural producing organism."
        ),
        "excerpt": EXCERPT_CONVERSION,
        "page": 4,
    },
}


def main():
    rows = R.group_by_pmid(R.load_remaining())[PMID]
    R.build_input(PMID, rows)
    decisions = [DECISIONS[row["event_id"]] for row in rows]
    dest = R.write_paper(PMID, rows, decisions)
    print("wrote", dest)
    R.summarize()


if __name__ == "__main__":
    main()
