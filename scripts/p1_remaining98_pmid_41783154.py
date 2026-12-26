"""Decisions for P1 remaining-98, PMID 41783154 (CYP87A / DlCYP87A, Digitalis spp.).

Evidence read from the local PDF: p.1 title and Abstract, p.2 Materials and
methods 2.1 Chemicals (cholesterol, campesterol and pregnenolone standards), p.4
Results 'Introducing plant- and animal-derived P450scc for complete biosynthesis
of Prn' with Fig. 1a-f and the D7-8 cholesterol-pathway host strain, p.5 Results
3.1 and 3.2 with the HPLC verification and the CAVER tunnel analysis and the
I206A variant, p.6-8 Results on further engineering and the transcriptome-guided
organelle optimization, p.9 Discussion, p.10-11 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41783154"

EXCERPT_HPLC = (
    "Also, high- \nperformance liquid chromatography (HPLC) analysis verified the accu\xad\nmulation of Prn along with expected sterol substrates and intermediates \n(Fig. 1f)."
)
EXCERPT_SCREEN = (
    "These strains  achieved de novo biosynthesis of 438.28 mg/L cholesterol and 425 mg/L campesterol, respectively, at the shake-flask level."
)
EXCERPT_ABSTRACT = (
    "Through the integration of \ncomputational structural biology and enzyme channel engineering, this study successfully elucidated the key intermediates in the "
    "stepwise hydroxylation-cleavage catalytic process of Digitalis purpurea-derived DlCYP87A \nenzyme."
)
EXCERPT_METHODS = (
    "2.1. Chemicals\nStandards of pregnenolone, cholesterol, and campesterol were pur-\nchased from Macklin Reagent (Shanghai, China)."
)

DECISIONS = {
    # cholesterol -> pregnenolone
    "PCYP_EVT_fe30f4c9ffd06f0d": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is realised experimentally in this paper. Engineered Saccharomyces "
            "cerevisiae strains were first built to de novo produce cholesterol and "
            "campesterol as the sterol feed, and the plant cytochrome P450scc candidates, "
            "including the Digitalis CYP87A enzymes, were screened in that host with the "
            "cholesterol-pathway strain D7-8 and the campesterol-pathway strain CA-26, "
            "Fig. 1c and Fig. 1d. HPLC analysis then verified the accumulation of pregnenolone "
            "together with the expected sterol substrates and intermediates, Fig. 1f, so the "
            "conversion of the fed sterol into pregnenolone is demonstrated by a product peak "
            "in the same system that supplies the substrate. The paper goes on to engineer the "
            "CYP87A substrate channel by structure-guided design, with the I206A substitution "
            "raising pregnenolone production to 153.7 mg/L against the wild-type enzyme, "
            "which independently confirms that the activity is enzymatic. Enzyme member, "
            "substrate, product and direction are all closed within this paper."
        ),
        "locator": (
            "PDF p. 1 title and Abstract; p. 2 Materials and Methods 2.1 Chemicals, the "
            "pregnenolone, cholesterol and campesterol standards; p. 4 Results, the "
            "construction of the cholesterol and campesterol producing strains with Fig. 1a "
            "and the screening of animal- and plant-derived P450scc enzymes in the "
            "cholesterol pathway with host strain D7-8 and in the campesterol pathway with "
            "strain CA-26, Fig. 1c-f; p. 5 Results 3.1, the HPLC verification of pregnenolone "
            "accumulation and the comparative sterol-utilisation analysis, and 3.2 with the "
            "CAVER tunnel analysis and the I206A variant at 153.7 mg/L; p. 6-8 Results on "
            "further engineering and the transcriptome-guided organelle optimisation; p. 9 "
            "Discussion"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP87A with cholesterol as "
            "substrate and pregnenolone as product. Eligible for G6 review. Record that the "
            "transformation is the classical P450scc side-chain cleavage, a stepwise "
            "hydroxylation and cleavage of the C17 cholesterol side chain, and that the "
            "enzyme is a plant CYP87A of the Digitalis genus, with the paper itself referring "
            "to DlCYP87A from Digitalis purpurea in the Abstract and to Digitalis lanata in "
            "the Results, so the species assignment should be checked before publication. Note "
            "that the same paper reports the parallel campesterol to pregnenolone route, "
            "which should be registered as a separate event."
        ),
        "limitation": (
            "The reaction is measured as an engineered pathway step in yeast rather than as an "
            "isolated enzyme assay, so the substrate is generated in the cell and its "
            "concentration is not externally controlled, and no kinetic parameters are "
            "reported. The pregnenolone assignment rests on HPLC against commercial standards "
            "without isolation and NMR confirmation in this paper. The species attribution of "
            "DlCYP87A is inconsistent between the Abstract and the Results."
        ),
        "excerpt": EXCERPT_HPLC,
        "page": 5,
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
