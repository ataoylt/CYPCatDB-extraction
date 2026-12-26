"""Decisions for P1 remaining-98, PMID 41799686 (CYP716A83 / CaCYP716A83, Centella asiatica).

Evidence read from the local PDF: p.1 Abstract and Introduction (CaCYP716A83 as
the C-28 oxidase producing ursolic acid, cited from references 16 and 17), p.2
Introduction and Fig. 1 legend, p.3 Methods 2.1 strains genes and standards,
p.3-4 Methods 2.5 extraction method for the product and 2.6 detection method for
the product (GC-MS conditions for alpha-amyrin and ursolic acid), p.5 Results
3.1-3.2 alpha-amyrin platform, p.6 Results 3.3 (Fig. 4A-F), p.7-8 Results
3.4-3.6, p.9 Discussion, p.10-11 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41799686"

EXCERPT_ENGINEERING = (
    "To achieve de novo biosynthesis of ursolic acid, the CaCYP716A83 \nfrom C. asiatica and the AtCPR1 from Arabidopsis thaliana were "
    "intro\xad\nduced into Strain A28, resulting in ursolic acid accumulation reaching \n111.95 mg/L (Fig. 4A)."
)
EXCERPT_METHOD = (
    "Ursolic acid GC–MS detection conditions: column DB-5ms, helium \nflow rate 1 mL min−1, injection temperature 300 ◦C, split ratio 1:30, \n"
    "injection volume 1 μL"
)
EXCERPT_INTRO = (
    "Previous studies have \nidentified a cytochrome P450 enzyme, CaCYP716A83, from C. asiatica, \nwhich catalyzes the oxidation at the C-28 "
    "position of the pentacyclic triterpenoid skeleton to produce ursolic acid [16,17]."
)

DECISIONS = {
    # alpha-amyrin -> ursolic acid
    "PCYP_EVT_48d5c3b588ccc30e": {
        "verdict": "VERIFIED",
        "basis": (
            "The conversion is realised experimentally in this paper, not merely cited. The "
            "engineered Saccharomyces cerevisiae strain A28 was engineered to produce "
            "alpha-amyrin as its terpenoid end product, and the introduction into this strain "
            "of CaCYP716A83 from Centella asiatica together with the Arabidopsis thaliana "
            "cytochrome P450 reductase AtCPR1 gave de novo biosynthesis of ursolic acid, with "
            "the accumulation reaching 111.95 mg/L in Fig. 4A. The absence of ursolic acid in "
            "the parental alpha-amyrin-producing strain, the specific attribution of the "
            "product to the P450 plus reductase pair, and the step-wise titer increases from "
            "heme engineering (140.45 mg/L, strain UA9) to the CaCYP716A83-GSG1-AtCPR1 fusion "
            "strain (212.2 mg/L, strain UA15) establish the direction of the reaction. Both "
            "alpha-amyrin and ursolic acid were quantified by GC-MS under the conditions given "
            "in the Methods, with the ursolic acid TMS derivative assayed on a DB-5ms column. "
            "Enzyme member, substrate, product and direction are closed within this paper."
        ),
        "locator": (
            "PDF p. 3 Methods 2.1 strains, genes and standards, p. 3-4 Methods 2.5 'Extraction "
            "method for the product' and 2.6 'Detection method for the product' with the GC-MS "
            "conditions for alpha-amyrin and for ursolic acid; p. 5 Results 3.1-3.2, construction "
            "of the alpha-amyrin platform strain A28; p. 6 Results 3.3 'Optimizing catalytic "
            "efficiency of key P450 to promote ursolic acid synthesis', Fig. 4A-F; p. 7-8 "
            "Results 3.4-3.6; p. 9 Discussion"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP716A83 with alpha-amyrin as "
            "substrate and ursolic acid as product. Eligible for G6 review. Record the "
            "C-28 oxidation position and the enzyme naming CaCYP716A83 for the Centella "
            "asiatica orthologue. Note that this paper is a strain-engineering study in which "
            "the reaction is realised as a pathway step in yeast rather than as an isolated "
            "enzyme assay."
        ),
        "limitation": (
            "The alpha-amyrin substrate is generated in the same cell rather than supplied as "
            "an authentic standard, so the substrate concentration and its stereochemical "
            "purity are not externally controlled. The ursolic acid assignment rests on GC-MS "
            "of the trimethylsilyl derivative without isolation and NMR confirmation, and no "
            "kinetic parameters are reported."
        ),
        "excerpt": EXCERPT_ENGINEERING,
        "page": 6,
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
