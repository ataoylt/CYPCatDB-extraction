"""Decisions for P1 remaining-98, PMID 36818833 (MsCYP72056 / 3eCIS, M. speciosa).

Evidence read from the local PDF: p.4 Results 3.1 (in vivo and in vitro assays,
controls, kinetics, Fig. 2A-D), p.5 Results 3.2 (NMR and CD structural
elucidation of products 1 and 2).
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "36818833"

EXCERPT_INVIVO = (
    "Only yeast cultures harbouring the construct pESC-Leu2d::CPR/\nMsCYP72056 showed the "
    "consumption of hirsuteine"
)
EXCERPT_INVITRO = (
    "In vitro assays\nwith microsomal protein of yeast expressing pESC-leu2d::CPR/\nMsCYP72056 "
    "also showed that in the presence of NADPH, hirsuteine\nwas consumed, resulting in the "
    "formation of products 1 and 2"
)
EXCERPT_ISOCORYNOXEINE = (
    "we concluded that 1 was\nisocorynoxeine (3S, 7S) (Figure 2A)"
)
EXCERPT_EPI_CORYNOXEINE = (
    "Therefore,\nproduct 2 (3R, 7R) was 3-epi-corynoxeine (Figure 2A)"
)

DECISIONS = {
    # hirsuteine -> isocorynoxeine (product 1)
    "PCYP_EVT_4962e0197e0e4f89": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed by a single coherent experiment set. MsCYP72056 from "
            "M. speciosa was expressed in yeast with a CPR; feeding hirsuteine gave its "
            "consumption and two new LC-MS/MS products at m/z 383.5, 16 amu above the "
            "substrate, and no product formed with the empty vector or with the other five "
            "CYP candidates (Supplementary Fig. 5A). In vitro, microsomal protein "
            "consumed hirsuteine in the presence of NADPH to give products 1 and 2 "
            "(Fig. 2A), with KM = 68.33 uM and a pH-dependent product profile in which "
            "isocorynoxeine rises from 5% to 50% between pH 5 and 6 (Fig. 2D). Product 1 "
            "was then purified at about 0.2 mg scale and identified by 1D and 2D NMR "
            "together with CD: it is isocorynoxeine (3S, 7S), confirmed against the "
            "authentic isocorynoxeine standard in both NMR and Cotton-effect comparison "
            "(Fig. 2C). Enzyme member, construct, substrate, product, direction and "
            "stereochemistry are all established within this paper."
        ),
        "locator": (
            "PDF p. 4 Results 3.1, 'Discovery of the first plant spirooxindole synthase', "
            "Fig. 2A and 2B; p. 5 Results 3.1 (pH dependence of isocorynoxeine, Fig. 2D) "
            "and Results 3.2, 'Structural elucidation of spirooxindole enzymatic products', "
            "NMR and CD assignment of product 1, Fig. 2C; p. 4 Methods, semi-preparative "
            "HPLC and NMR/CD instruments"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for MsCYP72056 with hirsuteine "
            "as substrate and isocorynoxeine as product, including the established (3S, "
            "7S) configuration. Eligible for G6 review. Note that the enzyme is named "
            "3eCIS in this paper."
        ),
        "limitation": (
            "Supplementary Figures 5-13 and Supplementary Tables 1-2 are cited but not "
            "present in the local PDF; the NMR and CD data underpinning the stereochemical "
            "assignment therefore cannot be re-read from the local file. The enzyme was "
            "assayed in yeast-expressed microsomes rather than as purified protein."
        ),
        "excerpt": EXCERPT_ISOCORYNOXEINE,
        "page": 5,
    },
    # hirsuteine -> 3-epi-corynoxeine (product 2)
    "PCYP_EVT_4f344e64b929388e": {
        "verdict": "VERIFIED",
        "basis": (
            "The second product of the same reaction was likewise identified "
            "experimentally. In the MsCYP72056 in vitro assay, product 2 was formed from "
            "hirsuteine (Fig. 2A). About 0.2 mg of each product was purified and "
            "characterised by 1D NMR, 2D NMR (HSQC, HMBC, COSY, NOESY) and CD. Although "
            "the 1D data resembled corynoxeine, the key normal-type NOE signals of "
            "corynoxeine were absent while pseudo-type signals (H-3/H-9, H-9/H-6, H-5/H-3, "
            "H-18/H-20) were present, and the positive Cotton effect at 250 nm indicated a "
            "3R configuration, opposite to the corynoxeine standard. The authors concluded "
            "that product 2 is 3-epi-corynoxeine (3R, 7R, 20R). The enzyme, substrate, "
            "product and stereochemistry are therefore established within this paper."
        ),
        "locator": (
            "PDF p. 4 Results 3.1 (in vitro formation of products 1 and 2, Fig. 2A); "
            "p. 5 Results 3.2, 'Structural elucidation of spirooxindole enzymatic "
            "products', NOESY and CD assignment of product 2, Fig. 2C; p. 4 Methods, "
            "semi-preparative HPLC and NMR/CD instruments"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for MsCYP72056 with hirsuteine "
            "as substrate and 3-epi-corynoxeine as product, including the established "
            "(3R, 7R, 20R) configuration. Eligible for G6 review as a distinct product of "
            "the same reaction from the isocorynoxeine row."
        ),
        "limitation": (
            "Supplementary Figures 5-13 and Supplementary Tables 1-2 are cited but not in "
            "the local PDF, so the underlying NMR and CD data cannot be re-read locally. "
            "The enzyme was assayed in yeast-expressed microsomes."
        ),
        "excerpt": EXCERPT_EPI_CORYNOXEINE,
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
