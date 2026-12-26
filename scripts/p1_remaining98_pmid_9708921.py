"""Decisions for P1 remaining-98, PMID 9708921 (CYP93B1 / F2H, G. echinata).

Evidence read from the local PDF: p.1 abstract and Introduction, p.2 Methods
(microsomal assays, radiochemical and non-labelled HPLC), p.2-3 Results
(TLC-autoradiography, Fig. 2-3), p.3-4 Results and Discussion (Fig. 4, substrate
specificity, stereoselectivity).
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "9708921"

EXCERPT_ABSTRACT = (
    "The microsome of insect cells expressing CYP Ge-5\n(CYP93B1), a cytochrome P450 cDNA "
    "of licorice (Glycyrrhiza echinata L.), catalyzed the formation of [14C]licodione and [14C]-\n"
    "2-hydroxynaringenin from (2S)-[14C]liquiritigenin and (2S)-\n[14C]naringenin, respectively."
)
EXCERPT_LICD = (
    "exhibiting that the preparation containing CYP Ge-5 protein\nconverted "
    "(2S)-[14C]liquiritigenin into [14C]licodione."
)
EXCERPT_ISO_OTHER = (
    "In leguminous cells, a P450 iso£avone synthase also\nacts on £avanone to produce an iso£avone "
    "via the dehydra-\nration of 2-hydroxyiso£avanone (Fig. 1) [15,16]."
)

DECISIONS = {
    # liquiritigenin -> 2-hydroxyisoflavanone
    "PCYP_EVT_2657336f3fd35c30": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The enzyme and the substrate are correct, but the product is not. This paper "
            "shows that heterologously expressed CYP93B1, the (2S)-flavanone 2-hydroxylase, "
            "converts (2S)-liquiritigenin into [14C]licodione, as shown by "
            "TLC-autoradiography of the microsomal reaction with NADPH against an "
            "uninfected-cell control lane, with the product identity confirmed by acid "
            "treatment to give 14C-labelled 7,4'-dihydroxyflavone (Fig. 2a-b). Licodione "
            "is the hemiacetal-opening product of the unstable 2-hydroxyliquiritigenin, so "
            "the enzymatic product of this enzyme is a 2-hydroxyflavanone, that is a "
            "flavanone with the aryl group still at C-2. The event names the product "
            "2-hydroxyisoflavanone, in which the aryl group has migrated to C-3. The paper "
            "explicitly attributes isoflavone formation, and hence the "
            "2-hydroxyisoflavanone intermediate, to a different P450, the isoflavone "
            "synthase, and describes CYP93B1 as the enzyme of flavone biosynthesis. The "
            "product attribution of this event is therefore materially wrong, even though "
            "the reaction is real and the paper is a good source for it."
        ),
        "locator": (
            "PDF p. 1 Abstract ('catalyzed the formation of [14C]licodione ... from "
            "(2S)-[14C]liquiritigenin'); p. 1 Introduction, Fig. 1 biosynthetic scheme and "
            "the statement that isoflavone synthase acts via 2-hydroxyisoflavanone; p. 2 "
            "Methods, 'Preparation of microsomes and enzyme assay'; p. 2-3 Results, Fig. 2a-b "
            "TLC-autoradiograms with uninfected Sf9 control and acid treatment to "
            "7,4'-dihydroxyflavone; p. 3 Results, Fig. 3 and the statement that "
            "2-hydroxynaringenin was found to be stable under neutral conditions"
        ),
        "action": (
            "Correct the product to licodione, that is the hemiacetal-opening product of "
            "2-hydroxyliquiritigenin, or to the 2-hydroxyflavanone itself, and keep the "
            "event under CYP93B1. Do not retain an isoflavanone product for this enzyme; "
            "the isoflavone branch belongs to a separate isoflavone synthase and needs its "
            "own source. The paper itself is a strong source for the corrected "
            "CYP93B1 liquiritigenin reaction and is eligible for G6 review on that basis."
        ),
        "limitation": (
            "The enzyme was assayed as heterologously expressed microsomal protein in "
            "baculovirus-infected Sf9 cells and in yeast spheroplasts, not as purified "
            "enzyme. Product identification for licodione rests on acid conversion to "
            "7,4'-dihydroxyflavone and on Rf comparison rather than on isolation and NMR "
            "of the intermediate, and the 2-hydroxynaringenin assignment is stated as "
            "likely since no authentic standard was available."
        ),
        "excerpt": EXCERPT_LICD,
        "page": 2,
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
