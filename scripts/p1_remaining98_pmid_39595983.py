"""Decisions for P1 remaining-98, PMID 39595983 (CYP68J5_fg, Fusarium graminearum).

Evidence read from the local PDF: p.1 title, Abstract and IMPORTANCE, p.2 Introduction
on steroid hydroxylation and the Colletotrichum lini and Fusarium culmorum precedent, p.3
Results on the progesterone induction in F. graminearum with Fig. 2, the transcriptome
analysis and the cloning of the CYP candidates, p.4 Results with the yeast heterologous
expression and the HPLC biotransformation profile, p.5 Results with the semiprep HPLC
purification and NMR detection of the three main hydroxylated products, the naming as
CYP68J5_fg, the 12b and 15a selectivity ratio in Figs. 4 and 5 and the dihydroxylated
products, p.6 Results on the substrate scope, p.7-9 Discussion and Materials and Methods,
p.10-13 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "39595983"

EXCERPT = (
    "At this point, it is worth mentioning that CYP68J5_fg catalyzes both steroid\n12b- and 15a-hydroxylation reactions in a molar ratio of approximately 2:3 when pro-\n"
    "gesterone is used as the substrate (Fig. 4; Fig. 5)."
)
EXCERPT_FIG2 = (
    "FIG 2 HPLC analysis of biocatalytic hydroxylation of progesterone by F. graminearum. Peak 1 represents 15a-hydroxyprogesterone.\n"
    "Peak 2 represents 12b-hydroxyprogesterone. Peak 3 represents progesterone."
)
EXCERPT_PURIFY = (
    "Subsequently, the three main hydroxylated prod-\nucts from the P450cg3 catalyzed reactions were collected and puriﬁed using semiprep\nHPLC and were lyophilized for NMR detection."
)
EXCERPT_ABSTRACT = (
    "The biotransformation of progesterone by whole-cells of S. cerevisiae expressing CYP68J5_fg\nrevealed that the CYP68J5_fg possessed steroidal 12b- and 15a-hydroxylase activities."
)

DECISIONS = {
    # progesterone -> 15a-hydroxyprogesterone
    "PCYP_EVT_d0bac55db8c1957b": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is realised experimentally in this paper. Fungal P450 candidates were "
            "cloned from a de novo transcriptome of Fusarium graminearum exposed to progesterone "
            "and expressed in Saccharomyces cerevisiae, and the recombinant strain INVSc1 "
            "expressing only the P450, the gene designated cyp68j5_fg and named CYP68J5_fg by the "
            "Cytochrome P450 Nomenclature Committee, showed steroid hydroxylation activity on its "
            "own, which the authors attribute to the endogenous oxidoreductases of the wild-type "
            "yeast providing the electron transfer. Progesterone is the substrate and the "
            "15alpha-hydroxyprogesterone product is established by HPLC, where the Figure 2 "
            "caption assigns peak 1 to 15a-hydroxyprogesterone, peak 2 to 12b-hydroxyprogesterone "
            "and peak 3 to the remaining progesterone. The three main hydroxylated products were "
            "then collected by semipreparative HPLC and lyophilised for NMR detection, so the "
            "product identity is not a mass-spectral guess. The selectivity is quantified, the "
            "12beta and 15alpha hydroxylation occurring in a molar ratio of approximately 2:3 with "
            "progesterone as substrate in Figs. 4 and 5, and dihydroxylated products accounting "
            "for 21 percent of the final products were also observed and attributed to overoxidation "
            "at the high expression level in yeast."
        ),
        "locator": (
            "PDF p. 1 title, Abstract and IMPORTANCE; p. 2 Introduction, the steroid "
            "hydroxylation background and the precedent of Colletotrichum lini and Fusarium "
            "culmorum that also form the 15alpha product; p. 3 Results, the progesterone induction "
            "of F. graminearum with the cycloheximide control in Fig. 2A and 2B and the "
            "transcriptome analysis with the P450 volcano plot in Fig. 3; p. 4 Results, the yeast "
            "heterologous expression and the HPLC comparison against the empty-vector strain; p. 5 "
            "Results, the semipreparative HPLC purification and NMR detection of the three main "
            "hydroxylated products, the naming as CYP68J5_fg in Table 2, the 12b and 15a ratio in "
            "Figs. 4 and 5 and the 21 percent dihydroxylated products; p. 6 Results on the "
            "substrate scope; p. 7-9 Discussion and Materials and Methods; p. 10-13 References"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP68J5_fg with progesterone as "
            "substrate and 15alpha-hydroxyprogesterone as product. Eligible for G6 review. Record "
            "that the organism is the fungus Fusarium graminearum rather than a plant, that the "
            "enzyme is bifunctional and also performs the 12beta-hydroxylation of the same "
            "substrate to 12beta-hydroxyprogesterone, which should be registered as a separate "
            "event with its own selectivity ratio, and that dihydroxylated products form 21 percent "
            "of the final products. Note that the stereochemistry is reported as 15alpha and 12beta "
            "by the authors and should be carried into the structure fields."
        ),
        "limitation": (
            "The reaction is measured in whole-cell yeast and filamentous fungal systems rather "
            "than with a purified enzyme, so no kinetic parameters are available and the substrate "
            "is exposed to the cell for the reaction period. The product assignment rests on "
            "semipreparative HPLC isolation followed by NMR, and the paper attributes the "
            "dihydroxylated by-products to overoxidation rather than to a separate enzyme, so the "
            "number of distinct P450 activities involved in the system is not fully resolved."
        ),
        "excerpt": EXCERPT,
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
