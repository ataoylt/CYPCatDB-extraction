"""Decisions for P1 remaining-98, PMID 40545634 (CYP90G1-1 / OsCYP90G11, Ornithogalum saundersiae).

Evidence read from the local PDF: p.1 title and Summary on the two hydroxylation steps in
the conversion of cholesterol to OSW-1, p.1-3 Introduction on OSW-1 and the known P450
steps, p.3-5 Results with the stable-isotope labelling and the transcriptome mining of
OsCYP90B94, OsCYP90G11 and OsCPR2, p.5-9 Results with the yeast expression and the LC-MS
product identification for cholesterol, 22R-OHCHR, 16b,22R-diOHCHR and 16b-hydroxy-22-oxo-
cholesterol, p.9-10 Results on the substrate promiscuity and the comparison with
VcCYP90G1v3, DzCYP90G6 and PpCYP90G4 in Fig. 2F and Table S8, p.11-12 Discussion,
p.12-15 Materials and Methods, p.15-18 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40545634"

EXCERPT = (
    "VcCYP90G1v3 from Veratrum\ncalifornicum was a steroid C-22 hydroxylase, oxidizing an existing\nhydroxyl\ngroup\nat\nposition\n22\nof\n22R-OHCHR,\n22,26-\n"
    "dihydroxycholesterol\nand\n22-hydroxy-26-aminocholesterol,\nrespectively (Augustin et al., 2015)."
)
EXCERPT_CONTRAST = (
    "OsCYP90G11 shows different activities from these\nCYP90G proteins (Figure 2F)."
)
EXCERPT_SUMMARY = (
    "Next, two cytochrome P450s, OsCYP90B94 and OsCYP90G11,\nand their partner cytochrome P450 reductase OsCPR2 were mined by comparable transcriptome\n"
    "analysis and demonstrated to be involved in OSW-1 biosynthesis."
)

DECISIONS = {
    # 22-hydroxyl-26-aminocholesterol -> 22-keto-26-aminocholesterol
    "PCYP_EVT_f68e2b0c0075ebae": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The enzyme identifier does not exist in this paper and the recorded reaction is "
            "attributed to a different organism and a different enzyme. The cytochrome P450s "
            "characterised here are OsCYP90B94 and OsCYP90G11, which appear 84 times as "
            "OsCYP90G11, and the string CYP90G1-1 occurs zero times in the document. The "
            "oxidation of an existing C-22 hydroxyl group in 22-hydroxy-26-aminocholesterol is "
            "described in the paper only as the activity of VcCYP90G1v3, a steroid C-22 "
            "hydroxylase from Veratrum californicum, cited to Augustin et al. 2015, and the "
            "sentence is explicitly framed as a contrast, the authors writing that although "
            "OsCYP90G11 clusters more closely with the CYP90G family members VcCYP90G1v3, "
            "DzCYP90G6 and PpCYP90G4, it shows different activities from these CYP90G proteins. "
            "The experimentally established substrate profile of OsCYP90G11 in this paper is "
            "cholesterol to 16b,22S-dihydroxycholesterol, 22R-hydroxycholesterol to "
            "16b,22R-dihydroxycholesterol and 16b,22R-dihydroxycholesterol to "
            "16b-hydroxy-22-oxo-cholesterol, and the 26-amino substrate never appears as an "
            "assay substrate. The retained quote from the Summary is likewise about "
            "OsCYP90B94 and OsCYP90G11 in OSW-1 biosynthesis and says nothing about the "
            "recorded reaction."
        ),
        "locator": (
            "PDF p. 1 title and Summary, the mining of OsCYP90B94, OsCYP90G11 and OsCPR2 and the "
            "assignment of the cholesterol to 22R-hydroxycholesterol and then to "
            "16b-hydroxy-22-oxo-cholesterol steps; p. 1-3 Introduction on OSW-1 and the known "
            "P450 steps of the pathway; p. 3-5 Results with the stable-isotope labelling "
            "establishing cholesterol as the precursor and the comparable transcriptome mining "
            "in Fig. 2A; p. 5-9 Results with the yeast expression of the two P450s and the "
            "LC-MS identification of cholesterol, 22R-OHCHR, 16b,22R-diOHCHR and "
            "16b-hydroxy-22-oxo-cholesterol; p. 9-10 Results, the substrate promiscuity of the "
            "two enzymes with the 7b-OHCHR substrate in Table S8 and the comparison with "
            "VcCYP90G1v3, DzCYP90G6 and PpCYP90G4 in Fig. 2F, including the attribution of the "
            "22-hydroxy-26-aminocholesterol oxidation to VcCYP90G1v3 with the citation to "
            "Augustin et al. 2015; p. 11-12 Discussion; p. 12-15 Materials and Methods; p. 15-18 "
            "References"
        ),
        "action": (
            "Remove this event from the catalytic-reaction pool as a mis-attributed pairing: the "
            "enzyme name is not the enzyme of this paper, the reaction is credited by this paper "
            "to VcCYP90G1v3 from Veratrum californicum in a comparison, and the substrate never "
            "enters an assay here. The event should be relinked to the paper that actually "
            "carries the experiment, Augustin et al. 2015, or to the primary characterisation "
            "of the Veratrum CYP90G enzymes, with the enzyme identifier corrected to VcCYP90G1v3. "
            "The genuine reactions established here should be registered separately, OsCYP90B94 "
            "catalysing cholesterol to 22R-hydroxycholesterol and to 7b-hydroxycholesterol, and "
            "OsCYP90G11 catalysing the three reactions on cholesterol and its hydroxylated "
            "derivatives. Do not promote the present record under any evidence tier."
        ),
        "limitation": (
            "The paper contains no assay of the 26-aminocholesterol substrate and no enzyme of "
            "the recorded name, so although the paper does establish genuine catalytic evidence "
            "for its own two P450s, nothing in it supports the recorded pairing."
        ),
        "excerpt": EXCERPT,
        "page": 10,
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
