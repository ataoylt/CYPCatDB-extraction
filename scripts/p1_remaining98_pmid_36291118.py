"""Decisions for P1 remaining-98, PMID 36291118 (CYP79B1, indole-3-acetaldoxime pathway).

Evidence read from the local PDF: p.1 title page showing the article type 'Review',
p.2 Introduction, p.3 Figure 1 'Synthesis pathways of IAA and melatonin in tryptophan
metabolism' with the figure caption, p.4-17 the review body on melatonin and IAA
signalling with the note that no known gene on the IAA biosynthetic pathway showed
altered expression in response to melatonin, p.18 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "36291118"

EXCERPT = (
    "Tryptophan N-monooxygenase (CYP79B1_2)/CYP79B3 is used to directly transform\ntryptophan into indole-3-acetaldoxim."
)
EXCERPT_TYPE = (
    "cells\nReview\nMelatonin and Indole-3-Acetic Acid Synergistically Regulate\nPlant Growth and Stress\nResistance."
)
EXCERPT_EXPR = (
    "none of the known genes on the IAA biosynthetic pathway (including\nTAA, YUC, CYP79B, CYP450, TDC, AMI, and TIR) showed signiﬁcantly altered expression in response to melatonin [52]."
)

DECISIONS = {
    # tryptophan -> indole-3-acetaldoxime
    "PCYP_EVT_edcfd5b540115c19": {
        "verdict": "SECONDARY",
        "basis": (
            "The paper is a review, as stated on the title page, and it contains no experiment of "
            "its own, so it cannot supply a source-grounded catalytic closure. It does, however, "
            "state the enzyme-substrate-product relation explicitly and correctly: the Figure 1 "
            "caption describes the synthesis pathways of IAA and melatonin in tryptophan "
            "metabolism and states that tryptophan N-monooxygenase, CYP79B1_2 or CYP79B3, is used "
            "to directly transform tryptophan into indole-3-acetaldoxime, and the pathway "
            "description in the figure follows with the aromatic aldoxime N-monooxygenase CYP83B1 "
            "and the downstream SUR1 and UGT74B1 steps. The relation is thus a locatable "
            "literature association rather than a direct experimental fact, and the review body "
            "adds that none of the known genes on the IAA biosynthetic pathway, including CYP79B, "
            "showed significantly altered expression in response to melatonin, which is an "
            "expression observation and not a catalytic measurement."
        ),
        "locator": (
            "PDF p. 1 title page, the article type 'Review'; p. 2 Introduction on the shared "
            "tryptophan origin of melatonin and IAA; p. 3 Figure 1 'Synthesis pathways of IAA and "
            "melatonin in tryptophan metabolism' with the figure caption carrying the "
            "CYP79B1_2/CYP79B3 statement, and the EC-numbered pathway description preceding it; "
            "p. 4-17 the review body, including the note that no known IAA-pathway gene showed "
            "significant expression change in response to melatonin; p. 18 References"
        ),
        "action": (
            "Keep as a literature-association record and do not split the review pathway diagram "
            "into a standalone catalytic reaction. The chemical claim itself is well supported "
            "elsewhere, with the Arabidopsis CYP79B2 and CYP79B3 aldoxime synthases established "
            "in Mikkelsen et al. 2000 and Zhao 2002, so the event should be relinked to those "
            "primary experimental papers and this review retained only as a pathway-context "
            "citation. Note that the figure caption writes CYP79B1_2, a collective notation for "
            "CYP79B1 and CYP79B2, so the enzyme name recorded in the event needs correction before "
            "publication; the established Arabidopsis tryptophan aldoxime synthases are CYP79B2 and "
            "CYP79B3, and CYP79B1 itself has no assigned aldoxime activity. Eligible for external "
            "corroboration review rather than direct-evidence admission on the basis of this "
            "paper."
        ),
        "limitation": (
            "The only statement about this enzyme in the paper is a pathway arrow in a review "
            "figure caption, with no experiment, no product peak, no assay and no citation "
            "attached to that specific arrow, so no reproducible evidence can be located in this "
            "PDF for the catalysis itself. The enzyme identifier used in the figure is a "
            "collective notation rather than a single gene."
        ),
        "excerpt": EXCERPT,
        "page": 3,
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
