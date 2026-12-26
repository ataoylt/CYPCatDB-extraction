"""Decisions for P1 remaining-98, PMID 33255720 (CYP711A2 / Os900, Oryza sativa).

Evidence read from the local PDF: p.1 title and Abstract, p.2 Introduction and
Fig. 1 pathway scheme, p.5 Results (Fig. 3 screening, Fig. 4A-B inhibition
assay), p.6 Results and Fig. 4 caption, p.8 Discussion, p.9-10 Materials and
Methods (4.3.1 enzyme assay conditions, 4.3.2 LC-MS/MS analysis).
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "33255720"

EXCERPT_ASSAY = (
    "Rac-CL and Os900 were incubated with NADPH (50 µM) in the presence or absence of test\ncompounds at "
    "28 ◦C for 40 min."
)
EXCERPT_CONVERSION = (
    "The conversion\nof CL to CLA and CL to 4DO was determined (Figure 4A,B)."
)
EXCERPT_MSR = (
    "The parent ions (m/z) were 331.2 for CLA.\nThe samples were quantiﬁed using fragment ions 113.1 "
    "for CLA in the negative mode."
)
EXCERPT_INTRO = (
    "Os900 (CYP711A2) oxidizes CL to 4DO via carlactonoic acid (CLA)."
)

DECISIONS = {
    # carlactone -> carlactonoic acid
    "PCYP_EVT_84fb4c93de104027": {
        "verdict": "VERIFIED",
        "basis": (
            "The conversion is measured directly in this paper, even though the paper's "
            "primary aim is the screening of strigolactone biosynthesis inhibitors. Os900, the "
            "rice CYP711A2, was heterologously expressed and its microsomal protein was "
            "incubated with racemic carlactone and 50 uM NADPH at 28 degrees for 40 minutes, and "
            "the reaction products were analysed by LC-MS/MS with the parent ion at m/z 331.2 "
            "and the quantifier fragment at m/z 113.1 for carlactonoic acid. Figure 4A and 4B "
            "report the conversion of carlactone to carlactonoic acid and to "
            "4-deoxyorobanchol in this assay, with the uninhibited condition serving as the "
            "reference level that the inhibitors then reduce dose-dependently. Enzyme member, "
            "substrate, product and direction are therefore closed within this paper, and the "
            "enzyme identity Os900 = CYP711A2 is stated explicitly."
        ),
        "locator": (
            "PDF p. 2 Introduction, Fig. 1 pathway scheme ('Os900 (CYP711A2) oxidizes CL to 4DO "
            "via carlactonoic acid (CLA)'); p. 5 Results, Fig. 3 (CLA levels following addition of "
            "each compound to Os900 microsomal protein) and Section 2.3, 'The conversion of CL "
            "to CLA and CL to 4DO was determined (Figure 4A,B)'; p. 6 Fig. 4 caption; p. 9-10 "
            "Materials and Methods, Section 4.3.1 conditions of the enzyme assay and Section "
            "4.3.2 LC-MS/MS analysis of CLA level"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP711A2 (Os900) with "
            "carlactone as substrate and carlactonoic acid as product. Eligible for G6 "
            "review. Record that the substrate was supplied as rac-carlactone, so the "
            "stereochemical outcome of the product is not resolved by this assay, and note "
            "that the paper's purpose was inhibitor screening rather than pathway mapping."
        ),
        "limitation": (
            "The enzyme was assayed as heterologously expressed microsomal protein using a "
            "previous study's protocol, and the product was quantified by LC-MS/MS against a "
            "parent and fragment ion rather than isolated and identified by NMR, so the "
            "carlactonoic acid assignment rests on the mass transition and retention. The "
            "substrate was racemic carlactone."
        ),
        "excerpt": EXCERPT_ASSAY,
        "page": 9,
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
