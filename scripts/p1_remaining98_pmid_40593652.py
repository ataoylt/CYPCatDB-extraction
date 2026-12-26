"""Decisions for P1 remaining-98, PMID 40593652 (RcCYP72H7, Rehmannia chingii).

Evidence read from the local PDF: p.1 title and Abstract on the telomere-to-telomere genome
of Rehmannia chingii and the identification of RcCYP72H7 as an aucubin epoxidase, p.2-7
Results on the genome assembly, the gene family analysis and the tissue expression, p.8-9
Results with the yeast expression of RcG10H and the GC-MS analysis, p.9-11 Results on the
CYP72A gene cluster on chromosome 8, the heterologous expression of seven candidate genes
in N. benthamiana with aucubin injection and the LC-MS/MS detection in Fig. 6b, the GFP
fusion western blot in Fig. 6c and the R. chingii leaf transformation in Fig. 6d, p.11-13
Discussion with the mechanism statement and the comparison to other terpenoid epoxidases,
p.14-17 Materials and Methods, p.17-20 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40593652"

EXCERPT = (
    "A new prominent peak was detected, exhibiting the same\nretention time (RT = 2.93 min) and MS spectra (m/z = 380) as catalpol,\n"
    "speciﬁcally in leaves expressing RcCYP72H7 (Fig. 6b and Supplemen-\ntary Fig. 22)."
)
EXCERPT_DESIGN = (
    "the seven candidate genes were cloned in R.\nchingii and heterologously expressed in N. benthamiana leaves."
)
EXCERPT_MECHANISM = (
    "we identiﬁed RcCYP72H7, a CYP72A family\nmember, which catalyzes the epoxidation of aucubin at the C7-C8\nposition of the iridoid skeleton, converting it into catalpol (Fig. 6b)."
)
EXCERPT_INPLANT = (
    "This resulted in a 55.07% increase in catalpol content\n(Fig. 6d and Supplementary Fig. 25)"
)

DECISIONS = {
    # aucubin -> catalpol
    "PCYP_EVT_a54269ea953cc67e": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is realised experimentally in this paper with a controlled substrate "
            "feeding. Seven highly expressed CYP72 genes from the chromosome 8 P450 cluster were "
            "cloned into a pMDC83 overexpression vector, transformed into Agrobacterium "
            "tumefaciens GV3101 and transiently expressed in Nicotiana benthamiana leaves, and "
            "aucubin was then injected into the corresponding leaf infiltration region four days "
            "after infiltration. Leaf metabolites were analysed by LC-MS/MS one day later and a "
            "new prominent peak was detected with the same retention time of 2.93 minutes and "
            "the same mass spectrum at m/z 380 as catalpol, specifically in the leaves expressing "
            "RcCYP72H7 and not in the leaves expressing the other six candidate CYP72 genes, "
            "which is the specificity control. The enzyme was therefore designated R. chingii "
            "catalpol synthase. The assignment is corroborated by western blotting of the "
            "GFP fusion protein and by the observation that RcCYP72H7-GFP still catalyses "
            "catalpol formation, by Agrobacterium-mediated transformation of R. chingii leaves "
            "giving a 55.07 percent increase in catalpol content, and by the subcellular "
            "localisation of the fusion protein in the endoplasmic reticulum. The Discussion "
            "states the mechanism explicitly, the epoxidation of aucubin at the C7-C8 position "
            "of the iridoid skeleton to give catalpol."
        ),
        "locator": (
            "PDF p. 1 title and Abstract; p. 9-11 Results, the CYP72A gene cluster on "
            "chromosome 8 in Fig. 6a, the heterologous expression of the seven candidate genes in "
            "N. benthamiana with the aucubin injection and the LC-MS/MS detection in Fig. 6b and "
            "Supplementary Fig. 22, the GFP fusion western blot in Fig. 6c and Supplementary "
            "Figs. 23 and 24, the Agrobacterium-mediated transformation of R. chingii leaves in "
            "Fig. 6d and Supplementary Fig. 25, and the endoplasmic reticulum localisation in "
            "Fig. 6e; p. 11-13 Discussion, the mechanism statement for the C7-C8 epoxidation of "
            "aucubin to catalpol and the comparison with T3O, TEX1, TEX2, OpCYP716E111, "
            "CaCYP71BE206 and TOT1; p. 14-17 Materials and Methods; p. 17-20 References"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for RcCYP72H7 with aucubin as "
            "substrate and catalpol as product. Eligible for G6 review. Record that the enzyme is "
            "a CYP72A family member from Rehmannia chingii, also designated RcCS for R. chingii "
            "catalpol synthase, that the transformation is an epoxidation at the C7-C8 position "
            "of the iridoid skeleton, and that the plant itself is a tetraploid with a "
            "1.169 Gb telomere-to-telomere genome. The enzyme identifier in the event should be "
            "expanded from the family-style CYP72H7 to RcCYP72H7, and the orthologues found in "
            "Rehmannia glutinosa, Pueraria fortunei, Handroanthus impetiginosus and Arabidopsis "
            "thaliana, the last with only 44.2 percent identity to CYP72A13, should be "
            "reviewed as separate candidate events."
        ),
        "limitation": (
            "The reaction is measured in a transient N. benthamiana system with the substrate "
            "injected into the leaf rather than dosed as a defined concentration in an enzyme "
            "assay, so no kinetic parameters or turnover numbers are reported. The product is "
            "identified by retention time and mass spectrum against catalpol and is not "
            "isolated for NMR in this study, and the epoxide stereochemistry at C7-C8 is assigned "
            "from the skeleton comparison rather than from a stereochemical measurement. The "
            "paper also states that attempts to characterise these enzymes in vitro have not "
            "been reported for this system."
        ),
        "excerpt": EXCERPT,
        "page": 11,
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
