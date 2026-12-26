"""Decisions for P1 remaining-98, PMID 34762174 (CYP79A1, Sorghum bicolor).

Evidence read from the local PDF: p.1 title and Abstract, p.2 Introduction and
Fig. 1 pathway overview, p.5-14 Results (RNA-seq expression analysis of the
dhurrin biosynthesis, bio-activation and recycling genes), p.15 Discussion
(the CYP79A1 step and the E-oxime/Z-oxime question), p.17-20 References and
supplementary figure legends.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "34762174"

EXCERPT_QUOTE = (
    "Dhurrin ((S)-p-hydroxymandelonitrile-β-D-\nglucopyranoside) is biosynthesized from tyrosine in a pro-\n"
    "cess catalysed by the sequential action of two cytochrome \nP450s (CYP79A1 and CYP71E1) and a UDP-glucosyltrans-\n"
    "ferase (UGT85B1) with the NADPH-dependent cytochrome \nP450 oxidoreductase (POR) serving as an electron donor \n"
    "to the P450s (Fig.\xa01) (Kahn et\xa0al. 1997; Bak et\xa0al. 1998; \nMøller and Conn 1979; Jones et\xa0al. 1999)."
)
EXCERPT_DISCUSSION = (
    "The first step in the biosynthesis pathway, the conversion\nof tyrosine to (E)-p-hydroxyphenylacetaldoxime is catalysed \n"
    "by CYP79A1 and is considered a rate limiting step (Busk \nand Møller 2002)."
)
EXCERPT_ABSTRACT = (
    "In this study, \nRNA-seq was used to investigate the expression of genes involved in the biosynthesis, bio-activation and recycling of \n"
    "dhurrin in Sorghum bicolor."
)

DECISIONS = {
    # tyrosine -> (S)-p-hydroxyphenylacetaldoxime
    "PCYP_EVT_2fcc2df550ff5744": {
        "verdict": "SECONDARY",
        "basis": (
            "This paper is a transcriptional study. It uses RNA-seq across Sorghum bicolor "
            "organs and diel cycles to characterise the expression of the dhurrin pathway genes, "
            "and it contains no enzyme assay whatsoever: 'enzyme activity', 'in vitro', "
            "'recombinant' and 'microsomal' do not occur in the text, and no CYP is expressed, "
            "purified or assayed. The preserved quote is the background statement in the "
            "Introduction that dhurrin is made from tyrosine by the sequential action of CYP79A1 "
            "and CYP71E1 with the NADPH-dependent cytochrome P450 oxidoreductase, with four "
            "references attached. The Discussion repeats the same point, citing Busk and "
            "Moller 2002 for the first step, the conversion of tyrosine to "
            "(E)-p-hydroxyphenylacetaldoxime, and uses it to motivate a hypothesis about "
            "oxime accumulation and E/Z configuration. The enzyme activity, the substrate and "
            "the product identity are all imported from the cited literature rather than "
            "demonstrated here. The paper also describes the oxime as the (E) isomer, whereas "
            "the recorded event names the (S) form, so the stereochemical presentation is also "
            "not the paper's own."
        ),
        "locator": (
            "PDF p. 1 title and Abstract ('RNA-seq was used to investigate the expression of genes "
            "involved in the biosynthesis, bio-activation and recycling of dhurrin in Sorghum "
            "bicolor'); p. 2 Introduction, the dhurrin pathway statement with references Kahn et "
            "al. 1997, Bak et al. 1998, Moller and Conn 1979 and Jones et al. 1999, and Fig. 1; "
            "p. 5-14 Results, RNA-seq expression analysis of the biosynthesis, bio-activation and "
            "recycling gene groups; p. 15 Discussion, the CYP79A1 rate-limiting step and the "
            "E-oxime versus Z-oxime hypothesis"
        ),
        "action": (
            "Do not count as a catalytic reaction from this paper. Route the reaction to the "
            "primary characterisation of the sorghum CYP79A1, for example Busk and Moller 2002 "
            "or the Kahn and Bak works cited here. This paper remains a valid source for the "
            "organ-specific and diel expression pattern of the dhurrin pathway genes, which is a "
            "genuine contribution but is regulatory evidence rather than catalytic evidence."
        ),
        "limitation": (
            "The paper reports transcript abundance only. The catalytic step itself is cited "
            "from prior biochemical work, and the stereochemical description of the oxime "
            "differs between the recorded event and the paper's own text."
        ),
        "excerpt": EXCERPT_QUOTE,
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
