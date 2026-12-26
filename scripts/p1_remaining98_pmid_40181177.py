"""Decisions for P1 remaining-98, PMID 40181177 (WcCYP64-1, Wolfiporia cocos).

Evidence read from the local PDF: p.1 title and Abstract on the paclobutrazol induction of
triterpenoid biosynthesis in Sanghuangporus lonicericola, p.2-3 Introduction and Results on
the fermentation design and the triterpenoid yield, p.4 Results with the transcription
analysis of the MVA pathway genes and the CYP annotation, p.5 Results with the CYP
superfamily classification in Fig. 4, p.6 Results with the SlMYB silencing and
overexpression lines in Fig. 6, p.7 Discussion with the comparison to the Wolfiporia cocos
CYPs, p.8 Results with the electrophoretic mobility gel shift assays, p.9-11 Discussion and
Materials and Methods, p.11-14 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40181177"

EXCERPT = (
    "According to a recent report, in Wolﬁporia cocos, WcCYP_FUM15,\nWcCYP64-1, and WcCYP52 have been demonstrated to be involved in\n"
    "catalyzing biosynthetic steps from lanosterol to pachymic acid (PA)29."
)
EXCERPT_CYP = (
    "a total of 508 genes were annotated as CYPs by gene searching (Supplementary Data. 2). 78 unregulated CYPs were"
)
EXCERPT_LANOSTEROL = (
    "The triterpenoid yield and lanosterol content signiﬁcantly increased, which was in line with the changes in the patterns of ACAT, MVD, IDI, and FDPS"
)

DECISIONS = {
    # lanosterol -> trametenolic acid
    "PCYP_EVT_e18e4795f0218851": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The enzyme belongs to a different organism, the reaction is only cited from another "
            "paper, and the recorded product does not occur in this document at all. WcCYP64-1 is "
            "a cytochrome P450 of Wolfiporia cocos, whereas the organism studied here is "
            "Sanghuangporus lonicericola. The string WcCYP occurs three times in the paper and "
            "all three are inside the same Discussion sentence, which introduces the statement "
            "with 'According to a recent report' and cites reference 29, and which says only "
            "that WcCYP_FUM15, WcCYP64-1 and WcCYP52 have been demonstrated to be involved in "
            "catalysing biosynthetic steps from lanosterol to pachymic acid, a pathway-level "
            "statement that names neither a single substrate-product step nor the recorded "
            "product. The word trametenolic does not occur anywhere in the document. The "
            "experiments actually performed are the addition of 100 mg per litre paclobutrazol to "
            "the submerged fermentation of S. lonicericola, multi-omics analysis of the "
            "response, the annotation of 508 cytochrome P450 genes with 78 differentially "
            "regulated, the genetic manipulation of the MYB transcription factor SlMYB by "
            "silencing and overexpression with measurement of the triterpenoid yield and the "
            "lanosterol content, and the electrophoretic mobility gel shift assays on the "
            "promoters of MVD, IDI and FDPS. There is no heterologous expression of any WcCYP, no "
            "enzyme assay and no product identification for the recorded reaction."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, the paclobutrazol induction and the 151.39 percent "
            "increase in triterpenoid yield; p. 2-3 Introduction and Results on the fermentation "
            "design and the triterpenoid yield; p. 4 Results, the transcription analysis of the "
            "MVA pathway genes including the three lanosterol synthase genes in Supplementary "
            "Table 1 and the annotation of 508 cytochrome P450 genes with 78 unregulated in "
            "Supplementary Data 2; p. 5 Results with the CYP superfamily classification in "
            "Fig. 4; p. 6 Results with the SlMYB silencing and overexpression lines, the "
            "triterpenoid yield and lanosterol content in Fig. 6g, 6h, 6o and 6p; p. 7 "
            "Discussion, the sentence beginning 'According to a recent report' that cites "
            "reference 29 and the AcCyp51 comparison cited to reference 28; p. 8 Results with the "
            "electrophoretic mobility gel shift assays; p. 9-11 Discussion and Materials and "
            "Methods; p. 11-14 References"
        ),
        "action": (
            "Remove this event from the catalytic-reaction pool as a mis-attributed pairing: the "
            "catalyst is a Wolfiporia cocos enzyme that is only cited in the Discussion of a "
            "Sanghuangporus paper, the product trametenolic acid is absent from the document, "
            "and the cited statement is a pathway-level attribution to a set of three enzymes. "
            "The event should be relinked to reference 29, which is where the Wolfiporia cocos "
            "CYPs were actually characterised, with the enzyme identifier corrected and the "
            "substrate-product pair taken from that paper. Separately, the SlMYB regulatory "
            "system of this paper, the transcription factor binding the promoters of ACAT, MVD, "
            "IDI and FDPS, is a genuine mechanistic finding but is not a P450 catalytic event "
            "and must not be registered as one."
        ),
        "limitation": (
            "The document contains no catalytic experiment for WcCYP64-1, no expression of the "
            "enzyme and no observation of trametenolic acid, so the recorded reaction has no "
            "support in this paper beyond a literature reference to a different organism."
        ),
        "excerpt": EXCERPT,
        "page": 7,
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
