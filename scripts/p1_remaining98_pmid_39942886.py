"""Decisions for P1 remaining-98, PMID 39942886 (CYP76AD1 / AtrCYP76AD1, Amaranthus tricolor).

Evidence read from the local PDF: p.1 title and Abstract, p.2 Introduction with
the betalain biosynthesis scheme, p.3-8 Results on the R2R3-MYB family, p.9-11
Results on AtrMYB72 overexpression, TRV silencing and the yeast one-hybrid
assay, p.11-13 Results and Discussion on the dual-luciferase assay and Fig. 13,
p.13-17 Materials and Methods and Conclusions, p.18-20 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "39942886"

EXCERPT_QUOTE = (
    "Meanwhile, cyclo-DOPA is formed by the cytochrome P450 enzyme CYP76AD1 oxidized dopamine, and cyclo-DOPA spontaneously condenses to form "
    "beta-glucoside ligand [21–23]."
)
EXCERPT_ABSTRACT = (
    "A yeast one-hybrid assay and dual luciferase reporter gene assay demonstrated that AtrMYB72 could bind to the AtrCYP76AD1 promoter to promote "
    "betalain synthesis."
)
EXCERPT_METHODS = (
    "4.4. Yeast One-Hybrid Assay\nYeast one-hybrid analysis was performed using an Y187- pHis2 Yeast One-Hybrid interaction proving kit (Coolaber, Beijing, China)."
)

DECISIONS = {
    # dopamine -> cyclo-DOPA
    "PCYP_EVT_bc99d0ecff27361d": {
        "verdict": "SECONDARY",
        "basis": (
            "The paper is a transcription-factor study of betalain biosynthesis in Amaranthus "
            "tricolor and contains no catalytic experiment. There is no occurrence of 'enzyme "
            "activity', 'purified', 'microsomal' or 'NMR' in the text, no P450 is expressed as "
            "an enzyme and no dopamine is used as a substrate. The preserved quote is the "
            "background description of the betalain pathway in the Introduction, where the "
            "formation of cyclo-DOPA from dopamine by CYP76AD1 is credited to references 21 "
            "to 23. All of the experimental work in this paper concerns AtrMYB72: genome-wide "
            "analysis of the R2R3-MYB family, expression analysis by qRT-PCR, Agrobacterium-"
            "mediated overexpression and TRV silencing with betalain quantification, a yeast "
            "one-hybrid assay for binding to the AtrCYP76AD1 promoter, and a dual-luciferase "
            "reporter assay. The enzyme activity, the substrate and the product are therefore "
            "inherited from the cited literature rather than demonstrated here."
        ),
        "locator": (
            "PDF p. 1 title and Abstract ('A yeast one-hybrid assay and dual luciferase "
            "reporter gene assay demonstrated that AtrMYB72 could bind to the AtrCYP76AD1 "
            "promoter to promote betalain synthesis'); p. 2 Introduction, the betalain "
            "biosynthesis scheme with the cyclo-DOPA statement and references 21-23; p. 3-8 "
            "Results on the R2R3-MYB family; p. 9-11 Results on AtrMYB72 overexpression, "
            "silencing and the yeast one-hybrid assay; p. 11-13 Results and Discussion on the "
            "dual-luciferase assay and Fig. 13; p. 16 Methods 4.4 yeast one-hybrid assay and "
            "4.5 dual-luciferase assay; p. 18-20 References"
        ),
        "action": (
            "Do not count as a catalytic reaction from this paper. Route the reaction to "
            "references 21 to 23, which are the primary characterisations of the CYP76AD1 "
            "dopamine oxidation. This paper remains a valid source for the transcriptional "
            "regulation of AtrCYP76AD1 by AtrMYB72 and for the amaranth R2R3-MYB family "
            "analysis, which are genuine but regulatory contributions."
        ),
        "limitation": (
            "The only AtrCYP76AD1 evidence here is transcript-level: promoter binding and "
            "regulation. No substrate addition, no product detection and no kinetic data are "
            "reported, and the reaction assignment rests entirely on the citations attached to "
            "the background sentence."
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
