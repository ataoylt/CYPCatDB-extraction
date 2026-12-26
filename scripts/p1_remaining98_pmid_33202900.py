"""Decisions for P1 remaining-98, PMID 33202900 (CYP722C, Gossypium arboreum).

Evidence read from the local PDF: p.1 title and Abstract, p.4 Results (Fig. 3
phylogeny with CYP722C members), p.5 Discussion (CYP722C from cowpea, tomato
and cotton, with references 41 and 42), p.7 Discussion (Fig. 3 legend of known
enzyme reactions), p.22-25 Discussion and References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "33202900"

EXCERPT_COTTON = (
    "In contrast, CYP722C from cotton converts CLA into 5-deoxystrigol via 18-hydroxy-CLA [42]."
)
EXCERPT_REFERENCE = (
    "Wakabayashi, T.; Shida, K.; Kitano, Y.; Takikawa, H.; Mizutani, M.; Sugimoto, Y. CYP722C from Gossypium "
    "arboreum catalyzes the conversion of carlactonoic acid to 5-deoxystrigol. Planta 2020, 251, 97."
)
EXCERPT_TOMATO = (
    "CYP722C from cowpea and tomato can convert CLA into orobanchol, probably via 18-hydroxy-CLA [41] (Figure 3)."
)

DECISIONS = {
    # carlactonoic acid -> 5-deoxystrigol
    "PCYP_EVT_c0e49e08a802caa8": {
        "verdict": "SECONDARY",
        "basis": (
            "This paper, 'Diverse Roles of MAX1 Homologues in Rice', studies the MAX1-like "
            "cytochrome P450 genes of Oryza sativa in strigolactone biosynthesis, combining "
            "in silico analysis of transcription factors and microRNAs with heterologous "
            "expression of rice MAX1 homologues. CYP722C is discussed only as an external "
            "reference point: the paper states that CYP722C from cowpea and tomato converts "
            "carlactonoic acid to orobanchol with reference 41, and that CYP722C from cotton "
            "converts carlactonoic acid into 5-deoxystrigol via 18-hydroxy-carlactonoic acid "
            "with reference 42, which is Wakabayashi et al., Planta 251, 97 (2020), the paper "
            "whose title states exactly this conversion. The only CYP722C material in this "
            "paper is the rooting of the phylogenetic tree in CYP722C members and the "
            "annotation of known reactions on that tree. No cotton CYP722C is expressed here, "
            "no carlactonoic acid is converted and no product is detected, so the reaction "
            "is inherited from the cited literature."
        ),
        "locator": (
            "PDF p. 4 Results, Fig. 3 phylogenetic tree rooted with selected CYP722C members "
            "and annotated with known enzyme reactions (CL, CLA, 4DO, 5DS); p. 5 Discussion, "
            "'CYP722C from cotton converts CLA into 5-deoxystrigol via 18-hydroxy-CLA [42]'; "
            "p. 7 Discussion, Fig. 3 legend and the note that the role of CYP722Cs in grasses is "
            "unknown; p. 25 References, references 41 and 42"
        ),
        "action": (
            "Do not count as a catalytic reaction from this paper. Route the reaction to "
            "reference 42, Wakabayashi et al., Planta 251, 97 (2020), which is the primary "
            "source for the cotton CYP722C carlactonoic acid to 5-deoxystrigol conversion. "
            "This paper may serve as the source for the rice MAX1 paralogue functional "
            "characterisation and for the CYP722C phylogeny, which are genuine contributions."
        ),
        "limitation": (
            "No catalytic data for CYP722C exist in this paper, and the authors explicitly "
            "state that the role of CYP722C homologues in grasses is unknown and that it "
            "remains to be seen whether they are active in rice. The reaction itself is "
            "attributed to another species and another publication."
        ),
        "excerpt": EXCERPT_COTTON,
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
