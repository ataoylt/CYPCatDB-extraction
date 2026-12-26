"""Decisions for P1 remaining-98, PMID 37812727 (MECYP71, amino acid to oxime).

Evidence read from the local PDF: p.1 title and Abstract on the independent evolution of
the benzoxazinoid pathway in eudicots, p.1-2 Introduction with the maize pathway from
ZmBX1 to ZmBX9, p.2-3 Results on the identification of the Bx genes and the LC-qTOF
confirmation of DIBOA-Glc and DIMBOA-Glc, p.4 Results on the bifunctional flavin
monooxygenases AsFMO and LgFMO in Fig. 2, p.5 Results on the CYP92 enzymes and the section
heading 'A CYP81 and a CYP71D Convert HBOA into DIBOA in A. squarrosa and L. galeobdolon,
Respectively' with the N. benthamiana replacement of ZmBX5 in Fig. 4A and the phylogenetic
analysis in Fig. 4B, p.6 Results on the LgBX5-like enzymes, p.7-8 Discussion,
p.8-10 Materials and Methods, p.10-11 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "37812727"

EXCERPT = (
    "A CYP81 and a CYP71D Convert HBOA into DIBOA in A. squarrosa \nand L. galeobdolon, Respectively."
)
EXCERPT_REPLACE = (
    "We found a \nCYP81 in A. squarrosa (AsBX5) and a CYP71 in L. galeobdolon \n(LgBX5) that were able to functionally replace maize ZmBX5 in \nour N. benthamiana expression system (Fig.\xa04A)."
)
EXCERPT_NHO = (
    "The N-\xadhydroxylation of HBOA \nis catalyzed by a CYP71, BX5, in the Poaceae (9)."
)

DECISIONS = {
    # amino acid -> oxime
    "PCYP_EVT_fd5e9f6c98d58a01": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "None of the three components of the recorded pairing can be reconciled with this "
            "paper. First, the enzyme identifier MECYP71 does not occur anywhere in the "
            "document; the cytochrome P450s characterised here are AsBX5, a CYP81 from "
            "Aphelandra squarrosa, and LgBX5, a CYP71 from Lamium galeobdolon, together with "
            "the CYP92 enzymes BX4 and the bifunctional flavin monooxygenases AsFMO and LgFMO, "
            "and no enzyme of that name is assayed. Second, the recorded chemistry does not "
            "exist in this paper: the retained statement is a section heading reporting that a "
            "CYP81 and a CYP71D convert HBOA into DIBOA, which is the N-hydroxylation of "
            "2-hydroxy-3,4-dihydro-1,4-benzoxazin-3-one to "
            "2,4-dihydroxy-1,4-benzoxazin-3-one, an entirely different reaction from an amino "
            "acid being oxidised to an oxime, and the substrate and product SMILES of the "
            "record are placeholders, a generic amino acid skeleton and formaldoxime, neither of "
            "which is a compound in this study. Third, the only aldoxime chemistry in the paper "
            "is incidental, the phylogenetic discussion noting that CYP71B40 of Populus "
            "trichocarpa and CYP71E1 of Sorghum bicolor convert aldoximes to nitriles, and "
            "those are different enzymes doing a different reaction from that recorded here."
        ),
        "locator": (
            "PDF p. 1 title and Abstract; p. 1-2 Introduction, the maize benzoxazinoid pathway "
            "from ZmBX1 to ZmBX9 in Fig. 1A; p. 2-3 Results, the identification of the Bx genes "
            "and the LC-qTOF confirmation of DIBOA-Glc and DIMBOA-Glc against authentic "
            "standards in Fig. 1B to 1E; p. 4 Results, the bifunctional AsFMO and LgFMO in "
            "Fig. 2; p. 5 Results, the CYP92 enzymes and the section heading 'A CYP81 and a "
            "CYP71D Convert HBOA into DIBOA in A. squarrosa and L. galeobdolon, Respectively', "
            "the N-hydroxylation of HBOA by the Poaceae BX5, the N. benthamiana replacement of "
            "ZmBX5 by AsBX5 and LgBX5 in Fig. 4A, the failure to express these enzymes in "
            "yeast, and the phylogenetic analysis with the CYP71B40 and CYP71E1 aldoxime to "
            "nitrile enzymes in Fig. 4B; p. 6 Results on the LgBX5-like enzymes; p. 7-8 "
            "Discussion; p. 8-10 Materials and Methods; p. 10-11 References"
        ),
        "action": (
            "Remove this event from the catalytic-reaction pool as a mis-attributed pairing: the "
            "enzyme name does not exist in the paper, the recorded substrate and product are "
            "generic placeholders rather than compounds, and the cited sentence describes the "
            "N-hydroxylation of HBOA to DIBOA. The genuine reactions established here should be "
            "registered separately, namely AsBX5 and LgBX5 catalysing HBOA to DIBOA by N-"
            "hydroxylation, the CYP92 enzymes catalysing 3HI2O to HBOA, and the AsFMO and LgFMO "
            "bifunctional enzymes, each with its correct substrate and product. Do not promote "
            "the present record under any evidence tier."
        ),
        "limitation": (
            "The paper does contain real catalytic evidence for other enzymes, with the AsBX5 "
            "and LgBX5 activity demonstrated by functional replacement of ZmBX5 in a Nicotiana "
            "benthamiana expression system, but it contains no observation of any amino acid to "
            "oxime conversion and no enzyme named MECYP71, so nothing in this document supports "
            "the recorded pairing."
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
