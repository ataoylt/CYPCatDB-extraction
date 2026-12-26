"""Decisions for P1 remaining-98, PMID 41515016 (CYP83B1 SUR2, Arabidopsis auxin biosynthesis).

Evidence read from the local PDF: p.1 title, Abstract and Article information identifying the
work as a review, p.1-2 the abstract and introduction on auxin and leaf morphogenesis, p.5-8
the section on the tryptophan-dependent pathway of auxin biosynthesis with the IAOx branch point,
the statement assigning IAOx to IAN and IG to CYP71A and CYP83B1, and the challenge to that
route by the high-order mutant evidence, p.8-10 the sections on the transport and the signalling,
p.10-20 the further review sections and Tables, p.20-28 the reference list, with reference 56
on p. 23.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41515016"

EXCERPT = (
    "The enzymes CYP71A and CYP83B1 are responsible for the conversion of IAOx\n"
    "to IAN and IG, respectively [56,57,59,60]."
)
EXCERPT_REF = (
    "Nafisi, M.; Goregaoker, S.; Botanga, C.J.; Glawischnig, E.; Olsen, C.E.; Halkier, B.A.; Glazebrook, J. Arabidopsis cytochrome P450\n"
    "monooxygenase 71A13 catalyzes the conversion of indole-3-acetaldoxime in camalexin synthesis. Plant Cell 2007, 19, 2039–2052."
)
EXCERPT_CHALLENGE = (
    "However, this established downstream route\nhas been fundamentally challenged by recent genetic evidence (Figure 2)."
)
EXCERPT_ABSTRACT = (
    "This review elucidates how pivotal molecular hubs previously identified in this\nregulatory network, including biosynthetic enzymes, polar transporters, and auxin\nresponse factors, interconnect through dynamic feedback mechanisms to orchestrate leaf\ninitiation, polarity establishment, and the determination of its final size and shape."
)

DECISIONS = {
    # indole-3-acetaldoxime -> indole-3-acetonitrile
    "PCYP_EVT_b63a609234192094": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The enzyme and the product in this record do not belong together, and the paper "
            "says so explicitly. This is a review, Auxin Biosynthesis, Transport, Signaling, "
            "and Its Roles in Plant Leaf Morphogenesis, and it contains no catalytic experiment "
            "of any kind. The sentence that decides the case is in the section on the "
            "tryptophan-dependent pathway of auxin biosynthesis, where the review states that "
            "the enzymes CYP71A and CYP83B1 are responsible for the conversion of IAOx to IAN "
            "and IG, respectively. The word respectively assigns indole-3-acetaldoxime to "
            "indole-3-acetonitrile to CYP71A, and indole-3-acetaldoxime to indole-3-"
            "glucosinolate to CYP83B1. The recorded reaction therefore attributes to CYP83B1 a "
            "product that the review assigns to a different enzyme family. The retained quote "
            "confirms this from the other side: it is not a sentence of the review at all but "
            "the title of reference 56 on p. 23, the Nafisi et al. 2007 Plant Cell paper on "
            "Arabidopsis cytochrome P450 monooxygenase 71A13 catalyzing the conversion of "
            "indole-3-acetaldoxime in camalexin synthesis, that is a member of CYP71A and not of "
            "CYP83B1, and a bibliography entry cannot be evidence for any reaction. The review "
            "further reports that this established downstream route has been fundamentally "
            "challenged by recent genetic evidence, with high-order mutants knocking out the "
            "putative IAOx pathway genes in CYP71A, NIT and AMI retaining the ability to produce "
            "IAOx-derived IAA, so even the pathway-level assignment the review reports is "
            "itself contested."
        ),
        "locator": (
            "PDF p. 1 title, article type marked Review, Abstract and the affiliation block; "
            "p. 1-2 Introduction on auxin and leaf morphogenesis; p. 5-6 the figure of the "
            "de novo indole-3-acetic acid biosynthetic pathway with the enzyme abbreviations "
            "and the question marks on the unidentified conversions; p. 6-7 Results section on "
            "the tryptophan-dependent pathway, the four alternative routes, Table 1 with the "
            "CYP83B1 atr4 sur2 red1 phenotypes, and the statement that the enzymes CYP71A and "
            "CYP83B1 are responsible for the conversion of IAOx to IAN and IG, respectively, "
            "followed by the challenge to that route by the high-order mutant evidence in "
            "Fig. 2; p. 7-10 the sections on transport and signalling; p. 10-20 the remaining "
            "review sections and tables; p. 20-28 the reference list, with reference 56, the "
            "Nafisi et al. 2007 title, on p. 23"
        ),
        "action": (
            "Remove this event from the cytochrome P450 catalytic-reaction pool and correct the "
            "enzyme. The conversion of indole-3-acetaldoxime to indole-3-acetonitrile is "
            "attributed in the source literature to CYP71A13 and to CYP71A12, and the paper that "
            "actually demonstrates it is Nafisi et al. 2007 in Plant Cell, reference 56, which "
            "should be relinked as the primary evidence for that reaction rather than this "
            "review. If CYP83B1 is to be kept in the reaction set at all, its product must be "
            "corrected to indole-3-glucosinolate, with the same indole-3-acetaldoxime substrate, "
            "and the supporting primary paper for that reaction is Barlier et al. 2000 and "
            "Hoecker et al. 2004, references 59 and 60, which report the sur2 and red1 "
            "phenotypes rather than an enzymology, so that record must be labelled "
            "genetic-function support and must not be promoted to direct catalytic evidence. "
            "This PMID should be retained only as a literature-association citation and, "
            "because it is a review, it can never supply an original-PDF direct catalytic "
            "claim."
        ),
        "limitation": (
            "The document is a review with no catalytic, biochemical or heterologous expression "
            "data for CYP83B1 or for any enzyme named in the recorded reaction, the retained "
            "quote is a bibliography entry rather than a statement of the review, and the "
            "pathway assignment the review reports is itself described as challenged by recent "
            "genetic evidence."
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
