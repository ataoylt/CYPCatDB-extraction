"""Decisions for P1 remaining-98, PMID 40364767 (CYP71BE5, Andrographis paniculata).

Evidence read from the local PDF: p.1 title and Abstract, p.3 Results 'Progressive
elucidation of the 1 biosynthetic pathway' with Fig. 2, p.4 Results on
ApCYP706U5 and ApCYP72F1, p.5 Results and Discussion, and the Supporting
Information references.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40364767"

EXCERPT_QUOTE = (
    "Although co-expression of ApCYP71BE50 with HGC produced two major metabolites\n6 and 7, and one minor product 8, as evidenced by GC-MS "
    "proﬁling (Figure S2)."
)
EXCERPT_ABSTRACT = (
    "Speciﬁ-\ncally, ApCYP71D587 catalyzes the conversion of ent-copalol to 19-hydroxy-ent-copalol. Subsequently, ApCYP71BE50\n"
    "mediates the formation of the lactone ring, ultimately yielding andrograpanin."
)
EXCERPT_PAIR = (
    "Characterization of biosynthetic intermediates demonstrated\nthat ApCYP71BE50, in the presence of ApCYP71D587, \n"
    "executed sequential oxidations through alcohol and aldehyde\nintermediates to achieve lactonization (Figures S20–S23)."
)

DECISIONS = {
    # (+)-valencene -> beta-nootkatol
    "PCYP_EVT_30fa011a0647956c": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The paper is about andrographolide biosynthesis in Andrographis paniculata and "
            "contains no valencene or nootkatol chemistry. A full-text search returns zero "
            "occurrences of 'valencene' and zero of 'nootkatol', so neither the substrate nor "
            "the product of the recorded event exists in this article. The enzyme is also "
            "absent: every textual match for 'CYP71BE5' is a prefix of the differently "
            "numbered ApCYP71BE50, and a search for CYP71BE5 not followed by a digit returns "
            "nothing. The preserved quote is an accurate statement of the paper, but it "
            "describes ApCYP71BE50 acting on the labdane diterpene ent-copalol scaffold, "
            "producing ent-15,16-epoxy-labda-8(17),13(16),14-triene and the furan-containing "
            "derivatives, and together with ApCYP71D587 executing sequential oxidations through "
            "alcohol and aldehyde intermediates to achieve lactonisation to andrograpanin. The "
            "enzyme identity, the substrate and the product of the event are all wrong for "
            "this source."
        ),
        "locator": (
            "PDF p. 1 title and Abstract (ApCYP71D587, ApCYP71BE50, ApCYP706U5 and ApCYP72F1 "
            "as the minimal gene set for andrographolide); p. 3 Results, 'Progressive elucidation "
            "of the 1 biosynthetic pathway', GC-MS profiling of each CYP450 individually "
            "co-expressed with HGC in N. benthamiana, Fig. 2 and Supplementary Figs. S2 and "
            "S11-S23; p. 4 Results on ApCYP706U5 C-3 hydroxylation and the sequence of "
            "lactonisation; p. 5 Results and Discussion"
        ),
        "action": (
            "Reject this pairing. Re-route the event to a genuine valencene 13-hydroxylase "
            "source, such as the characterisation of a Citrus or Valencena CYP71BE member "
            "acting on valencene, and treat the CYP71BE5 versus CYP71BE50 collision as an "
            "enzyme-name truncation artefact. Apply the same prefix-versus-full-identifier "
            "check to every remaining event whose enzyme name lacks a terminal digit, since "
            "this collision has now been confirmed for CYP88A3 versus CYP88A37 and CYP71BE5 "
            "versus CYP71BE50. This paper remains a valid source for the andrographolide "
            "reactions it genuinely establishes."
        ),
        "limitation": (
            "The paper characterises labdane diterpenoid oxidases acting on ent-copalol in "
            "N. benthamiana with GC-MS and NMR of purified products. It contains no citrus "
            "monoterpene chemistry and no valencene or nootkatol reference of any kind."
        ),
        "excerpt": EXCERPT_QUOTE,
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
