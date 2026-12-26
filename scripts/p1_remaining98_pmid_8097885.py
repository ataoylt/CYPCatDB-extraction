"""Decisions for P1 remaining-98, PMID 8097885 (CYP73 / CA4H, H. tuberosus).

Evidence read from the local PDF: p.1 abstract and Introduction, p.2 Results
(N-terminal sequence, cDNA isolation), p.3-4 Results (wound induction, sequence
comparison), p.5 Discussion.
This paper is a cDNA cloning study; the catalytic conversion itself is cited
from the authors' previous purification work.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "8097885"

EXCERPT_INTRO = (
    "Cinna-\nmate 4-hydroxylase (CA4H), the second enzyme of the\ncommon phenylpropanoid "
    "pathway, catalyzes the hydroxy-\nlation of trans-cinnamic acid into trans-p-coumaric "
    "acid"
)
EXCERPT_YEAST_UNPUB = (
    "It was recently further\nconfirmed by expressing CA4H-F5 in yeast, resulting in very\n"
    "high turnover number for conversion of cinnamate to couma-\nrate"
)
EXCERPT_ANTIBODY = (
    "That the CYP73\nc-DNA encodes CA4H is demonstrated by the exact match of\nthe deduced "
    "amino acid sequence with the microsequenced N-\nterminus of the purified enzyme."
)

DECISIONS = {
    # trans-cinnamic acid -> trans-p-coumaric acid
    "PCYP_EVT_eeddec6c02806950": {
        "verdict": "SECONDARY",
        "basis": (
            "This is a cDNA cloning paper. The enzyme was purified from Mn2+-induced "
            "Jerusalem artichoke tuber tissue in the authors' earlier work, and the present "
            "paper uses that purified protein only to microsequence the N terminus, raise "
            "antibodies, and clone and sequence a full-length cDNA whose deduced N terminus "
            "matches the purified enzyme exactly. The paper contains no measurement of "
            "trans-cinnamic acid conversion to trans-p-coumaric acid: the reaction is "
            "stated in the Introduction as the known function of CA4H, the wound-induced "
            "activity figure is cited to the earlier references, and the authors note that "
            "functional confirmation of the cloned CYP73 cDNA by heterologous expression "
            "in yeast is unpublished data. The functional link to this specific reaction "
            "therefore comes from prior work and from background text, not from an "
            "experiment in this paper."
        ),
        "locator": (
            "PDF p. 1 Abstract and Introduction (CA4H catalyses the hydroxylation of "
            "trans-cinnamic acid into trans-p-coumaric acid; purification of CA4H cited to "
            "references 9 and 10); p. 2 Results, 'N-Terminal Sequence of Purified CA4H' and "
            "'Isolation of cDNA Clones' (wound-induced activity quoted from reference 7); "
            "p. 4 Results, 'Induction of CA4H Activity and mRNA Accumulation'; p. 5 "
            "Discussion, 'That the CYP73 c-DNA encodes CA4H is demonstrated by the exact "
            "match of the deduced amino acid sequence' and the unpublished yeast expression"
        ),
        "action": (
            "Do not count as a catalytic reaction from this paper. Route the reaction to "
            "the authors' earlier purification papers (references 9 and 10) where the "
            "benzoate-independent trans-cinnamate 4-hydroxylase activity was measured. "
            "This paper may still serve as the source for the CYP73 sequence annotation."
        ),
        "limitation": (
            "The yeast-expression functional confirmation is explicitly labelled "
            "unpublished data and the supporting experiments cannot be inspected here. "
            "The activity numbers quoted for the microsomal enzyme come from reference 7, "
            "not from this paper."
        ),
        "excerpt": EXCERPT_INTRO,
        "page": 1,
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
