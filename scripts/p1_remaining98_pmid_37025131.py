"""Decisions for P1 remaining-98, PMID 37025131 (F5H, ferulic acid to sinapic acid).

Evidence read from the local PDF: p.1 title and Abstract describing the review of the
genetics and breeding of phenolic content in tomato, eggplant and pepper, p.2-4 the review
body on hydroxybenzoic and hydroxycinnamic acids and on the phenylpropanoid pathway
enzymes, p.5 the passage naming C3H, COMT and F5H and the Figure 2 legend defining the
pathway enzyme acronyms, p.5-9 the remaining pathway description for flavonoids and the
anthocyanin branch, p.10-12 Discussion on the regulatory networks and QTLs, p.13-15
Materials and Methods and the Supplementary Data, p.16-22 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "37025131"

EXCERPT = (
    "caffeate O-\nmethyltransferase (COMT), which is involved in both the\nsubsequent formation of ferulic acid and, together with ferulate 5-\n"
    "hydroxylase (F5H), in the synthesis of sinapic acid."
)
EXCERPT_LEGEND = (
    "COMT, caffeate O-methyltransferase; F5H, ferulate 5-hydroxylase (F5H)."
)
EXCERPT_REVIEW = (
    "The aim of this review was\nto synthesize the available information making it easily available for researchers and breeders."
)

DECISIONS = {
    # ferulic acid -> sinapic acid
    "PCYP_EVT_e12a349b5bdd9920": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The paper is a review and carries no experiment, and the recorded substrate-product "
            "pair is not the reaction of this enzyme. The only statement about ferulate "
            "5-hydroxylase in the whole document is the sentence quoted in the Results, that the "
            "caffeate O-methyltransferase COMT is involved in both the subsequent formation of "
            "ferulic acid and, together with ferulate 5-hydroxylase, in the synthesis of sinapic "
            "acid, and the Figure 2 legend that simply lists F5H as ferulate 5-hydroxylase among "
            "the pathway enzymes. The enzyme itself is named once. The recorded pairing of F5H "
            "with the conversion of ferulic acid directly to sinapic acid is a pathway-level "
            "compression rather than a single enzymatic step: in the phenylpropanoid route the "
            "substrate of F5H is the CoA ester, feruloyl-CoA, which is hydroxylated at C-5 to give "
            "5-O-caffeoyl-CoA, and the sinapoyl-CoA product then requires a further "
            "O-methylation by COMT, so the free acid conversion recorded here is a two-step "
            "sequence and the intermediate CoA-linked substrate is missing. The paper itself "
            "attributes the formation of ferulic acid to COMT and only the involvement of F5H in "
            "the synthesis of sinapic acid, which is the opposite of assigning the whole "
            "conversion to F5H."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, the stated aim of synthesizing the available "
            "information for breeders; p. 2-4 the review body on the hydroxybenzoic and "
            "hydroxycinnamic acid families and on the phenylpropanoid pathway enzymes, with the "
            "PAL, C4H and 4CL steps; p. 5 the passage naming 4-coumarate 3-hydroxylase, caffeate "
            "O-methyltransferase and ferulate 5-hydroxylase with the Figure 2 reference, and the "
            "Figure 2 legend defining F5H as ferulate 5-hydroxylase; p. 5-9 the flavonoid and "
            "anthocyanin branch descriptions; p. 10-12 Discussion on the regulatory networks and "
            "the QTL work; p. 13-15 Materials and Methods and the Supplementary Data S1; p. 16-22 "
            "References"
        ),
        "action": (
            "Remove this event from the catalytic-reaction pool as a mis-attributed pairing. The "
            "source is a review with no experiment, and the recorded reaction does not correspond "
            "to a single F5H step. If an F5H event is wanted it must be taken from the primary "
            "enzyme papers and recorded with feruloyl-CoA as substrate and 5-O-caffeoyl-CoA as "
            "product, and the COMT steps, caffeoyl-CoA to feruloyl-CoA and 5-O-caffeoyl-CoA to "
            "sinapoyl-CoA, should be registered separately under the caffeate O-methyltransferase. "
            "Do not promote the present record under any evidence tier."
        ),
        "limitation": (
            "The document contains no enzyme assay, no heterologous expression and no product "
            "identification, and the CoA-linked substrate and product of the real F5H step are "
            "not even mentioned, so the recorded reaction cannot be reconciled with the pathway "
            "as described in this paper."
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
