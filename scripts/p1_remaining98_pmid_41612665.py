"""Decisions for P1 remaining-98, PMID 41612665 (CYP736A12, Angelica pubescens / A. sinensis).

Evidence read from the local PDF: p.1 title and Abstract, p.2-3 Introduction,
p.4 Results (ApOMT1/ApOMT2 methylations and ApCYP736A121 osthenol to
columbianetin, Fig. 3a and the H357A mutant), p.6 Fig. 3b caption, p.7 Results
(comparative genomics), p.10-11 Discussion, p.13 Methods 'Cloning of three
candidate genes' and 'Induction of CYP736A121 in yeast and activity assay',
p.14 Methods docking, p.15 Table S11.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41612665"

EXCERPT_MAIN = (
    "Collectively, these ﬁndings demonstrate that the\nwild-type ApCYP736A121 speciﬁcally catalyzes the conver-\n"
    "sion of osthenol to columbianetin."
)
EXCERPT_MUTANT = (
    "Meanwhile, to further validate the catalytic function of ApCYP736A121, site-directed mutagenesis was performed "
    "on a key amino acid residue of this gene, where the histi- dine at position 357 was substituted with alanine"
)
EXCERPT_METHODS = (
    "Cloning of three candidate genes\nThree candidate genes, namely ApOMT1, ApOMT2, and AwCYP736A12 (Table S11), "
    "were selected for functional analysis."
)

DECISIONS = {
    # cholesterol -> 20-hydroxyecdysone
    "PCYP_EVT_0f7df49078e2bacb": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The paper does not support this reaction in any form. The preserved quote is "
            "itself explicit that the characterised enzyme is ApCYP736A121 and that it "
            "catalyses the conversion of osthenol to columbianetin, a linear dihydrofuranocoumarin, "
            "with the product matching the authentic standard in retention time (RT = 6.45 min) "
            "and exact mass ([M + H]+ = 247.0970), and with loss of product in the H357A "
            "site-directed mutant. The reaction attributed to the paper is coumarin "
            "cyclisation, not steroid hydroxylation. A full-text search of the paper returns "
            "zero occurrences of 'cholesterol', '20-hydroxyecdysone', 'ecdysone' or "
            "'ecdysteroid', so neither the substrate nor the product of the recorded event "
            "exists anywhere in this article. The only mention of a CYP736A12 is a single "
            "Methods sentence stating that AwCYP736A12, a homolog from Angelica sinensis, was "
            "cloned among three candidate genes for functional analysis, and no result, "
            "activity determination or metabolite for AwCYP736A12 is reported anywhere in "
            "the paper. The enzyme identity, the substrate and the product of the event are "
            "therefore all misattributed to this source."
        ),
        "locator": (
            "PDF p. 4 Results, 'ApCYP736A121 is a columbianetin synthase with unique structural "
            "features' (yeast microsome heterologous expression, LC-MS of the osthenol to "
            "columbianetin conversion and the H357A mutant) and Fig. 3a; p. 6 Fig. 3b caption, "
            "phylogenetic tree of ApCYP736A121 among Apiaceae species including A. sinensis; "
            "p. 7 Results, comparative genomic analyses; p. 10-11 Discussion; p. 13 Methods, "
            "'Cloning of three candidate genes' naming AwCYP736A12 and 'Induction of CYP736A121 "
            "in yeast and activity assay'; p. 15 Table S11"
        ),
        "action": (
            "Reject the pairing of this event with this paper and re-route the event to a "
            "source that actually characterises a CYP736A12 steroid 20-hydroxylase acting on "
            "cholesterol, if such a source exists. This paper may be retained in the "
            "corpus for the genuine reactions it does establish, ApOMT1 xanthotoxol to "
            "xanthotoxin, ApOMT2 bergaptol to bergapten and ApCYP736A121 osthenol to "
            "columbianetin. Do not use the AwCYP736A12 cloning sentence as evidence for any "
            "catalytic activity."
        ),
        "limitation": (
            "AwCYP736A12 is named in the Methods as a candidate gene selected for functional "
            "analysis but no activity data for it is reported, so the paper leaves the activity "
            "of this Angelica sinensis CYP736A12 member entirely uncharacterised. The paper "
            "is about furanocoumarin biosynthesis in Apiaceae and contains no sterol pathway "
            "work at all."
        ),
        "excerpt": EXCERPT_MAIN,
        "page": 4,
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
