"""Decisions for P1 remaining-98, PMID 39951519 (CsSQS, Camellia sinensis).

Evidence read from the local PDF: p.1 title and Abstract, p.2-3 Introduction,
p.4 Results on squalene as a feedback signal and the CsSQS silencing experiment
with Fig. 5J-L, p.5-8 Results and Discussion, p.10 Methods 'Gene suppression in
tea plants'.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "39951519"

EXCERPT_QUOTE = (
    "Squalene is synthesized by the enzyme squalene synthase (SQS),  which catalyzes the conversion of two farnesyl diphosphate (FPP)  "
    "molecules into one squalene molecule."
)
EXCERPT_CITED = (
    "The SQS gene in tea plants,  CsSQS, has been successfully isolated, and its function has been \n"
    "identified (30)."
)
EXCERPT_SILENCING = (
    "Antisense oligonucleotides (AsODNs) were applied \nto inhibit the CsSQS expression so as to confirm the role of squalene."
)

DECISIONS = {
    # farnesyl diphosphate -> squalene
    "PCYP_EVT_3a323c70cb3cef92": {
        "verdict": "SECONDARY",
        "basis": (
            "The preserved quote is the paper's background explanation that squalene synthase "
            "converts two farnesyl diphosphate molecules into one squalene molecule, and the "
            "paper immediately states that the tea CsSQS gene 'has been successfully isolated, "
            "and its function has been identified (30)', so the enzyme identity and its "
            "catalytic role are credited to reference 30 rather than to any experiment in this "
            "paper. The only CsSQS work performed here is antisense oligonucleotide "
            "suppression in tea leaves, after which the squalene content decreases; this is a "
            "knockdown with a correlated metabolite change and is not a catalytic assay. There "
            "is no enzyme preparation, no substrate addition and no product detection for the "
            "FPP to squalene conversion anywhere in the article. Note also that squalene "
            "synthase is a terpene synthase and not a cytochrome P450, so this pairing does not "
            "carry P450 catalytic evidence at all."
        ),
        "locator": (
            "PDF p. 1 title and Abstract (squalene as a feedback signal enhancing cold "
            "tolerance through CsCBF5); p. 4 Results, 'Squalene is synthesized by the enzyme "
            "squalene synthase (SQS) ...' with the citation to reference 30, and the antisense "
            "oligonucleotide suppression of CsSQS with Fig. 5J-L; p. 5-8 Results and Discussion; "
            "p. 10 Methods, 'Gene suppression in tea plants'"
        ),
        "action": (
            "Do not count as a catalytic reaction from this paper. Route the reaction to "
            "reference 30, the primary isolation and functional identification of the tea "
            "CsSQS, if a biochemical characterisation is reported there. Note separately for "
            "the curation team that the enzyme class of this event is a terpene synthase rather "
            "than a P450, so it may belong in a different section of the reaction set or be "
            "flagged as out of scope for the CYP-focused catalogue."
        ),
        "limitation": (
            "The only CsSQS evidence in this paper is gene suppression with a correlated "
            "decrease in squalene content, which does not establish a catalytic conversion. The "
            "paper's own subject is plant-to-plant communication via volatile signals and the "
            "brassinosteroid pathway, not terpenoid biosynthesis."
        ),
        "excerpt": EXCERPT_QUOTE,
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
