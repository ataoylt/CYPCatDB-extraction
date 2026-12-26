"""Decisions for P1 remaining-98, PMID 41150740 (UGE4, Zea mays).

Evidence read from the local PDF: p.1 title and Abstract, p.2-4 Introduction and
Materials and Methods (meta-QTL analysis of stalk lodging), p.5-10 Results and
Discussion, p.12 Discussion passage mentioning UGE4, p.13-19 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41150740"

EXCERPT_QUOTE = (
    "Previous analysis demonstrated that Zm00001d032346 (UGE4) rep-\nresents a candidate gene potentially involved in ferulic acid "
    "metabolism, while diferulates\n(DFAs) promote cell wall cross-linking, reinforcing cell wall rigidity in maize [107,108]."
)
EXCERPT_ABSTRACT = (
    "In this study, we performed a meta-analy"
)
EXCERPT_TITLE = (
    "Meta-QTL Analysis and Identification\nof Candidate Genes Associated with\nStalk Lodging in Maize (Zea mays L.)."
)

DECISIONS = {
    # UDP-galactose -> UDP-glucose
    "PCYP_EVT_42eca51c9783a4c1": {
        "verdict": "SECONDARY",
        "basis": (
            "The paper is a meta-QTL analysis of stalk lodging in maize and contains no "
            "biochemistry. UGE4, the UDP-glucose 4-epimerase gene Zm00001d032346, occurs exactly "
            "once in the whole article, in the Discussion, and even there it is introduced as a "
            "prior finding: previous analysis demonstrated that it is a candidate gene "
            "potentially involved in ferulic acid metabolism, with references 107 and 108. No "
            "enzyme is expressed, purified or assayed, no UDP-galactose is used as a substrate "
            "and no UDP-glucose is detected as a product, so the reaction is entirely inherited "
            "from the cited literature. The paper's own subject is quantitative genetics of "
            "lodging resistance and the mapping of candidate genes to cell wall and hormone "
            "traits."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, 'Meta-QTL Analysis and Identification of Candidate "
            "Genes Associated with Stalk Lodging in Maize (Zea mays L.)'; p. 2-4 Introduction and "
            "Materials and Methods; p. 5-10 Results and Discussion; p. 12 Discussion, the "
            "UGE4 sentence with references 107 and 108; p. 13-19 References"
        ),
        "action": (
            "Do not count as a catalytic reaction from this paper. Route the reaction to "
            "references 107 and 108 if a UDP-glucose 4-epimerase characterisation is reported "
            "there. Note separately that the recorded enzyme is a UDP-glucose 4-epimerase, a "
            "non-P450 enzyme performing an epimerisation rather than an oxidative conversion, "
            "so this record should be reviewed for scope in a CYP-focused catalogue."
        ),
        "limitation": (
            "The paper contributes only quantitative genetic evidence about stalk lodging. The "
            "single mention of UGE4 is a citation to earlier work and carries no substrate, no "
            "product and no catalytic data of its own."
        ),
        "excerpt": EXCERPT_QUOTE,
        "page": 12,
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
