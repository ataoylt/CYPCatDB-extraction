"""Decisions for P1 remaining-98, PMID 30661245 (CYP72A552, B. vulgaris).

Evidence read from the local PDF: p.7 Results "CYP72A552 oxidizes oleanolic
acid to hederagenin", p.9 reconstitution in tobacco, p.11 Discussion.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "30661245"

# Verbatim excerpt from PDF p.7 that carries the decisive in vitro result.
EXCERPT_OA_HED = (
    "When oleanolic acid was administrated as the substrate to yeast "
    "microsomes harboring CYP72A552, only hederagenin was detected"
)
EXCERPT_HED_NOT_FURTHER = (
    "Hederagenin was not further oxidized by CYP72A552, demonstrating that "
    "CYP72A552 only oxidizes oleanolic acid to hederagenin"
)
EXCERPT_ENDOGENOUS = (
    "Thus, CYP72A552 oxidizes oleanolic acid to hederagenin, which is further "
    "oxidized to gypsogenin and gypsogenic acid probably by endogenous enzymes"
)

DECISIONS = {
    # oleanolic acid -> hederagenin: the one reaction the enzyme actually performs.
    "PCYP_EVT_7b75a08c1a90f908": {
        "verdict": "VERIFIED",
        "basis": (
            "This paper directly assays the event. CYP72A552 was expressed in yeast and "
            "isolated yeast microsomes were used with oleanolic acid as substrate; only "
            "hederagenin was detected (Fig. 2b). Product identity rests on authentic "
            "standards, and the C-23 position is assigned because hederagenin, gypsogenin "
            "and gypsogenic acid are the alcohol, aldehyde and acid forms of C-23 "
            "oxidation. The same position is confirmed in the tobacco reconstitution "
            "experiment, where CYP72A552 co-expression with BvLUP5 and BvCYP716A80 gave "
            "hederagenin while the other six BvCYP72A candidates gave nothing (Fig. 2a, "
            "2d). Enzyme member, construct, source organism, substrate, product and "
            "direction all match the event. This is the same experiment, not a "
            "cross-paper splice."
        ),
        "locator": (
            "PDF p. 2 Summary; p. 5 Materials and Methods (yeast expression, yeast "
            "in vitro microsome assay); p. 7 Results, 'CYP72A552 oxidizes oleanolic acid "
            "to hederagenin', Fig. 2a-d; p. 9 Results, tobacco reconstitution with "
            "LUP5+CYP716A80+CYP72A552, Fig. 4a-b"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP72A552 with oleanolic "
            "acid as substrate and hederagenin as product. Eligible for G6 review; do not "
            "admit to Gold or the public A/B layer without a signed transaction."
        ),
        "limitation": (
            "Supplementary Fig. S2 (mass spectra) and Fig. S3 (hederagenin as substrate) "
            "are cited but not present in the local PDF. The main-text statements are "
            "sufficient for the reaction itself. Yeast microsomes carry endogenous "
            "oxidases, but the paper attributes only the first C-23 step to CYP72A552."
        ),
        "excerpt": EXCERPT_OA_HED,
        "page": 7,
    },
    # hederagenin -> gypsogenic acid: explicitly assigned to endogenous enzymes.
    "PCYP_EVT_19e86f617770373b": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The paper explicitly excludes CYP72A552 from this step. When hederagenin was "
            "administered as substrate to microsomes harboring CYP72A552, no further "
            "oxidation was detected (Fig. S3), and the authors conclude that hederagenin is "
            "further oxidized to gypsogenin and gypsogenic acid probably by endogenous "
            "enzymes in yeast and tobacco. The Discussion repeats that CYP72A552 "
            "exclusively oxidizes oleanolic acid to hederagenin and that the "
            "gypsogenin-derived saponins must be catalyzed by another enzyme. The "
            "enzyme attribution of this event is materially wrong, so the correct tier is "
            "MISATTRIBUTED rather than NEGATIVE, which would imply the paper tested the "
            "reaction and found it absent."
        ),
        "locator": (
            "PDF p. 7 Results, 'CYP72A552 oxidizes oleanolic acid to hederagenin', "
            "Fig. S3; p. 11 Discussion"
        ),
        "action": (
            "Remove CYP72A552 from this event. The hederagenin to gypsogenic acid step is "
            "attributed in this paper to an unidentified endogenous enzyme, so it must not "
            "be carried under a named CYP. Do not create a replacement Event without a "
            "separate source naming the responsible enzyme."
        ),
        "limitation": (
            "Supplementary Fig. S3 is cited but not in the local PDF; the exclusion is "
            "stated explicitly in the main text on p. 7 and repeated in the Discussion."
        ),
        "excerpt": EXCERPT_HED_NOT_FURTHER,
        "page": 7,
    },
    # hederagenin -> gypsogenin: same exclusion.
    "PCYP_EVT_fd2a3d62609afbc1": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "Gypsogenin appears only as a secondary peak in the tobacco and yeast "
            "reconstitution experiments, and the paper attributes its formation to "
            "endogenous enzymes rather than to CYP72A552. The explicit substrate "
            "challenge with hederagenin gave no further oxidation by CYP72A552 (Fig. "
            "S3). The Discussion states that CYP72A552 oxidizes oleanolic acid at C-23 "
            "only to hederagenin and that gypsogenin must be made by another enzyme. The "
            "enzyme attribution in the event is therefore wrong."
        ),
        "locator": (
            "PDF p. 7 Results, 'CYP72A552 oxidizes oleanolic acid to hederagenin', "
            "Fig. 2a-c and Fig. S3; p. 11 Discussion"
        ),
        "action": (
            "Remove CYP72A552 from this event. Keep the observation as an "
            "endogenous-enzyme step attributed only in general terms, without naming "
            "CYP72A552, and do not admit to any catalytic layer."
        ),
        "limitation": (
            "Supplementary Fig. S2 and Fig. S3 are not in the local PDF. Gypsogenin was "
            "identified against authentic standards in the tobacco assay but was a minor "
            "peak in the yeast system."
        ),
        "excerpt": EXCERPT_ENDOGENOUS,
        "page": 7,
    },
}


def main():
    rows = R.group_by_pmid(R.load_remaining())[PMID]
    decisions = []
    for row in rows:
        decision = DECISIONS[row["event_id"]]
        decisions.append(decision)
    dest = R.write_paper(PMID, rows, decisions)
    print("wrote", dest)
    R.summarize()


if __name__ == "__main__":
    main()
