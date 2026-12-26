"""Decisions for P1 remaining-98, PMID 29881685 (PnSE / PnSS, Panax notoginseng).

Evidence read from the local PDF: p.1 abstract, p.2 Introduction, p.6
Discussion. This is a UPLC-MS metabolomics plus expression study; the enzyme
functions are background statements citing other publications.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "29881685"

EXCERPT_SE = (
    "The ﬁrst oxygenation step in triterpenoid biosynthesis is performed by SE, which "
    "catalyzes the epoxidation of the double bond of squalene to form 2,3-oxidosqualene"
)
EXCERPT_SS = (
    "The two FPP molecules are placed into a C30 isopreniod squalene by SS"
)

DECISIONS = {
    # squalene -> 2,3-oxidosqualene (SE)
    "PCYP_EVT_0e5f629e8a9d4798": {
        "verdict": "SECONDARY",
        "basis": (
            "This is a metabolomic and transcriptomic study of saponin distribution "
            "across plant parts and growth stages of Panax notoginseng. The paper "
            "measures PnSE1 and PnSE2 transcript levels by qPCR and detects saponins by "
            "UPLC-MS and HPLC-UV, but it contains no enzyme assay, no recombinant "
            "protein and no substrate-to-product conversion. The statement that SE "
            "epoxidizes squalene to 2,3-oxidosqualene appears only in the Discussion as "
            "background with the reaction diagram in Supplementary Fig. S5, and it "
            "explicitly cites reference 23 for that function. The enzyme identity of the "
            "event, 'SE', is a generic class name rather than a specific P450 member, "
            "and squalene epoxidase is in any case an FAD-dependent monooxygenase rather "
            "than a cytochrome P450."
        ),
        "locator": (
            "PDF p. 1 Abstract and p. 2 Introduction (saponin biosynthesis enzymes FPS, "
            "SS, SE, DS; PnFPS, PnSS, PnSE1, PnSE2, PnDS cloned by Niu et al., reference "
            "25); p. 6 Discussion, SE/SS/DS pathway paragraph with reference 23 and "
            "Supplementary Fig. S5"
        ),
        "action": (
            "Do not count as a catalytic reaction. The statement is cited background, so "
            "route any claim to reference 23. Note separately that squalene epoxidase is "
            "not a cytochrome P450, so this row should not be carried in a CYP reaction "
            "table under the enzyme label 'SE'."
        ),
        "limitation": (
            "Reference 23 and Supplementary Fig. S5 are not present in the local PDF. No "
            "catalytic data of any kind exist in this paper."
        ),
        "excerpt": EXCERPT_SE,
        "page": 6,
    },
    # farnesyl diphosphate -> squalene (SS)
    "PCYP_EVT_c8b07fb571477770": {
        "verdict": "SECONDARY",
        "basis": (
            "The farnesyl diphosphate to squalene conversion is stated once in the "
            "Discussion as background with reference 38, in the same pathway paragraph "
            "as the SE step. The experimental work in this paper is UPLC-MS and HPLC-UV "
            "profiling of saponins plus qPCR of PnFPS, PnSS, PnSE1, PnSE2 and PnDS "
            "transcripts. There is no assay of PnSS, no recombinant enzyme, and no "
            "measurement of squalene formation from FPP. Squalene synthase is also not a "
            "cytochrome P450, so the 'SS' enzyme label does not belong in a CYP "
            "reaction table."
        ),
        "locator": (
            "PDF p. 2 Introduction (main enzymes FPS, SS, SE, DS; Niu et al. reference "
            "25); p. 6 Discussion, pathway paragraph with reference 38 and Supplementary "
            "Fig. S5"
        ),
        "action": (
            "Do not count as a catalytic reaction. Route any claim to reference 38, and "
            "flag that squalene synthase is not a P450."
        ),
        "limitation": (
            "Reference 38 and Supplementary Fig. S5 are not in the local PDF. No "
            "catalytic data exist in this paper."
        ),
        "excerpt": EXCERPT_SS,
        "page": 6,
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
