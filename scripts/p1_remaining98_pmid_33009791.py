"""Decisions for P1 remaining-98, PMID 33009791 (CYP716A261, Conyza blinii).

Evidence read from the local PDF: p.2 Introduction and Fig. 1 pathway scheme,
p.3 Methods, p.8-9 Results (in vitro microsomal activity, Fig. 4a-d; in vivo
yeast co-expression, Fig. 5), p.9-10 Results and Discussion, p.10-11 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "33009791"

EXCERPT_INVITRO = (
    "(c and d) The HPLC chromatograms of the oleanolic acid (11.30 min) production from the reaction of microsomes with\n"
    "CbCPR-pESCURA-CbCYP716A261 with β-amyrin."
)
EXCERPT_INVIVO = (
    "Fig. 5. In vivo production of oleanolic acid in transgenic yeast co-expressing CbβAS, CbCPR and CbCYP716A261."
)
EXCERPT_CONFIRM = (
    "The results confirm that CbCYP716A261 is a β-amyrin\n28-hydroxylase."
)

DECISIONS = {
    # beta-amyrin -> oleanolic acid
    "PCYP_EVT_b3ee130d46c6bb85": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed in two independent expression systems. In vitro, "
            "microsomes of yeast expressing CbCPR and CbCYP716A261 converted beta-amyrin to "
            "oleanolic acid, resolved by HPLC with the oleanolic acid peak at 11.30 min "
            "against the authentic standard, while microsomes carrying the empty pESC-URA "
            "vector gave no such peak (Fig. 4a-d). In vivo, transgenic yeast co-expressing "
            "CbβAS, CbCPR and CbCYP716A261 produced oleanolic acid, with the empty-vector "
            "strain and the single-gene strains lacking the peak (Fig. 5). The enzyme was "
            "selected by transcript-based analysis of MeJA-treated C. blinii and phylogenetic "
            "analysis, and the paper concludes that CbCYP716A261 is a beta-amyrin "
            "28-hydroxylase. Enzyme member, substrate, product, position of oxidation and "
            "direction are all established within this paper."
        ),
        "locator": (
            "PDF p. 2 Introduction with Fig. 1, the proposed conyzasaponin pathway in which "
            "CbCYP716A261 acts on beta-amyrin; p. 3 Experimental, yeast host INVSc1 with "
            "pESC-URA, beta-amyrin and oleanolic acid standards, NADPH; p. 8-9 Results, "
            "Fig. 4a-d in vitro microsomal activity with the empty-vector control and the "
            "oleanolic acid peak at 11.30 min; p. 9 Fig. 5 in vivo yeast co-expression "
            "series; p. 9-10 Discussion"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CbCYP716A261 (CYP716A261) "
            "with beta-amyrin as substrate and oleanolic acid as product. Eligible for G6 "
            "review. Record the C-28 oxidation position and note that the enzyme was assayed "
            "heterologously in yeast rather than in C. blinii."
        ),
        "limitation": (
            "The enzyme was assayed in yeast microsomes and in transgenic yeast, not in the "
            "native plant. Product identification rests on HPLC retention time against an "
            "oleanolic acid standard rather than on isolation and NMR, and the paper reports "
            "no kinetic constants for the reaction."
        ),
        "excerpt": EXCERPT_INVITRO,
        "page": 9,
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
