"""Decisions for P1 remaining-98, PMID 24108213 (CYP71D351 / T16H2, C. roseus).

Evidence read from the local PDF: p.3 Results ('CYP71D351 Catalyzes the
16-Hydroxylation of Tabersonine', yeast expression, LC-MS/GC-MS, NMR
assignment), p.3-4 Results (kinetic parameters), p.4 Results (substrate
specificity, Fig. 2A-2B), p.5 Results (transcript distribution).
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "24108213"

EXCERPT_YEAST = (
    "While microsomes\nof the control yeast strain (carrying the empty expression\nvector) did not "
    "metabolize tabersonine, liquid chro-\nmatography (LC)-mass spectrometry (MS) and gas\n"
    "chromatography-MS analyses revealed that microsomes\nof both strains expressing the P450s could "
    "convert tab-\nersonine into a more hydrophilic compound displaying\na retention time and a "
    "mass-to-charge ratio consistent with\nhydroxylated tabersonine"
)
EXCERPT_NADPH = (
    "No enzymatic products were observed when\nNADPH was omitted from the reactions, conﬁrming\nthat the "
    "hydroxylation occurred in a NADPH-dependent\nmanner"
)
EXCERPT_C16 = (
    "conﬁrmed the hydroxyl\ntransfer at the C16 position of the aromatic ring"
)
EXCERPT_CONCLUSION = (
    "All these results demonstrate that CYP71D351 catalyzes\nthe 16-hydroxylation of tabersonine"
)

DECISIONS = {
    # tabersonine -> 16-hydroxytabersonine
    "PCYP_EVT_7d63aff8ed8537f8": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed experimentally. CYP71D351 and the previously cloned "
            "CYP71D12 were each expressed in the Saccharomyces cerevisiae WAT11 strain, which "
            "co-expresses the Arabidopsis NADPH P450 reductase, and microsomes from both "
            "strains converted tabersonine into a more hydrophilic product, while microsomes "
            "from the empty-vector control strain did not metabolize tabersonine (Fig. 2A). "
            "No product formed when NADPH was omitted, confirming NADPH dependence. The "
            "product from a large-scale reaction was purified and identified by 1H NMR, "
            "COSY, HSQC and HMBC as 16-hydroxytabersonine: the C-16 carbon shifted from "
            "delta 127.6 to 160.6 with C-15 and C-17 shifting upfield, and the HMBC "
            "correlations H-14 to C-12/C-16/C-18, H-15 to C-13/C-17 and H-17 to C-13/C-15 "
            "place the hydroxyl on C-16 (Fig. 2B). LC-MS selected ion monitoring at m/z 337 "
            "to 353 tracked substrate and product. Enzyme member, substrate, product, "
            "regiochemistry and direction are all established within this paper."
        ),
        "locator": (
            "PDF p. 3 Results, 'CYP71D351 Catalyzes the 16-Hydroxylation of Tabersonine' "
            "(yeast WAT11 expression, empty-vector control, NADPH dependence, NMR "
            "assignment); p. 3-4 Results, 'Enzyme Kinetic Parameters' (Km 70 +/- 20 nM, Vmax "
            "2.2 +/- 0.25 uM/min for CYP71D351 versus 350 +/- 100 nM for CYP71D12); p. 4 "
            "Results, 'Substrate Specificity Analysis', Table I and Fig. 2A-2B; p. 5 Results, "
            "transcript distribution of CYP71D351 and CYP71D12"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP71D351 with tabersonine as "
            "substrate and 16-hydroxytabersonine as product. Eligible for G6 review. Record "
            "the enzyme as T16H2 in the authors' nomenclature and note that CYP71D12 (T16H1) "
            "catalyses the same reaction, so this source supports both members."
        ),
        "limitation": (
            "The enzyme was assayed as yeast-expressed microsomal protein rather than "
            "purified enzyme. The kinetic parameters are apparent values from microsomal "
            "assays. Supplemental Figs. S1-S4 and Supplemental Tables S1 are cited but not "
            "present in the local PDF."
        ),
        "excerpt": EXCERPT_YEAST,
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
