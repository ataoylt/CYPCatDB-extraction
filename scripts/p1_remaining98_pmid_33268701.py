"""Decisions for P1 remaining-98, PMID 33268701 (CYP716A249, Polygala tenuifolia).

Evidence read from the local PDF: p.1 title and Abstract, p.1-2 Introduction,
p.2-3 Results, p.4 Methods (GC-MS and UHPLC-Q-Orbitrap HRMS conditions) and
Results (phylogeny, Fig. 3), p.5 Results (Fig. 5 GC-MS of beta-amyrin),
p.6 Results (yeast strain construction, beta-amyrin detection, Fig. 6),
p.6-7 Results and Discussion (oleanolic acid detection).
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "33268701"

EXCERPT_GCMS = (
    "The total ion chromatogram revealed that strain R-BE-20 has a clear\npeak at a retention time of "
    "26.010 min, and strain R-BPE-20\nhas a peak at a retention time of 26.149 min, but strain W303a\nwas not "
    "detected"
)
EXCERPT_HRMS = (
    "Fig. 6. Extracted Ion Chromatogram and Mass Spectra by UHPLC-Q-\nOrbitrap HRMS in Positive Ion Mode\nA: "
    "Extracted ion chromatogram of OA; B: Extracted ion chromatogram of\nR-BPE-20; C: Extracted ion chromatogram of "
    "W303a; D: Mass spectra of OA; \nE: Mass spectra of R-BPE-20."
)
EXCERPT_C28 = (
    "was suspected to oxidize the C-28 position of β-amyrin to\nform OA in the biosynthesis pathway of polygala "
    "saponins."
)

DECISIONS = {
    # beta-amyrin -> oleanolic acid
    "PCYP_EVT_687b138be698f6d1": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed experimentally with a proper control. A yeast strain "
            "R-BE-20 expressing the Glycyrrhiza glabra beta-amyrin synthase and with ERG20 "
            "overexpressed produced beta-amyrin, confirmed by GC-MS with the mass "
            "fragmentation pattern identical to the beta-amyrin trimethylsilyl ether and no "
            "corresponding peak in the parental strain W303a (Fig. 5). Strain R-BPE-20, "
            "additionally expressing CYP716A249 of Polygala tenuifolia together with the Lotus "
            "japonicus CPR, then produced oleanolic acid, detected by UHPLC-Q-Orbitrap HRMS in "
            "positive ion mode with the extracted ion chromatogram and mass spectrum matching "
            "the oleanolic acid standard and absent from W303a (Fig. 6). The enzyme was "
            "identified by phylogeny within the C-28 oxidase group of the CYP716 family and its "
            "expression profiled by qRT-PCR across tissues and growth periods. Enzyme member, "
            "substrate, product and direction are established within this paper."
        ),
        "locator": (
            "PDF p. 1 Abstract and p. 1-2 Introduction; p. 4 Methods, 'Detection of "
            "beta-Amyrin by GC-MS' and 'Metabolite OA Extraction for UHPLC-Q-Orbitrap HRMS'; "
            "p. 5 Results, phylogenetic analysis and Fig. 5 GC-MS of beta-amyrin in R-BE-20 "
            "and R-BPE-20 against W303a; p. 6 Results, construction of strains R-BE-20 and "
            "R-BPE-20, the C-28 oxidase conclusion and Fig. 6 UHPLC-Q-Orbitrap HRMS of "
            "oleanolic acid; p. 6-7 Discussion"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP716A249 with beta-amyrin as "
            "substrate and oleanolic acid as product. Eligible for G6 review. Record the C-28 "
            "oxidation position. Note that the C-28 designation is presented as a "
            "phylogenetic-supported inference followed by the yeast co-expression result, so "
            "the position is consistent but the paper's own wording is 'suspected to oxidize "
            "the C-28 position'."
        ),
        "limitation": (
            "The enzyme was assayed in recombinant yeast rather than in P. tenuifolia, and "
            "the two-step construction means the beta-amyrin substrate is generated in the "
            "same cell rather than supplied as a standard. The oleanolic acid assignment rests "
            "on UHPLC-Q-Orbitrap HRMS against the standard, without isolation and NMR."
        ),
        "excerpt": EXCERPT_HRMS,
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
