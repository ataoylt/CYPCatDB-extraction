"""Decisions for P1 remaining-98, PMID 32357188 (CYP716A48, Olea europaea).

Evidence read from the local PDF: p.4 Fig. 1 caption and Methods
(GC/QTOF-MS), p.5 Results Section 3.1 'Characterization of new BAS and CYP716A
enzymes', p.6 Results Section 3.1 conclusion and Section 3.3, p.7 Results
(Fig. 2 caption), p.10 S2 Fig sequence list.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "32357188"

EXCERPT_RESULT = (
    "Thus, GhBAS is a monofunctional BAS that cyclises 2,3-oxidos-\nqualene to β-amyrin, while "
    "CYP716A147 and CYP716A48 are C-28 oxidases that oxidise β-\namyrin to oleanolic acid via erythrodiol "
    "and oleanolic aldehyde intermediates."
)
EXCERPT_FIG1 = (
    "(e-h) Mass spectra of erythrodiol and oleanolic acid peaks from the CYP716A strains matched to standards."
)
EXCERPT_METHODS = (
    "The selected genes were functionally characterised in yeast. GhBAS was expressed alone, while CYP716A48 and "
    "CYP716A147 were co-expressed with GgBAS \nand ATR2, a CPR from Arabidopsis thaliana."
)

DECISIONS = {
    # beta-amyrin -> erythrodiol
    "PCYP_EVT_a0a90907ae1bbb13": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed experimentally. CYP716A48 from Olea europaea was "
            "co-expressed with the beta-amyrin synthase GgBAS and the Arabidopsis CPR ATR2 in "
            "Saccharomyces cerevisiae, and GC/QTOF-MS of the culture extracts showed "
            "erythrodiol and oleanolic acid peaks whose mass spectra matched the "
            "erythrodiol and oleanolic acid standards (Fig. 1), against the empty-vector and "
            "GgBAS-only control strains. The paper states explicitly that CYP716A147 and "
            "CYP716A48 are C-28 oxidases that oxidise beta-amyrin to oleanolic acid via "
            "erythrodiol and oleanolic aldehyde intermediates, so the erythrodiol step, which "
            "is the first C-28 oxidation of beta-amyrin, is attributed to this enzyme. Enzyme "
            "member, substrate, product and direction are therefore established within this "
            "paper."
        ),
        "locator": (
            "PDF p. 4 Fig. 1 caption (GC/QTOF-MS confirmation of beta-amyrin production by GhBAS "
            "and oleanolic acid production by CYP716A147 and CYP716A48; mass spectra of "
            "erythrodiol and oleanolic acid peaks matched to standards) and Methods, "
            "triterpene extraction and GC/QTOF-MS analysis; p. 5 Results, Section 3.1 "
            "'Characterization of new BAS and CYP716A enzymes'; p. 6 Results, Section 3.1 "
            "conclusion and Section 3.3 'Strain expressing CYP716AL1 produces the highest "
            "titre of oleanolic acid'; p. 7 Fig. 2 caption"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP716A48 with beta-amyrin as "
            "substrate and erythrodiol as product. Eligible for G6 review. Record that "
            "erythrodiol is an intermediate on the way to oleanolic acid and that the paper "
            "does not isolate erythrodiol or resolve its C-28 position analytically beyond the "
            "phylogenetic and standard-matching evidence."
        ),
        "limitation": (
            "The enzyme was assayed heterologously in yeast rather than in Olea europaea, and "
            "the beta-amyrin substrate was generated in the same cell by GgBAS rather than "
            "supplied as a standard. Erythrodiol was identified by GC/QTOF-MS mass spectrum "
            "matching against a standard, without isolation and NMR confirmation, and the "
            "oleanolic aldehyde intermediate was only a predicted peak whose mass spectrum "
            "matched a previously reported one."
        ),
        "excerpt": EXCERPT_RESULT,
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
