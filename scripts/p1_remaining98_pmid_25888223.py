"""Decisions for P1 remaining-98, PMID 25888223 (CYP716A47-LIKE, E. senticosus).

Evidence read from the local PDF: p.4 Results (CYP family annotation, MeJA
qPCR, phylogenetic comparison to CYP716A47), p.5 Results (candidate
assignment), p.9-10 Results and Discussion, p.12 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "25888223"

EXCERPT_HOMOLOGY = (
    "CYP-17 is similar to P. ginseng CYP716A47,\nwhich is dammarenediol 12-hydroxylase [24] "
    "(Han et al.\n2011). The deduced amino acid sequence of CYP-17 is\n49% homologous to "
    "CYP716A47."
)
EXCERPT_UPREG = (
    "Three sequences of putative CYPs (CYP-3,\nCYP-17, and CYP-18) were clearly up-regulated by\nMeJA at "
    "least more than 2-fold (Figure 5)."
)

DECISIONS = {
    # dammarenediol-II -> protopanaxadiol
    "PCYP_EVT_e5e8de85d3fc57ff": {
        "verdict": "SECONDARY",
        "basis": (
            "This is a transcriptome and gene-family study of Eleutherococcus senticosus. "
            "CYP716A47 appears only as the reference point for a phylogenetic and homology "
            "comparison: the authors note that their candidate sequence CYP-17 is similar to "
            "P. ginseng CYP716A47, which is the dammarenediol 12-hydroxylase, and that the "
            "deduced sequence is 49% homologous to CYP716A47. The experimental work in this "
            "paper is de novo transcriptome sequencing, annotation of 84 CYP contigs into 32 "
            "CYP families, MeJA elicitation with qPCR monitoring of 22 putative CYP genes, and "
            "phylogenetic analysis. No enzyme is expressed, no substrate is offered, no "
            "product is detected and no conversion is measured anywhere in the paper. The "
            "catalytic function of CYP716A47 is imported from reference 24, Han et al. 2011."
        ),
        "locator": (
            "PDF p. 4 Results, CYP family annotation and MeJA qPCR screening, and the "
            "phylogenetic comparison 'CYP-17 is similar to P. ginseng CYP716A47, which is "
            "dammarenediol 12-hydroxylase [24]'; p. 5 Results, candidate assignment for "
            "sapogenin formation; p. 9-10 Results and Discussion on the saponin biosynthetic "
            "scheme; p. 12 References, reference 24 = Han et al. 2011"
        ),
        "action": (
            "Do not count as a catalytic reaction. This paper may be retained as the source "
            "for the E. senticosus CYP gene annotations and for the candidate assignment of "
            "CYP-17 as a CYP716A47-like member, but the enzymatic step must be sourced to "
            "Han et al. 2011, which characterised CYP716A47."
        ),
        "limitation": (
            "No catalytic data exist in this paper. Additional files 2-3, Figures 5-6 and the "
            "transcriptome tables are cited but not present in the local PDF. The enzyme "
            "label of the event is a '-LIKE' placeholder for a candidate gene rather than a "
            "characterised member."
        ),
        "excerpt": EXCERPT_HOMOLOGY,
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
