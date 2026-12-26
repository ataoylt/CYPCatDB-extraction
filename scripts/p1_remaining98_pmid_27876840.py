"""Decisions for P1 remaining-98, PMID 27876840 (CYP72A154-LIKE, Panax quinquefolium).

Evidence read from the local PDF: p.5 Results (RNA-seq, DEG analysis, P450
selection, phylogenetic analysis against CYP72A154 and CYP88D6), p.7 Results
(known P450 compendium with reference numbers), p.10-11 Results and Discussion,
p.12-14 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "27876840"

EXCERPT_PHYLO = (
    'Phylogenetic analysis also found that the obtained full-length of c52011_g1 was close to CYP72A154, \na β\u200b-amyrin 30-oxidase from G. uralensis35.\nPhylogenetic analysis showed the relationship of P. quinquefolium adventitious root G'
)
EXCERPT_COMPENDIUM = (
    "C-28 (CYP716A52v2, CYP716A12)9 and C-30 (CYP72A154)35."
)
EXCERPT_SELECTION = (
    "Our RNA-seq data revealed 7 CYP450s\n(c52011_g1, c48642_g1, c15743_g1, c39772_g1, c38567_g1, "
    "c35627_g1, c55422_g1) that likely involved in gin-\nsenoside biosynthesis."
)

DECISIONS = {
    # beta-amyrin -> 30-hydroxy-beta-amyrin
    "PCYP_EVT_27b3f25d847506ae": {
        "verdict": "SECONDARY",
        "basis": (
            "This is an RNA-seq and differential-expression study of methyl jasmonate-treated "
            "adventitious roots of Panax quinquefolium. The work identifies 72 unigenes mapped "
            "to the ginsenoside biosynthesis pathway, selects 7 CYP450 and 5 GT candidates, and "
            "places them phylogenetically. The functional statement for the event's enzyme comes "
            "from the P450 compendium paragraph, which lists the known positions oxidised on the "
            "triterpenoid backbone, including C-30 by CYP72A154 with reference 35, that is the "
            "glycyrrhiza C-30 oxidase paper. Nothing is assayed in this paper: no protein is "
            "expressed, no substrate is converted and no product is detected, so the "
            "beta-amyrin to 30-hydroxy-beta-amyrin conversion is a literature statement, and "
            "the relationship of this paper's own candidate c52011_g1 to that reaction is only "
            "a phylogenetic inference."
        ),
        "locator": (
            "PDF p. 5 Results, 'Analysis of genes involved in ginsenoside biosynthesis' and the "
            "selection of 7 CYP450 candidates, and the phylogenetic statement that "
            "c52011_g1 was close to CYP72A154, a beta-amyrin 30-oxidase from G. uralensis; "
            "p. 7 Results, the compendium of triterpene backbone oxidation positions with "
            "reference numbers including C-30 (CYP72A154); p. 10-11 Results and Discussion; "
            "p. 12-14 References"
        ),
        "action": (
            "Do not count as a catalytic reaction. This paper may be retained as the source "
            "for the P. quinquefolium CYP450 transcript candidates and for the phylogenetic "
            "placement of c52011_g1, which is a genuine contribution, but the enzymatic step "
            "must be sourced to the glycyrrhiza CYP72A154 paper cited as reference 35. The "
            "'-LIKE' enzyme label should be resolved to the candidate gene c52011_g1 in the "
            "annotation rather than treated as a characterised member."
        ),
        "limitation": (
            "No catalytic data exist in this paper. Fig. S3, Table 1 and Figs. 6-7 are cited "
            "but not present in the local PDF. The enzyme label of the event is a '-LIKE' "
            "placeholder for a candidate gene, and the reaction itself is a citation to "
            "another species."
        ),
        "excerpt": EXCERPT_PHYLO,
        "page": 5,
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
