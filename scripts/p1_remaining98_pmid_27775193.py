"""Decisions for P1 remaining-98, PMID 27775193 (CYP93C, Glycyrrhiza uralensis).

Evidence read from the local PDF: p.1 Summary and Introduction, p.6 Results
(isoflavonoid gene cluster, synteny, Fig. 3), p.9 Results and Discussion. A
full-text search returns zero occurrences of 'recombinant', 'microsom' and
'2-hydroxyisoflavanone', and one occurrence of 'assay'.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "27775193"

EXCERPT_CLUSTER = (
    "We also observed genes putatively encoding\nCYP93C 2-hydroxyisoﬂavanone synthase "
    "(EC:1.14.13.136),\n2,7,40-trihydroxyisoﬂavanone 40-O-methyltransferase/isoﬂa-\nvone "
    "40-O-methyltransferase (EC:2.1.1.212 2.1.1.46) and\nisoﬂavone-7-O-methyltransferase"
)
EXCERPT_SUMMARY = (
    "We observed that three genes involved in isoﬂavonoid biosynthesis,\nnamely, "
    "2-hydroxyisoﬂavanone synthase (CYP93C), 2,7,40-trihydroxyisoﬂavanone "
    "40-O-methyltransferase/isofla-\nvone 40-O-methyltransferase (HI4OMT) and "
    "isoﬂavone-7-O-methyltransferase (7-IOMT) formed a cluster\non the scaffold of the "
    "liquorice genome"
)

DECISIONS = {
    # 2,7,4'-trihydroxyisoflavanone -> 2-hydroxyisoflavanone
    "PCYP_EVT_83c2cfba199468cb": {
        "verdict": "SECONDARY",
        "basis": (
            "This is a whole-genome sequencing and annotation paper for liquorice, "
            "Glycyrrhiza uralensis. CYP93C appears only as a genome annotation: the gene was "
            "assigned by KAAS/KEGG as the 2-hydroxyisoflavanone synthase EC 1.14.13.136 and "
            "is placed in an isoflavonoid gene cluster with HI4OMT and 7-IOMT on scaffold "
            "Scaffold00721, with conserved microsynteny to Medicago truncatula chromosome 4 "
            "and Cicer arietinum chromosome 6. The paper contains no heterologous expression, "
            "no enzyme assay and no chromatographic product identification; a full-text "
            "search returns no occurrence of 'recombinant' or 'microsom', and the "
            "functional description of the three enzymes is presented as the KEGG annotation "
            "of a pathway whose catalytic steps are the ones cited from the literature. The "
            "catalytic conversion is therefore borrowed from prior characterisation, not "
            "shown here."
        ),
        "locator": (
            "PDF p. 1 Summary ('three genes involved in isoflavonoid biosynthesis, namely, "
            "2-hydroxyisoflavanone synthase (CYP93C) ... formed a cluster on the scaffold of "
            "the liquorice genome'); p. 6 Results, 'Genes involved in isoflavonoid "
            "biosynthesis' with KAAS/KEGG annotation, EC 1.14.13.136, Table S13 and the "
            "Fig. 3 synteny block; p. 9 Results and Discussion on the glycyrrhizin "
            "pathway and P450/UGT gene families"
        ),
        "action": (
            "Do not count as a catalytic reaction. This paper may be retained as the source "
            "for the CYP93C gene sequence, genomic locus and cluster organisation in G. "
            "uralensis, which is a genuine contribution, but the enzymatic step must be "
            "sourced to the paper that actually characterised 2-hydroxyisoflavanone synthase "
            "activity."
        ),
        "limitation": (
            "No protein was expressed, no assay was performed and no product was detected in "
            "this paper. Table S13, Data S3-S4 and Figure S7 are cited but not present in the "
            "local PDF. The reaction itself is well established in the literature, but that "
            "literature is not this paper."
        ),
        "excerpt": EXCERPT_CLUSTER,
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
