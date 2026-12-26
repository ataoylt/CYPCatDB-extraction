"""Decisions for P1 remaining-98, PMID 34671091 (CYP725A / T5aOH, Taxus yunnanensis).

Evidence read from the local PDF: p.1 title and Abstract, p.4 Results
('All of the hydroxylases involved in Taxol biosynthesis belong to CYP450s',
Fig. 3a-c gene clusters), p.5 Results and Conclusions, p.7 Methods
('Identification of genes related to the Taxol pathway in T. yunnanensis').
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "34671091"

EXCERPT_CHARACTERIZED = (
    "The CYP450s responsible for hydroxylation at the\nC-2, C-5, C-7, C-10, C-13 and C-2ʹ positions have been char-\nacterized in Taxus8,24–28"
)
EXCERPT_METHODS = (
    "The \ngenes related to the Taxol pathway in T. yunnanensis were obtained by BLAST\nbased on the reported Taxol pathway genes (GGPPS, TXS, T5αOH, T10βOH, T2αOH, T7βOH, T13αOH, TAT, DBAT, TBT, BAPT and DBTNBT)"
)
EXCERPT_CLUSTER = (
    "We suspect that \nthese genes may participate in the production of Taxol."
)

DECISIONS = {
    # taxadiene -> taxadien-5alpha-ol
    "PCYP_EVT_0ee6a5ac2cac3b1a": {
        "verdict": "SECONDARY",
        "basis": (
            "This paper reports the chromosome-level genome assembly and annotation of Taxus "
            "yunnanensis together with phylogenomic and transcriptomic analyses. It contains no "
            "enzyme assay at all: there is no occurrence of 'recombinant', 'assay', 'enzyme "
            "activity' or 'in vitro' anywhere in the text, and no heterologous expression of a "
            "cytochrome P450 is performed. The taxoid 5alpha-hydroxylase T5aOH, a CYP725A "
            "sub-family member, is treated as an already characterized Taxol pathway gene that "
            "the authors locate in the new genome: the C-5 hydroxylase is stated to have been "
            "'characterized in Taxus' with references 8 and 24-28, the Methods retrieve the "
            "pathway genes by BLAST against the 'reported Taxol pathway genes', and the paper "
            "reports the physical location of T5aOH copies on chromosome 12, their co-expression "
            "with other hydroxylases in bark, and the co-localisation of TXS and T5aOH in "
            "sub-cluster II. The identity of the enzyme and the fact of its C-5 hydroxylation "
            "activity are inherited from earlier publications, not demonstrated here."
        ),
        "locator": (
            "PDF p. 1 title and Abstract; p. 4 Results, 'The CYP450s responsible for "
            "hydroxylation at the C-2, C-5, C-7, C-10, C-13 and C-2 positions have been "
            "characterized in Taxus 8,24-28', Fig. 3a-b and Fig. 3c gene-cluster map; p. 5 "
            "Results, 'We suspect that these genes may participate in the production of Taxol' "
            "and the Conclusions; p. 7 Methods, 'Identification of genes related to the Taxol "
            "pathway in T. yunnanensis'"
        ),
        "action": (
            "Do not count as a catalytic reaction from this paper. Route the reaction to the "
            "primary functional characterisation of the taxoid 5alpha-hydroxylase cited in "
            "references 8 and 24-28. This paper remains a valid source for the genomic "
            "context, the CYP725A gene family expansion in Taxus and the chromosomal "
            "organisation of the Taxol gene cluster, which are genuine contributions but are "
            "annotation-level rather than catalytic evidence."
        ),
        "limitation": (
            "The paper provides only sequence annotation, phylogenetic placement and "
            "expression correlation. The 12 uncharacterised CYP725 genes of sub-cluster I that "
            "the authors nominate as candidates are explicitly presented as suspicions, and "
            "the T5aOH activity is credited to prior studies without any data in this paper."
        ),
        "excerpt": EXCERPT_CHARACTERIZED,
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
