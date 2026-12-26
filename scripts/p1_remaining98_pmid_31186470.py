"""Decisions for P1 remaining-98, PMID 31186470 (CYP96T / RbCYP96T, Rhodophiala bifida).

Evidence read from the local PDF: p.5 Results ('Characterization of the RbCYP96T
and RbN4OMT genes'), p.6 Results (gene expression), p.7-10 Discussion and
References. Full-text searches return zero occurrences of 'recombinant',
'assay' and 'enzyme activity'.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "31186470"

EXCERPT_CYP96T = (
    "The CYP96T enzyme catalyzes the transformation of 4′-O-methylnorbelladine to noroxomaritidine, lead-\n"
    "ing to the formation of noroxomaritidine derivatives, such as haemanthamine18 and montanine."
)
EXCERPT_CLONING = (
    "we succeeded\nto amplify a Rhodophiala cDNA sequence covering 384 bp (166 aa) of the putative R. bifida "
    "CYP96T sequence."
)

DECISIONS = {
    # 4'-O-methylnorbelladine -> noroxomaritidine
    "PCYP_EVT_0a354b03954e43e0": {
        "verdict": "SECONDARY",
        "basis": (
            "This paper is a plant regeneration and gene-cloning study of Rhodophiala bifida, "
            "working on bulb induction in vitro and the identification of two candidate genes "
            "for the amaryllid alkaloid pathway. CYP96T appears only as background: the "
            "statement that CYP96T catalyses the transformation of 4'-O-methylnorbelladine to "
            "noroxomaritidine carries reference 18, that is the Narcissus pseudonarcissus "
            "characterisation. What the paper itself contributes is a partial cDNA: 384 bp "
            "covering 166 amino acids of a putative R. bifida CYP96T, named RbCYP96T, at 85% "
            "nucleotide and 84% protein identity to the Pseudonarcissus CYP96T, plus expression "
            "analysis. There is no heterologous expression, no enzyme assay and no product "
            "detection: a full-text search returns zero occurrences of 'recombinant', 'assay' "
            "and 'enzyme activity'. The catalytic reaction is therefore inherited from the "
            "cited Narcissus work, not demonstrated here."
        ),
        "locator": (
            "PDF p. 5 Results, 'Characterization of the RbCYP96T and RbN4OMT genes', the "
            "CYP96T functional statement with reference 18 and the partial 384 bp RbCYP96T "
            "cDNA; p. 6 Results, 'RbCYP96T and RbN4OMT gene expression in R. bifida'; p. 7-9 "
            "Discussion on the amaryllid alkaloid pathway; p. 10 References, reference 18"
        ),
        "action": (
            "Do not count as a catalytic reaction. This paper may be retained as the source "
            "for the RbCYP96T partial sequence (GenBank MH765576) and for the expression "
            "pattern of the gene in R. bifida bulbs, but the enzymatic step must be sourced "
            "to reference 18, the Narcissus CYP96T1 characterisation."
        ),
        "limitation": (
            "The clone is only a partial cDNA covering 25% of the 3' part of the "
            "Pseudonarcissus CYP96T1 coding sequence, and the gene has no functional "
            "validation in this paper. Online Resource Supplementary Figs. S1-S2 are cited "
            "but not present in the local PDF."
        ),
        "excerpt": EXCERPT_CYP96T,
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
