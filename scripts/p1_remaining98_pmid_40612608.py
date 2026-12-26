"""Decisions for P1 remaining-98, PMID 40612608 (CYP71D55, Hedyotis diffusa).

Evidence read from the local PDF: p.1 title and Abstract, p.2 Introduction and
Conclusions summary, p.9 Results on the CYP71 gene cluster and Fig. 7D heat map,
p.10 Results with the expression-correlation screen and the bootstrap consensus
gene tree, p.11 Results with Fig. 7G homology and the three candidate genes,
p.13 Discussion with the CYP71D55 literature citations and the hypothesis for
Hd_18118 and Hd_18119, and the Conclusions.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40612608"

EXCERPT_SCREEN = (
    "Consequently, excluding CYP71AT96, we identiﬁed 18 genes with expression patterns similar to Deacetyl asperulosidic "
    "acid methyl ester and Deacetyl asperulosidic acid, corresponding to two enzyme types: CYP71D55 and CYP71BE52 "
    "(Supplementary Table S14)."
)
EXCERPT_KNOWN = (
    "CYP71D55 is known to catalyze the hydroxylation of sesquiterpenes, speciﬁcally converting valencene to nootkatol "
    "(Park et al., 2022)."
)
EXCERPT_HYPOTHESIS = (
    "This suggests that in Hd, Hd_18118 and Hd_18119 may have functions similar to CYP71D55, catalyzing the production of "
    "Deacetyl asperlosidic acid and Deacetyl asperulosidic acid methyl ester (Figure 7H)."
)
EXCERPT_ABSTRACT = (
    "Three candidate genes—LAMT, OAT, and CYP71—were implicated in iridoid post-modiﬁcation processes."
)

DECISIONS = {
    # Deacetyl asperulosidic acid -> Deacetyl asperulosidic acid methyl ester
    "PCYP_EVT_42cd542f6795aa1d": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The paper contains no catalytic assay of any kind: 'in vitro', 'recombinant', "
            "'assay', 'purified', 'microsomal', 'heterologous' and 'E. coli' do not occur in "
            "the text, and no enzyme is expressed or tested. The preserved quote is from the "
            "Results and reports a co-expression screen in which 18 genes showed expression "
            "patterns similar to the two iridoid esters, which the authors then classify as "
            "two enzyme types, CYP71D55 and CYP71BE52; this is a correlation between "
            "transcript abundance and metabolite abundance, not a reaction. The Discussion "
            "then states that the characterised function of CYP71D55 is the hydroxylation of "
            "sesquiterpenes, the conversion of valencene to nootkatol, citing Park et al. 2022, "
            "Takahashi et al. 2007 and Wenger et al. 2019, and only hypothesises that the two "
            "Hedyotis homologues Hd_18118 and Hd_18119 may have similar functions. The pairing "
            "is also wrong on enzyme grounds: the methyl-ester formation from the iridoid "
            "acid is attributed in this paper to the loganate 8-O-methyltransferase LAMT, "
            "which the Abstract lists as one of the three iridoid post-modification "
            "candidates alongside OAT and the CYP71 members, and a cytochrome P450 cannot "
            "perform that methyl esterification. The recorded enzyme, substrate and product "
            "combination is therefore materially misattributed."
        ),
        "locator": (
            "PDF p. 1 title and Abstract ('Three candidate genes-LAMT, OAT, and CYP71-were "
            "implicated in iridoid post-modification processes'); p. 2 Introduction and "
            "Conclusions; p. 9 Results, the CYP71 gene cluster and the Fig. 7D expression heat "
            "map; p. 10 Results, the expression-correlation screen and the bootstrap consensus "
            "gene tree; p. 11 Results, Fig. 7G homology of Hd_18118 and Hd_18119 with CYP71D55 "
            "and the identification of one LAMT and two CYP71D55 genes; p. 13 Discussion, the "
            "CYP71D55 valencene to nootkatol citations and the hypothesis for Hd_18118 and "
            "Hd_18119, and the Conclusions"
        ),
        "action": (
            "Reject this pairing. Re-route the methyl esterification to the LAMT candidate "
            "Hd_18862 for a primary methyltransferase characterisation, and re-route the "
            "CYP71 hydroxylation step to the primary CYP71D55 literature already cited here. "
            "Record that the paper's own annotation assigns the methyl ester formation to "
            "LAMT rather than to a CYP71 member, and keep the paper's genuine contribution, "
            "which is the T2T genome and the two predicted CYP71D55 homologues Hd_18118 and "
            "Hd_18119, as hypothesis-level annotation rather than as catalytic evidence."
        ),
        "limitation": (
            "The paper is a genome and multi-omics resource. All pathway assignments for "
            "Hedyotis diffusa are based on phylogeny, sequence homology and tissue expression "
            "correlation, and the authors state their conclusions in explicitly hedged form, "
            "for example that Hd_18118 and Hd_18119 'may have functions similar to CYP71D55'."
        ),
        "excerpt": EXCERPT_SCREEN,
        "page": 10,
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
