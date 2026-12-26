"""Decisions for P1 remaining-98, PMID 41479538 (CYP71AJ49, Peucedanum praeruptorum).

Evidence read from the local PDF: p.1 title and Abstract, p.2-3 Introduction and
Materials and Methods (cloning and Agrobacterium-mediated overexpression in
Arabidopsis thaliana, PEG drought treatment, transcriptome sequencing, UPLC
quantification of coumarins), p.4-11 Results on drought tolerance, p.11-12
Results on coumarin content, p.13 Discussion with the psoralen synthase
hypothesis, p.14 Conclusion, p.15 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41479538"

EXCERPT_QUOTE = (
    "This suggests that\nthe psoralen synthase encoded by CYP71AJ49 may catalyze a key step\nin the bergapten biosynthesis pathway."
)
EXCERPT_METHYL = (
    "For instance, Munakata et al.\n(2016) reported that bergapten biosynthesis often involves O-\nmethylation of psoralen."
)
EXCERPT_ABSTRACT = (
    "Furthermore, CYP7IAJ49 also signiﬁcantly promoted the accumulation of bergapten (52.42%) in Arabidopsis thaliana."
)

DECISIONS = {
    # psoralen -> bergapten
    "PCYP_EVT_62ef860cb702e856": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The paper is an overexpression and transcriptome study with no catalytic "
            "experiment. A full-text search returns zero occurrences of 'enzyme activity', "
            "'in vitro', 'assay', 'purified' and 'microsomal', and no enzyme preparation is "
            "made; the only heterologous system is Agrobacterium-mediated overexpression of "
            "CYP71AJ49 in Arabidopsis thaliana with UPLC quantification of coumarin content. "
            "The preserved quote is itself explicitly tentative, stating that the psoralen "
            "synthase encoded by CYP71AJ49 'may catalyze a key step in the bergapten "
            "biosynthesis pathway'. The reaction itself is also wrong for a cytochrome P450: "
            "the same passage notes, citing Munakata et al. 2016, that bergapten biosynthesis "
            "involves O-methylation of psoralen, so psoralen to bergapten requires a methyl "
            "transferase for the methoxy group, not a P450. The observed 52.42 per cent "
            "increase in bergapten in the transgenic plants is a correlation between "
            "transgene expression and metabolite accumulation, which is not catalytic "
            "evidence and does not identify the enzymatic step. Enzyme class, reaction and "
            "evidence type are therefore all wrong for this source."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, 'CYP71AJ49 was isolated and cloned from Peucedanum "
            "praeruptorum Dunn, and heterologously overexpressed in Arabidopsis thaliana' and "
            "'CYP7IAJ49 also significantly promoted the accumulation of bergapten (52.42%)'; "
            "p. 2-3 Introduction and Materials and Methods; p. 4-11 Results on drought "
            "tolerance and the transcriptome; p. 11-12 Results on coumarin content by UPLC; "
            "p. 13 Discussion, the psoralen synthase hypothesis and the O-methylation "
            "statement; p. 14 Conclusion; p. 15 References"
        ),
        "action": (
            "Reject this pairing. Re-route the psoralen to bergapten conversion to a "
            "methyltransferase characterisation, and route any CYP71AJ49 hydroxylation claim "
            "to a source with an actual enzyme assay. Flag the enzyme-reaction class error "
            "explicitly, since the recorded step is an O-methylation that a cytochrome P450 "
            "cannot perform. The paper's genuine contributions, the drought-tolerance "
            "phenotype of CYP71AJ49-overexpressing Arabidopsis and the increased bergapten "
            "accumulation, should be retained as phenotype-level evidence in their own right."
        ),
        "limitation": (
            "There is no substrate addition, no product detection in an enzyme system and no "
            "kinetic data. The bergapten increase is measured in whole transgenic plants, so "
            "the enzymatic step responsible is not resolved, and the authors present their "
            "own reading of the enzyme role in explicitly hedged terms."
        ),
        "excerpt": EXCERPT_QUOTE,
        "page": 13,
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
