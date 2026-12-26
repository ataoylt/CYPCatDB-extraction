"""Decisions for P1 remaining-98, PMID 36364054 (CYP71AJ1 / psoralen synthase, Ammi majus).

Evidence read from the local PDF: p.1 title and Abstract, p.2 Introduction,
p.3 Fig. 1 pathway legend and the umbelliferone production results, p.4-7 Results
on the prenyltransferase step, p.8 Results section 2.5 'The Psoralen Synthase
(PS) Step', p.9 Results with the N-terminal variants, the CPR2 co-expression and
the in vitro activity assays, p.10 Results and Conclusions, p.11-14 Materials and
Methods, p.15-16 Supplementary figure legends, p.18-20 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "36364054"

EXCERPT_QUOTE = (
    "PS is responsible for the conversion of marmesin to psoralen."
)
EXCERPT_NEGATIVE = (
    "Unfortunately, \nit was not possible to detect the product psoralen in any of the combinations tested."
)
EXCERPT_NEGATIVE2 = (
    "However, no psoralen was detected either \nusing soluble or insoluble fractions."
)
EXCERPT_ABSTRACT = (
    "Prenyltransferase, psoralen synthase, and marmesin synthase did not show any activity when expressed in E. coli."
)
EXCERPT_CYP71AJ1 = (
    "Actually, preliminary tests in a previous work [38] suggest that PS \nenzyme from Ammi majus (CYP71AJ1) was not successfully expressed in E. coli and in \n"
    "S. cerevisiae without any protein modiﬁcation."
)

DECISIONS = {
    # marmesin -> psoralen
    "PCYP_EVT_facdb3457fb5ea96": {
        "verdict": "NEGATIVE",
        "basis": (
            "This paper is a systematic attempt to produce furanocoumarins in Escherichia coli, "
            "and the psoralen synthase step is one of the steps it explicitly fails to achieve. "
            "The psoralen synthase from Ammi majus, which the paper identifies as the CYP450 "
            "CYP71AJ1 and which it confirms as 'responsible for the conversion of marmesin to "
            "psoralen', was codon-optimised and expressed in several constructs, in pRSFDuet-1 "
            "and pET28GST-LIC, with the N-terminal 37 residues replaced by MA, 8RP, 2C3 or a "
            "28-tag, and combined with the Arabidopsis CPR2 reductase and with the GroESL "
            "chaperones. The activity was then assayed in vitro on both soluble and insoluble "
            "protein fractions. The outcome is uniformly negative: 'it was not possible to "
            "detect the product psoralen in any of the combinations tested' and 'no psoralen was "
            "detected either using soluble or insoluble fractions'. The Abstract states the "
            "same, that prenyltransferase, psoralen synthase and marmesin synthase did not show "
            "any activity when expressed in E. coli. The paper attributes the failure to "
            "expression and solubility problems rather than to the chemistry, and cites Larbat "
            "et al. 2007, the primary characterisation, as the source of the activity. The "
            "reaction was tested under defined conditions here and the claimed conversion was "
            "not observed. Separately, the quote attached to this record in the ledger, which "
            "describes CYP71AZ18, CYP71AZ19 and CYP83F95 hydroxylating psoralen at C-5 and "
            "C-8, does not occur anywhere in this paper, so the record is additionally "
            "mis-linked to this source."
        ),
        "locator": (
            "PDF p. 1 title and Abstract ('Prenyltransferase, psoralen synthase, and marmesin "
            "synthase did not show any activity when expressed in E. coli'); p. 3 Fig. 1 legend; "
            "p. 8 Results section 2.5 'The Psoralen Synthase (PS) Step' with the statement "
            "'PS is responsible for the conversion of marmesin to psoralen' and the CYP71AJ1 "
            "identification; p. 9 Results, the N-terminal replacement variants, the CPR2 "
            "co-expression and the in vitro activity assays with soluble and insoluble "
            "fractions, and the two negative statements on psoralen detection; p. 10 Results "
            "and Conclusions; p. 15-16 Supplementary Figs. S14-S27"
        ),
        "action": (
            "Do not use this paper as support for the reaction. Re-route the event to Larbat et "
            "al. 2007, the primary molecular cloning and functional characterisation of "
            "psoralen synthase that this paper cites, and remove the mis-linked quote about "
            "CYP71AZ18, CYP71AZ19 and CYP83F95 from this record, since that sentence belongs to "
            "a different publication and those three enzymes do not appear in this article. "
            "Keep this paper in the corpus as a documented negative result and as evidence "
            "about the difficulty of expressing plant membrane P450s in E. coli."
        ),
        "limitation": (
            "The negative outcome is a host and expression failure rather than a chemical "
            "refutation, since the enzyme was largely present as insoluble inclusion bodies "
            "and the authors themselves note that the protein was visible in very high amounts "
            "but in the insoluble phase. The paper cannot exclude the reaction itself. It is "
            "also an MDPI review-style article whose conclusions are explicitly negative and "
            "should not be mined for positive evidence."
        ),
        "excerpt": EXCERPT_NEGATIVE,
        "page": 9,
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
