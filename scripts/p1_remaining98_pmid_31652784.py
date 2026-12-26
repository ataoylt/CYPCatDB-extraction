"""Decisions for P1 remaining-98, PMID 31652784 (CYP701B1, Physcomitrella patens).

Evidence read from the local PDF: p.1 title and Abstract, p.4 Introduction
(CYP701B1 mentioned as a hypothesised candidate) and p.4 Section 2.1
(construction of the transgenic lines) and 2.2 Metabolite Profiling, p.5-6
Results (arteannuin B and artemisinin quantification, endogenous P. patens
hydroxylases), p.9 Methods 3.5 UPLC-MRM-MS analysis, p.13 References 31-32.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "31652784"

EXCERPT_CANDIDATE = (
    "CYP701B1 may\ntherefore be a likely candidate for catalysing the conversion of amorpha-4,11-diene into artemisinic\n"
    "acid in P. patens."
)
EXCERPT_ENTKAURENE = (
    "by an ent-kaurene oxidase (CYP701B1) through three successive oxidations [31,32]."
)
EXCERPT_ENDOGENOUS = (
    "However, in addition, endogenous P. patens \nhydroxylases and ALDH1 eﬃciently catalyse the formation of artemisinic acid, hence contributing to \n"
    "higher accumulation of arteannuin B than artemisinin (Table 1)."
)

DECISIONS = {
    # amorpha-4,11-diene -> artemisinic acid
    "PCYP_EVT_28c8396dfb223569": {
        "verdict": "UNRESOLVED",
        "basis": (
            "CYP701B1 appears exactly once in the body of this paper, in the Introduction, "
            "and only as an explicitly hypothetical candidate: because a moss ent-kaurene "
            "oxidase (CYP701B1) performs three successive oxidations, CYP701B1 'may therefore "
            "be a likely candidate for catalysing the conversion of amorpha-4,11-diene into "
            "artemisinic acid in P. patens'. No CYP701B1 sequence was cloned, no construct was "
            "made, no enzyme was assayed, and no CYP701B1 protein appears in any of the five "
            "transgenic Physcomitrella patens lines, which express ADS, CYP71AV1, ADH1, DBR2 "
            "and ALDH1. The conversion that the paper actually measures is attributed to the "
            "endogenous P. patens hydroxylases and ALDH1, and the quantified products are "
            "arteannuin B and artemisinin rather than artemisinic acid, which the paper notes "
            "was photo-chemically converted and not detected. The supporting references 31 and "
            "32 characterise the moss ent-kaurene oxidase activity of CYP701B1 on ent-kaurene, "
            "not the oxidation of amorpha-4,11-diene. The reaction therefore remains a "
            "pathway prediction with no experimental closure in this paper."
        ),
        "locator": (
            "PDF p. 4 Introduction, the sentence 'CYP701B1 may therefore be a likely candidate "
            "for catalysing the conversion of amorpha-4,11-diene into artemisinic acid in P. "
            "patens'; p. 4 Section 2.1 construction of the transgenic P. patens lines (ADS, "
            "CYP71AV1, ADH1, DBR2, ALDH1); p. 5 Results and Fig. 1 UPLC-MRM-MS of arteannuin B "
            "and artemisinin; p. 6 Results, attribution of artemisinic acid formation to the "
            "endogenous P. patens hydroxylases and ALDH1, and Table 1; p. 9 Methods 3.5 "
            "UPLC-MRM-MS analysis; p. 13 References 31 and 32"
        ),
        "action": (
            "Do not record as a catalytic reaction from this paper. The reaction is a "
            "prediction in the Discussion/Introduction and is not experimentally supported "
            "here. Keep the event in the pending layer with the recorded quote and route it "
            "for identification of a primary source, either the moss ent-kaurene oxidase "
            "papers of references 31 and 32 if they actually test amorpha-4,11-diene, or a "
            "dedicated functional study of the P. patens CYP701B1. Do not infer the enzyme "
            "identity from the observed endogenous hydroxylation activity."
        ),
        "limitation": (
            "The only basis for the assignment is an analogy between the moss ent-kaurene "
            "oxidase activity of CYP701B1 and an uncharacterised oxidative step. The paper "
            "itself lists other possible candidate enzymes, including the numerous "
            "cytochrome P450s, ferrodoxin mono-oxygenases and other oxidoreductases encoded "
            "by the P. patens genome, so the enzyme attribution is not even the paper's own "
            "conclusion."
        ),
        "excerpt": EXCERPT_CANDIDATE,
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
