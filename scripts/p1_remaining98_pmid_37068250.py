"""Decisions for P1 remaining-98, PMID 37068250 (CYP81AN15, Erythroxylum novogranatense).

Evidence read from the local PDF: p.1 Abstract and Introduction, p.2
Introduction and Fig. 1 pathway legend, p.4 Results 'Contrasting Active-Site
Architectures of Ecgonone Synthases in Cocaine and Hyoscyamine Biosynthesis',
Fig. 4A-C, p.5 Results and Fig. 4C/E captions, p.6 Results on EnMT4 and
Fig. 5C, p.8 Methods 'Functional Characterization of Mutated EnCYP81AN15 in
N. benthamiana' and 'In Vitro Characterization of Wild and Mutated AbCYP82M3
with MPOA'.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "37068250"

EXCERPT_QUOTE = (
    "The intermediate MPOA, produced by nonenzymatic Mannich condensation of N-methyl-Δ1-pyrrolinium and OGA, "
    "is oxidized to form tropane ring by CYP81AN15 and CYP82M3 in cocaine and hyoscyamine biosynthesis, respectively "
    "(Fig. 1) (17, 28)."
)
EXCERPT_METHODS = (
    "After 3\xa0d, \nAgrobacterium-infiltrated leaves were infiltrated with 500\xa0μM deuterated MPOA \n"
    "solution. The resulting leaves were harvested 1\xa0d later"
)
EXCERPT_FIG4C = (
    "(C) Product of tropinone catalyzed by wild-type EnCYP81AN15 or its mutants in N. benthamiana."
)
EXCERPT_MT4 = (
    "These results indicated that E216 and S153 perform critical roles in EnMT4 catalysis of methylecgonone formation."
)

DECISIONS = {
    # 4-(1-methyl-2-pyrrolidinyl)-3-oxobutanoic acid methyl ester -> methylecgonone
    "PCYP_EVT_1af17287497d09c3": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The enzyme member is right but the recorded product is not what this paper "
            "measures. The preserved quote itself only states that CYP81AN15 and CYP82M3 "
            "oxidise MPOA to form the tropane ring, with references 17 and 28. The actual "
            "assays in this paper feed deuterated MPOA to agroinfiltrated N. benthamiana "
            "leaves expressing wild-type or mutant EnCYP81AN15 and quantify the resulting "
            "deuterated tropinone, and Fig. 4C is captioned 'Product of tropinone catalyzed "
            "by wild-type EnCYP81AN15 or its mutants in N. benthamiana'. The product is "
            "therefore tropinone, the decarboxylated ring-closed intermediate, and not "
            "methylecgonone. Methylecgonone is made in this paper by a different enzyme: "
            "EnMT4, the ecgonone methyltransferase, which methylates ecgonone to give "
            "methylecgonone, as shown in Fig. 5C. The substrate is also misdescribed, since "
            "the paper uses the free acid MPOA, 4-(1-methyl-2-pyrrolidinyl)-3-oxobutanoic "
            "acid, not its methyl ester. The methyl ecgonone product assignment is therefore "
            "materially wrong for this source, even though CYP81AN15 and the MPOA substrate "
            "skeleton are correctly associated with the enzyme."
        ),
        "locator": (
            "PDF p. 2 Introduction, Fig. 1 pathway legend (CYP81AN15: ecgonone synthase; MT4: "
            "ecgonone methyltransferase; MecgoR: methylecgonone reductase); p. 4 Results, "
            "'The intermediate MPOA ... is oxidized to form tropane ring by CYP81AN15 and "
            "CYP82M3'; p. 4 Fig. 4B-C, molecular docking of MPOA and product of tropinone "
            "catalysed by wild-type EnCYP81AN15 or its mutants in N. benthamiana; p. 5 Fig. 4C "
            "and 4E captions; p. 6 Results and Fig. 5C, EnMT4 catalysis of methylecgonone "
            "formation; p. 8 Methods, 'Functional Characterization of Mutated EnCYP81AN15 in "
            "N. benthamiana' with 500 uM deuterated MPOA feeding and quantification of "
            "deuterated tropinone"
        ),
        "action": (
            "Reject the methylecgonone product for this pairing. Re-route the event to a "
            "source that reports the CYP81AN15-catalysed production of methyl ecgonone, or "
            "correct the product to tropinone against this paper and record MPOA as the free "
            "acid substrate. Do not accept methylecgonone from this source on the strength "
            "of the ecgonone synthase name or the methylecgonone reductase and methyltransferase "
            "steps that belong to EnMT4 and MecgoR."
        ),
        "limitation": (
            "The paper measures the activity of CYP81AN15 mainly through site-directed mutant "
            "residue effects on tropinone production, so it establishes the catalytic "
            "architecture of the enzyme rather than a full substrate-product characterisation "
            "of methyl ecgonone. The methyl ester form of the substrate that the recorded "
            "event uses is never tested in this paper."
        ),
        "excerpt": EXCERPT_QUOTE,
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
