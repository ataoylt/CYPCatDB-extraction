"""Decisions for P1 remaining-98, PMID 40815645 (CYP719G1B / SchCYP719G1b, Schisandra chinensis).

Evidence read from the local PDF: p.1 title and Abstract, p.3-4 Results and
Materials and Methods, p.5 Results 'Functional elucidation of the DBCOD lignan
biosynthetic genes in S. chinensis' with Fig. 4B and Fig. 5A-E, p.6 Results on
substrate specificity and the summary of the five-enzyme core pathway and Fig. 6,
p.7-9 Results on the functional divergence of the SchCYP719 genes, p.10-15
Discussion and References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40815645"

EXCERPT_INVITRO = (
    "LC-\xadMS/MS \nanalysis showed that SchCYP719G1b could accept pregomisin as a \nsubstrate to produce a slight peak with a mass weight [M+H]+ of \n"
    "389.1978 Da, which was consistent with the standard of gomisin J \n(6) (fig.\xa0S25)."
)
EXCERPT_INPLANTA = (
    "After feeding with substrate 7, SchCYP719G1b \nefficiently converted 7 into 8 compared to the authentic standards \n(Fig.\xa05E)."
)
EXCERPT_SPECIFICITY = (
    "When using other dibenzylbutane lignans as substrates, \nsuch as schineolignin B, schisandrathera D, and dihydroguaiaretic \nacid, SchCYP719G1b could not catalyze the octacyclic ring forma-\ntion"
)
EXCERPT_SUMMARY = (
    "A single CYP450, SchCYP719G1b, converts \npregomisin (6) to gomisin J (7) to complete a critical step in octacyclic \nring skeleton formation in DBCOD lignan biosynthesis wit"
)

DECISIONS = {
    # pregomisin -> gomisin J
    "PCYP_EVT_74a7d7863975ab4e": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed in this paper by two independent experiments, an in vitro "
            "assay and an in planta validation. Seven CYP450 candidates were prioritised by "
            "correlation with gomisin J accumulation, heterologously expressed in "
            "Saccharomyces cerevisiae and assayed with pregomisin as the substrate; LC-MS/MS "
            "showed that SchCYP719G1b accepted pregomisin and produced a peak at [M+H]+ of "
            "389.1978 Da that was consistent with the gomisin J standard, with the product "
            "identity confirmed by comparison with an authentic standard in Supplementary "
            "Fig. S25. The same paper then transiently expressed SchCYP719G1b in tobacco leaves "
            "by Agrobacterium-mediated transformation and, after feeding the substrate, "
            "observed that it efficiently converted pregomisin into gomisin J against the "
            "authentic standards in Fig. 5E. Substrate specificity was probed with "
            "schineolignin B, schisandrathera D and dihydroguaiaretic acid, none of which was "
            "converted, and the authors summarise that a single CYP450, SchCYP719G1b, converts "
            "pregomisin to gomisin J. The enzyme member, the substrate, the product and the "
            "direction are all established here."
        ),
        "locator": (
            "PDF p. 5 Results, 'Functional elucidation of the DBCOD lignan biosynthetic genes in "
            "S. chinensis', the heterologous expression in S. cerevisiae and the LC-MS/MS assay "
            "with pregomisin, Supplementary Fig. S25 and Fig. 4B; p. 6 Results, the "
            "Agrobacterium-mediated transient expression in tobacco leaves with substrate "
            "feeding and Fig. 5E, the substrate specificity tests in Supplementary Fig. S26, "
            "and the summary of the five-enzyme core DBCOD lignan pathway; p. 7-9 Results on "
            "the functional divergence of the SchCYP719 genes and Fig. 6"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP719G1B with pregomisin as "
            "substrate and gomisin J as product. Eligible for G6 review. Record that the "
            "transformation is an oxidative C-C phenol coupling that closes the octacyclic "
            "ring skeleton, not a hydroxylation, and that the enzyme is the Schisandra "
            "chinensis CYP719G1b of the DBCOD lignan pathway. Note that the same paper "
            "establishes three further reactions that should be registered separately, "
            "SchLAC14 to SchLAC17 coupling isoeugenol to verrucosin, SchCYP719C7 hydroxylating "
            "dihydroguaiaretic acid, and SchOMT02 methylating the hydroxylated products to "
            "schineolignin B and pregomisin."
        ),
        "limitation": (
            "The in vitro product was a slight peak detected only by mass, so the ring "
            "connectivity of the product rests on comparison with the gomisin J standard "
            "rather than on isolation and NMR in this paper. No kinetic parameters are "
            "reported and the enzyme was assayed as yeast microsomal protein. The numbering "
            "of the compounds is inconsistent between the text and the figures, where gomisin J "
            "appears as 6 in the LC-MS/MS sentence and as 8 in the tobacco experiment."
        ),
        "excerpt": EXCERPT_INVITRO,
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
