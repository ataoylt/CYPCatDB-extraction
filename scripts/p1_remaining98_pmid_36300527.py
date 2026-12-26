"""Decisions for P1 remaining-98, PMID 36300527 (SbCYP79A61, Sorghum bicolor).

Evidence read from the local PDF: p.1 title, Abstract and Introduction, p.2-3 Materials
and Methods and Results on the genome mining, the expression analysis and the phylogenetic
analysis of the CYP79 family, p.4 Results 'Biochemical characterization of SbCYP79A61'
with the transient expression in N. benthamiana and Fig. 2, p.5-6 Results with the stable
Arabidopsis transformants in Fig. 3 and the isotope feeding assays, p.6-8 Results on the
PAOx-derived PAA biosynthesis and benzyl cyanide in Figs. 4 and 5, p.8-9 Discussion,
p.9-11 Materials and Methods, p.11-13 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "36300527"

EXCERPT = (
    "Interestingly only PAOx but \nnot IAOx was detectable in leaves expressing SbCYP79A61 \n(Fig. 2), suggesting that SbCYP79A61 has activity towards \nphenylalanine in vivo."
)
EXCERPT_ABSTRACT = (
    "Functional characterization of this sorghum enzyme using transient expression in Nicotiana benthamiana \n"
    "and stable overexpression in Arabidopsis thaliana revealed that SbCYP79A61 catalyzes the production of phenylac-\netaldoxime (PAOx) from phenylalanine but, unlike the maize enzyme, displays no detectable activity against trypto-\n"
    "phan."
)
EXCERPT_DESIGN = (
    "To determine if SbCYP79A61 can produce PAOx or IAOx, \nwe transiently expressed SbCYP79A61 under the con-\ntrol of the CaMV35S promoter in N. benthamiana (Fig. 2)."
)

DECISIONS = {
    # phenylalanine -> phenylacetaldoxime (PAOx)
    "PCYP_EVT_9edddcf5812ad41e": {
        "verdict": "VERIFIED",
        "basis": (
            "The paper performs the functional characterisation itself rather than citing it. Nine "
            "CYP79-encoding genes were mined from the sorghum genome, and SbCYP79A61, which forms "
            "a subclade with the maize ZmCYP79A61, was selected for functional testing. In the "
            "biochemical characterisation, SbCYP79A61 was transiently expressed under the CaMV35S "
            "promoter in Nicotiana benthamiana, with maize ZmCYP79A61, Arabidopsis AtCYP79B2 and "
            "the empty vector as controls. Both IAOx and PAOx were observed in leaves expressing "
            "ZmCYP79A61, only IAOx in leaves expressing AtCYP79B2, and only PAOx and no IAOx in "
            "leaves expressing SbCYP79A61, so the product appears in the same tissue as the "
            "expressing enzyme and the substrate, phenylalanine, is the only aldoxime precursor "
            "that is converted. The specificity was then confirmed with stable Arabidopsis "
            "transformants overexpressing SbCYP79A61, which confirmed activity towards "
            "phenylalanine with no detectable activity against tryptophan. The Abstract states "
            "directly that SbCYP79A61 catalyzes the production of PAOx from phenylalanine."
        ),
        "locator": (
            "PDF p. 1 title, Abstract and Introduction; p. 2-3 Materials and Methods and Results "
            "on the genome mining of the nine CYP79 genes, the expression pattern analysis and the "
            "phylogenetic analysis placing SbCYP79A61 with ZmCYP79A61; p. 4 Results, the section "
            "'Biochemical characterization of SbCYP79A61' with the transient expression design in "
            "N. benthamiana and the control set in Fig. 2; p. 5 Results with the stable Arabidopsis "
            "overexpressing lines in Fig. 3A; p. 6-8 Results on the PAOx-derived PAA biosynthesis "
            "in Fig. 4 and the benzyl cyanide intermediate in Fig. 5 with the D5-PAOx feeding; "
            "p. 8-9 Discussion; p. 9-11 Materials and Methods"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for SbCYP79A61 with phenylalanine as "
            "substrate and phenylacetaldoxime as product. Eligible for G6 review. Record the "
            "species as Sorghum bicolor and note that the negative result against tryptophan is "
            "part of the evidence, since the maize enzyme ZmCYP79A61 acts on both. The separate "
            "PAOx-derived PAA and benzyl cyanide steps in the same paper are nitrilase-pathway "
            "events, not SbCYP79A61 reactions, and must not be merged into this record. The maize "
            "ZmCYP79A61 and Arabidopsis AtCYP79B2 controls in the same experiment are good "
            "candidates for separate events of their own."
        ),
        "limitation": (
            "The reaction is measured by transient and stable plant overexpression read out by "
            "targeted metabolite analysis, so the substrate concentration is not externally "
            "controlled and no kinetic parameters or turnover number are reported. The product is "
            "identified by LC-MS against authentic standards rather than by isolation and NMR, and "
            "the paper does not isolate SbCYP79A61 protein for an in vitro assay."
        ),
        "excerpt": EXCERPT,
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
