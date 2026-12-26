"""Decisions for P1 remaining-98, PMID 34780686 (GsCYP71DA12, Gloriosa superba).

Evidence read from the local PDF: p.1 Abstract and Introduction, p.2 Results on the
transcriptome coexpression analysis and the definition of compounds 3, 4a, 4b and 5,
p.3 Results with the transient Agrobacterium expression assay in N. benthamiana, the
in vitro yeast microsome assay and the mechanism proposal, p.4 Results on the ABH
N-deformylase and NAT1 acetyltransferase, p.5-6 Results on the heterologous
production of colchicine, p.6-7 Discussion, p.8-9 Methods on the yeast expression and
the in vitro reactions with purified enzymes, p.10-11 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "34780686"

EXCERPT = (
    "Transiently expressing one of these gene\ncandidates (GsCYP71DA12) in N. benthamiana with coinﬁl-\ntration of 3 as substrate led to consumption of 3 and\n"
    "concurrent production of 4a, the N-demethylated product\n(Figure S3)."
)
EXCERPT_INVITRO = (
    "Activity of GsCYP71DA12 was conﬁrmed\nthrough in vitro assays with microsomal protein puriﬁed from\nGsCYP71DA12-expressing yeast cells, which exhibited\n"
    "NADPH-dependent consumption of 3, and a corresponding\nproduction of the hemiaminal intermediate (3′) (Figure S4)."
)
EXCERPT_SCHEMA = (
    "initial N- demethylation to form N-formyldeacetylcolchicine (a.k.a. gloriosine, 4a)"
)

DECISIONS = {
    # N-formyldemecolcine -> N-formyldeacetylcolchicine
    "PCYP_EVT_fe5773c5e7e5fe55": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is realised experimentally in this paper with both the substrate and "
            "the product identity fixed. Compound 3 is N-formyldemecolcine and compound 4a is "
            "N-formyldeacetylcolchicine, also known as gloriosine, and the scheme in Figure 1b "
            "places the N-demethylation of 3 to 4a as the first of the final tailoring steps of "
            "the colchicine pathway. Transiently expressing GsCYP71DA12 in Nicotiana benthamiana "
            "with coinfiltration of 3 as substrate led to consumption of 3 and concurrent "
            "production of 4a, the N-demethylated product, in Figure S3, so the enzyme, the "
            "substrate and the product are closed in one experiment. The activity was "
            "independently confirmed in vitro with microsomal protein from GsCYP71DA12-"
            "expressing yeast cells, which showed NADPH-dependent consumption of 3 and a "
            "corresponding production of the hemiaminal intermediate 3-prime in Figure S4, and "
            "Michaelis-Menten constants were determined for the generation of 3-prime. The "
            "mechanism is explicitly assigned, a hydroxylation of the N-methyl group of 3 to "
            "generate the hemiaminal 3-prime that decomposes non-enzymatically with loss of "
            "formaldehyde to give 4a, and the paper also records the negative result that no "
            "N-demethylation activity was observed with 4b as substrate."
        ),
        "locator": (
            "PDF p. 1 Abstract and Introduction; p. 2 Results, the transcriptome coexpression "
            "analysis and the definition of the proposed final steps with N-demethylation to "
            "N-formyldeacetylcolchicine, gloriosine, 4a in Figure 1b; p. 3 Results, the "
            "transient Agrobacterium-mediated expression in N. benthamiana with coinfiltration "
            "of 3 and the 16 Da mass increase at m/z 416.1704 assigned to the hemiaminal in "
            "Figure S3, the in vitro yeast microsome assay in Figure S4, and the mechanism "
            "proposal; p. 4 Results, the GsABH1 N-deformylase and GsNAT1 N-acetyltransferase "
            "characterisation with the negative results on 4b and on purified GsABH1 in Figure "
            "S7; p. 6-7 Discussion; p. 8-9 Materials and Methods, the yeast expression of "
            "GsCYP71DA12, the microsomal protein isolation and the in vitro reactions with "
            "purified enzymes including the Michaelis-Menten analysis"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for GsCYP71DA12 with "
            "N-formyldemecolcine as substrate and N-formyldeacetylcolchicine as product. "
            "Eligible for G6 review. Record that the immediate enzymatic product is the "
            "hemiaminal intermediate 3-prime, N-formyldeacetylcolchicine being the stable "
            "product that accumulates after the non-enzymatic loss of formaldehyde, and record "
            "the enzyme species as Gloriosa superba. The Michaelis-Menten parameters for the "
            "3-prime channel should be attached to the event, and the observed specificity "
            "against 4b should be noted."
        ),
        "limitation": (
            "The product is identified by mass spectrometry with an accurate-mass assignment "
            "and by MS/MS prediction of the hemiaminal rather than by isolation and NMR, and the "
            "enzyme is a membrane-bound P450 assayed as yeast microsomes, so no purified enzyme "
            "kinetics are available and the reported constants are for the hemiaminal channel "
            "with 4a used as a proxy. The paper does not report activity with an alternative "
            "N-demethylated control beyond the negative result for 4b."
        ),
        "excerpt": EXCERPT,
        "page": 3,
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
