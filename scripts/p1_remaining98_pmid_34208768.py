"""Decisions for P1 remaining-98, PMID 34208768 (DCAS, Rhododendron dauricum daurichromenic acid).

Evidence read from the local PDF: p.1 title page showing the article type 'Review' and
the Abstract, p.2 Introduction and the review scope, p.7 section 6 'Biosynthetic Pathways
of Plant Meroterpenoids in A. oryzae' with the daurichromenic acid statement and Figure 9,
p.8-10 the remaining review sections and Conclusions, p.10-12 References with entries 36
and 37 pointing to the Okada et al. 2017 Organic Letters paper.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "34208768"

EXCERPT = (
    "In\n2017, we successfully constructed the plant anti-HIV meroterpenoid daurichromenic acid\n(1.23 mg/L) by expressing DCAS (ﬂavin-dependent oxidase) from the plant, Rhododendron\n"
    "dauricum, with StbA (PKS) and StbC (PT) from Stachybotrys bisbyi (Figure 9) [36,37]."
)
EXCERPT_TYPE = (
    "In this review,\nwe focus on biosynthetic studies of fungal polyketide-derived meroterpenoids, a group of bioactive\nnatural products, by means of the A. oryzae heterologous expression system."
)

DECISIONS = {
    # daurichromenic acid -> daurichromenic acid
    "PCYP_EVT_ae19cea167ddaad0": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "Three defects break this pairing. First, DCAS is not a cytochrome P450: the paper "
            "itself identifies it as a flavin-dependent oxidase from the plant Rhododendron "
            "dauricum, so a P450-family record is a protein-class mis-assignment. Second, the "
            "substrate and the product are both daurichromenic acid and the two SMILES fields "
            "are identical, so the recorded reaction asserts no chemical transformation at all; "
            "the sentence that is retained describes the construction of a strain that "
            "accumulates daurichromenic acid at 1.23 mg per litre, which is a product-titre "
            "outcome of a multi-enzyme expression cassette, not a substrate-to-product step. "
            "Third, the paper is a review that reports no experiment of its own, and the "
            "statement is an explicit retrospective citation of earlier work, with references 36 "
            "and 37 pointing to Okada et al. 2017, Combinatorial biosynthesis of "
            "(+)-daurichromenic acid and its halogenated analogue, Organic Letters 2017, 19, "
            "3183-3186, and to the preceding ChemBioChem 2016 paper. The cassette described "
            "pairs the polysynthase StbA and the prenyltransferase StbC of Stachybotrys bisbyi "
            "with DCAS, so the meroterpenoid is built by the two fungal enzymes and the "
            "oxidation attributed to DCAS is a furan epoxidation of that intermediate, not a "
            "step from daurichromenic acid to itself."
        ),
        "locator": (
            "PDF p. 1 title page with the article type 'Review' and the Abstract; p. 2 the "
            "review scope statement; p. 7 section 6 'Biosynthetic Pathways of Plant "
            "Meroterpenoids in A. oryzae' with the daurichromenic acid statement and Figure 9; "
            "p. 8-10 the remaining review sections and the Conclusions; p. 10-12 References, "
            "entry 36 the ChemBioChem 2016 paper and entry 37 the Okada et al. 2017 Organic "
            "Letters paper on combinatorial biosynthesis of (+)-daurichromenic acid"
        ),
        "action": (
            "Remove this event from the P450 catalytic-reaction pool as a mis-attributed record: "
            "the catalyst is a flavin-dependent oxidase rather than a cytochrome P450, the "
            "recorded substrate and product are the same compound, and the source is a review "
            "citing earlier work rather than a primary experiment. If a plant meroterpenoid "
            "epoxidation event is wanted, it must be taken from the primary papers, the "
            "Okada et al. 2017 Organic Letters article and the preceding ChemBioChem 2016 "
            "article, and recorded with the furan-containing meroterpenoid intermediate as the "
            "substrate and daurichromenic acid as the product. Do not promote the present record "
            "under any evidence tier."
        ),
        "limitation": (
            "The document contains no catalytic experiment, no assay and no product "
            "identification for DCAS, and the reaction it describes is a pathway-wide product "
            "titre obtained in Aspergillus oryzae from a three-enzyme expression cassette, so no "
            "single enzyme-substrate-product closure can be extracted from it."
        ),
        "excerpt": EXCERPT,
        "page": 7,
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
