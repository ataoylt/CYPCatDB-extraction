"""Decisions for P1 remaining-98, PMID 7479795 (BA2H, Nicotiana tabacum).

Evidence read from the local PDF: p.1 abstract and Introduction, p.2 Methods
(BA2H activity measured by HPLC, purification, 18O2 labelling), p.3 Results
(18O2 labelling into the 2-hydroxyl group, CO inhibition, Table 2), p.4 Results
(purification, immunodepletion, CO difference spectrum), p.5 Discussion.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "7479795"

EXCERPT_18O = (
    "The loss of 180\nat this step suggests that a heavy oxygen atom was incorporated\ninto the "
    "2-hydroxyl group of SA."
)
EXCERPT_ORTHO = (
    "BA2H specifically hydroxylates the ortho position of BA\n(Table 2)."
)
EXCERPT_ACTIVITY_HPLC = (
    "BA2H activity was measured by using\nHPLC to monitor BA-to-SA conversion (8)."
)

DECISIONS = {
    # benzoic acid -> salicylic acid
    "PCYP_EVT_415345b608cadfe5": {
        "verdict": "VERIFIED",
        "basis": (
            "The catalytic conversion is measured directly in this paper. Benzoic acid "
            "2-hydroxylase was partially purified from the soluble protein fraction of "
            "TMV-inoculated tobacco leaves by ammonium sulfate fractionation, Mono Q ion "
            "exchange and Superose 12 gel filtration, and the enzyme activity was measured "
            "as the BA-to-SA conversion by HPLC; the 4-hydroxylation product "
            "p-hydroxybenzoic acid was quantified separately (Table 2). The regiochemistry "
            "is established: 18O2 labelling in vivo placed the heavy oxygen in the "
            "2-hydroxyl group of SA, and the purified preparation showed a CO-difference "
            "spectrum with a maximum at 457 nm, the reversible-CO-inhibition and "
            "P450-inhibitor sensitivity being additional evidence that the catalyst is a "
            "cytochrome P450. Enzyme, substrate, product, direction and the ortho "
            "hydroxylation site are closed within one line of work."
        ),
        "locator": (
            "PDF p. 1 Abstract and Introduction (BA2H catalyses the biosynthesis of "
            "salicylic acid from benzoic acid); p. 2 Materials and Methods, 'Measurement of "
            "Phenolic Compounds and BA2H and BA4H Activities by HPLC' and 'Purification of "
            "BA2H'; p. 3 Results, 18O2 labelling and Fig. 1, CO inhibition, Fig. 3, Table 2 "
            "rates of 2- and 4-hydroxylation; p. 4 Results, purification Fig. 4 and "
            "immunodepletion Fig. 5; p. 5 Results, CO difference spectrum Fig. 6 and "
            "Discussion"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for BA2H with benzoic acid as "
            "substrate and salicylic acid as product, noting the ortho (C-2) "
            "hydroxylation. Eligible for G6 review. BA2H is an activity-based name in this "
            "paper, not a numbered CYP member, so record the enzyme as BA2H and keep any "
            "gene-level identification separate."
        ),
        "limitation": (
            "The enzyme was only partially purified and activity recovery was below 1% of "
            "crude extract activity, and the paper predates genome-derived P450 naming, so "
            "no gene or accession is assigned to BA2H here. The organism is a single "
            "tobacco cultivar (Xanthi-nc). The 18O2 work is in vivo labelling in leaf "
            "tissue rather than a purified-enzyme reaction."
        ),
        "excerpt": EXCERPT_ORTHO,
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
