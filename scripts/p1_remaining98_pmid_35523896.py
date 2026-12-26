"""Decisions for P1 remaining-98, PMID 35523896 (CYP736A167, Santalum album).

Evidence read from the local PDF: p.2 Results (CYP736A167 substrate-preference
statement carrying reference 22), p.5-6 Results (engineered yeast strains
SZ21/SZ22/SZ24), p.7 Discussion, p.9 reference list.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "35523896"

EXCERPT_SUBSTRATE_PREF = (
    "CYP736A167 exhibits the approximately equal substrate pre-\nference to α-santalene, "
    "β-santalene, epi-β-santalene and exo-α-\nbergamotene, and hence the component proﬁle "
    "of sandalwood oil\nis shaped mainly by SaSSy22."
)
EXCERPT_PREF_CARRIED = (
    "and hence the component proﬁle of sandalwood oil\nis shaped mainly by SaSSy22."
)
EXCERPT_SZ21_TITERS = (
    "In SZ21 culture, the\ntiters of santalenes (-santalene, -santalene, epi--santalene\nand "
    "exo--bergamotene) and santalols (Z--santalol, Z--santa-\nlol, Z-exo--bergamotol, "
    "and Z-epi--santalol) were 1.3 mg/L\nand 4.5 mg/L, respectively"
)

DECISIONS = {
    # exo-alpha-bergamotene -> Z-exo-alpha-bergamotol
    "PCYP_EVT_71decfdbc42e1ca4": {
        "verdict": "PARTIAL",
        "basis": (
            "The paper does produce and measure Z-exo-alpha-bergamotol, and it does "
            "express CYP736A167, but the enzyme attribution of this step is not closed by "
            "an experiment in this paper. Two facts matter. First, the statement that "
            "CYP736A167 oxidizes exo-alpha-bergamotene carries reference 22, which is "
            "Zha et al. 2020, a previous paper; the equal-substrate-preference result is "
            "therefore imported, not shown here. Second, the strain that produces "
            "Z-exo-alpha-bergamotol, SZ21, co-expresses SanSynF441V, which generates "
            "exo-alpha-bergamotene, together with CYP736A167 and SaCPR2, and no strain "
            "lacking CYP736A167 is reported as a control for the bergamotol peak. The "
            "paper also attributes other transformations of Z-alpha-santalol to "
            "endogenous yeast enzymes, so endogenous capacity in this host is a live "
            "alternative explanation. The product and the source of the substrate are "
            "therefore solid, and the reaction is consistent with the reported data, but "
            "the enzyme identity for this specific conversion rests on a prior "
            "publication rather than on an experiment in this one."
        ),
        "locator": (
            "PDF p. 2 Results, 'CYP736A167 exhibits the approximately equal substrate "
            "preference to a-santalene, b-santalene, epi-b-santalene and exo-a-"
            "bergamotene' with reference 22; p. 5 Results (SZ7/SZ13 construction, pSZ2 = "
            "CYP736A167 + SaCPR2, Fig. 5a); p. 6 Results, SZ21 and SZ22 titers, Fig. 6a-b; "
            "p. 7 Discussion; p. 9 reference 22 = Zha et al., ACS Synth. Biol. 9, 449-456 "
            "(2020)"
        ),
        "action": (
            "Keep as PARTIAL and route the enzyme attribution to reference 22 (Zha et al. "
            "2020), where the CYP736A167 oxidation of exo-alpha-bergamotene was "
            "established. Do not present this paper as the primary source for that "
            "catalytic step, and do not admit to G6 on the strength of a co-expressed "
            "strain without a CYP736A167-free control."
        ),
        "limitation": (
            "No strain without CYP736A167 is reported as a control for the "
            "Z-exo-alpha-bergamotol peak, so endogenous yeast enzymes are not excluded as "
            "the source. Supplementary Figs. 13-21, Supplementary Data 1-3 and "
            "Supplementary Fig. 1 are cited but not present locally. The paper uses "
            "nomenclature in which the Z prefix denotes the exocyclic double-bond "
            "geometry, and the rendered pages were checked to confirm this reading."
        ),
        "excerpt": EXCERPT_SUBSTRATE_PREF,
        "page": 2,
    },
    # exo-alpha-bergamotene -> (Z)-exo-alpha-bergamotol
    "PCYP_EVT_8af542e03e776bf6": {
        "verdict": "PARTIAL",
        "basis": (
            "This row is the same chemical transformation as the other exo-alpha-"
            "bergamotene row, differing only in the notation of the product, so it carries "
            "the same evidence and the same limitation. The paper measures Z-exo-alpha-"
            "bergamotol in engineered yeast that co-express SanSynF441V, CYP736A167 and "
            "SaCPR2, and the substrate-preference statement that would establish "
            "CYP736A167 as the catalyst is imported from reference 22 (Zha et al. 2020). "
            "Because no CYP736A167-free control strain is reported, the attribution of "
            "the bergamotol peak to this P450 is not closed by an experiment in this "
            "paper, and the same endogenous-enzyme alternative remains open."
        ),
        "locator": (
            "PDF p. 2 Results, CYP736A167 substrate-preference statement with reference "
            "22; p. 5 Results (pSZ2 = CYP736A167 + SaCPR2, Fig. 5a); p. 6 Results, SZ21 "
            "and SZ22 titers including Z-exo-alpha-bergamotol, Fig. 6a-b; p. 9 reference 22"
        ),
        "action": (
            "Keep as PARTIAL and route the enzyme attribution to reference 22. Because "
            "this row and the exo-alpha-bergamotene row describe the same conversion, "
            "merge them into a single Event with one canonical product name rather than "
            "carrying two duplicate reactions, and record the surviving citation to the "
            "primary study."
        ),
        "limitation": (
            "Same as the sibling row: no CYP736A167-free control, and the key "
            "catalytic statement is imported from a 2020 paper. Supplementary material "
            "is not available locally."
        ),
        "excerpt": EXCERPT_PREF_CARRIED,
        "page": 2,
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
