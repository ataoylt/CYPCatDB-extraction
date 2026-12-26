"""Decisions for P1 remaining-98, PMID 32090266 (CYP71A76 / SdL7H, Salvia dorisiana).

Evidence read from the local PDF: p.7 Results, 'Metabolite markers indicate the
formation of pathway intermediates in N. benthamiana' and 'Cytochrome P450 SdL7H
converts limonene to perillyl alcohol, but does not perform further oxidations',
Fig. 4; p.8 Results (in planta validation, reconstitution of the pathway),
p.9 Results (SdPOHDH and SdPAOMT), p.13-14 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "32090266"

EXCERPT_YEAST = (
    "In yeast \nco-expressing SdCYP71A76v1 (referred to as SdL7H) with LS, \nformation of POH was "
    "observed (Fig.\xa04; Supplementary Fig. S9), \n"
)
EXCERPT_INPLANTA = (
    "GC-MS analysis showed there was a small\namount of POH in the headspace of the N. benthamiana leaves "
    "infiltrated with SdL7H and SdLS (Supplementary Fig. S10a–c)."
)
EXCERPT_SUBSTRATE_USE = (
    "In addition, \nexpression of SdL7H resulted in a decrease in the amount of limonene in the "
    "headspace, indicating that limonene is in-\ndeed used as a substrate"
)

DECISIONS = {
    # limonene -> perillyl alcohol
    "PCYP_EVT_638341703c09d57f": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed in two expression systems. Six cytochrome P450 candidates "
            "were cloned, and in yeast co-expressing SdCYP71A76v1, named SdL7H, with the "
            "limonene synthase SdLS, formation of perillyl alcohol was observed by GC-MS of "
            "culture extracts against a perillyl alcohol standard (Fig. 4), while no "
            "perillyl aldehyde and no products of oxidation at other positions of limonene were "
            "detected. In planta, SdL7H and SdLS were co-infiltrated into Nicotiana "
            "benthamiana and GC-MS of the leaf headspace showed perillyl alcohol, with LC-MS "
            "detecting the perillyl alcohol glycosylation markers POH-Mk1 and POH-Mk2, and "
            "expression of SdL7H decreased the amount of limonene in the headspace, showing "
            "that limonene is consumed as substrate. Enzyme member, substrate, product, "
            "regiochemistry and direction are all established within this paper."
        ),
        "locator": (
            "PDF p. 7 Results, 'Cytochrome P450 SdL7H converts limonene to perillyl alcohol, but "
            "does not perform further oxidations' (yeast co-expression, Fig. 4 GC-MS "
            "chromatograms with the perillyl alcohol standard reference and the "
            "limonene-synthase-only control); p. 8 Results, in planta validation by "
            "agroinfiltration of SdL7H with SdLS, headspace GC-MS and LC-MS marker analysis, "
            "Supplementary Fig. S10; p. 8-9 Results, reconstitution of the methylperillate "
            "pathway in N. benthamiana, Fig. 5"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP71A76 with limonene as "
            "substrate and perillyl alcohol as product. Eligible for G6 review. Record the "
            "two isoforms CYP71A76v1 and CYP71A76v2, which did not differ in activity, and "
            "note the enzyme was assayed heterologously in yeast and in N. benthamiana "
            "rather than in Salvia dorisiana."
        ),
        "limitation": (
            "The enzyme was assayed heterologously in S. cerevisiae and in agroinfiltrated N. "
            "benthamiana, not in the native plant. In N. benthamiana the perillyl alcohol was "
            "detected only as non-volatile glycosylated markers and as a small headspace "
            "amount, because N. benthamiana derivatises oxidised monoterpenes. The paper "
            "reports no kinetic constants."
        ),
        "excerpt": EXCERPT_YEAST,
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
