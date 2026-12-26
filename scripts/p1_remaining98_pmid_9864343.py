"""Decisions for P1 remaining-98, PMID 9864343 (DoxA, Streptomyces sp. strain C5).

Evidence read from the local PDF: p.1 abstract and Introduction (Fig. 1 reaction
summary), p.2-3 Methods and Results (purified recombinant DoxA, enzyme
assays), p.4 Results (kinetics, Table 2), p.5 Results and Discussion (explicit
negative result for 14-hydroxylation of carminomycin), p.6-7 Discussion.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "9864343"

EXCERPT_NEGATIVE = (
    "14-Hydroxylation of carminomycin by pu-\nriﬁed DoxA was not observed, however, even "
    "after a 24-h\nincubation with a high concentration of enzyme."
)
EXCERPT_THREE_STEPS = (
    "Using both in vivo and in vitro reactions, we have shown\npreviously that DoxA, a "
    "cytochrome P-450, catalyzes three\noxidation steps in the biosynthesis of doxorubicin"
)
EXCERPT_SUBSTRATE_LIST = (
    "Puriﬁed DoxA catalyzed the 13-hydroxylation\nof 13-deoxydaunorubicin, the 13-oxidation of "
    "13-dihydrocarminomycin and 13-dihydrodaunorubicin, and the\n14-hydroxylation of daunorubicin."
)

DECISIONS = {
    # carminomycin -> 14-hydroxycarminomycin
    "PCYP_EVT_bb851fb5d867107c": {
        "verdict": "NEGATIVE",
        "basis": (
            "This paper tests the claimed reaction directly and excludes it. Recombinant "
            "DoxA was purified to homogeneity from Streptomyces lividans and assayed with "
            "defined anthracycline substrates, and the results section states that "
            "14-hydroxylation of carminomycin by purified DoxA was not observed, even "
            "after a 24-hour incubation with a high concentration of enzyme. The paper "
            "attributes a strict requirement for the C-4 methoxy group for 14-hydroxylase "
            "activity, and carminomycin is the 4-hydroxy analogue, whereas the only "
            "14-hydroxylation DoxA performs is daunorubicin to doxorubicin. The three "
            "DoxA reactions the paper does establish are 13-deoxycarminomycin and "
            "13-deoxydaunorubicin 13-hydroxylation, 13-dihydrocarminomycin and "
            "13-dihydrodaunorubicin 13-oxidation to carminomycin and daunorubicin, and "
            "daunorubicin 14-hydroxylation to doxorubicin. The claimed carminomycin "
            "14-hydroxylation is not merely unsupported here; it is explicitly tested and "
            "reported as not occurring."
        ),
        "locator": (
            "PDF p. 1 Abstract and Introduction, Fig. 1 summary of reactions catalyzed by "
            "purified DoxA; p. 2 Materials and Methods, substrates and enzyme assays; "
            "p. 3 Results, 'Streptomyces sp. strain C5 DoxA oxidizes 13-deoxycarminomycin "
            "and 13-deoxydaunorubicin to their respective 13-dihydro forms'; p. 4 Results, "
            "kinetic constants, Table 2; p. 5 Results, '14-Hydroxylation of carminomycin "
            "by purified DoxA was not observed'; p. 6 Discussion on the C-4 methoxy "
            "requirement"
        ),
        "action": (
            "Remove this event. The paper is a negative source for the carminomycin "
            "14-hydroxylation and should be linked to it as such. If a carminomycin "
            "14-hydroxylation Event is wanted, it needs a different source, for example the "
            "doxorubicin 14-hydroxylase of the S. peucetius subspecies caesius lineage, and "
            "must not be attributed to DoxA."
        ),
        "limitation": (
            "This paper also notes that the 13-deoxycarminomycin reaction could not be "
            "confirmed directly because enough substrate could not be synthesised and "
            "stabilised, so that particular step is inferred from the 13-dihydro "
            "analogue kinetics. That does not affect the negative result for the "
            "carminomycin 14-hydroxylation, which was measured."
        ),
        "excerpt": EXCERPT_NEGATIVE,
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
