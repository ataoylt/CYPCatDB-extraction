"""Decisions for P1 remaining-98, PMID 40362422 (DZHDZ32, Dioscorea zingiberensis).

Evidence read from the local PDF: p.1 title and Abstract describing DZHDZ32 as an
HD-ZIP I transcription factor and the transient and stable overexpression lines, p.2
Introduction on the regulatory control of diosgenin biosynthesis, p.3 Results with the
transient Agrobacterium infiltration assay and the leaf diosgenin content, p.4-6 Results
on the stable transgenic lines, the yeast one-hybrid and dual-luciferase assays, p.7-9
Discussion, p.14-19 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40362422"

EXCERPT = (
    "In contrast, leaves infiltrated with Agrobacterium harboring the DZHDZ32-containing pCXUN-4XHA vector had an average diosgenin content of 6.89 mg/g."
)
EXCERPT_ABSTRACT = (
    "This study identified DZHDZ32\nas a potential regulator of diosgenin biosynthesis in D. zingiberensis through transient\noverexpression."
)

DECISIONS = {
    # diosgenin -> diosgenin
    "PCYP_EVT_fd9a3047ffb9bd17": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "Three independent defects break this pairing. First, DZHDZ32 is not an enzyme at "
            "all: the paper identifies it as an HD-ZIP I transcription factor, a DNA-binding "
            "regulatory protein localised to the nucleus, and its own experimental design is "
            "yeast one-hybrid, dual-luciferase and transient or stable overexpression rather "
            "than any enzyme assay, so it cannot catalyse a substrate to a product. Second, the "
            "substrate and the product are both diosgenin and the two SMILES fields are "
            "identical, so the recorded reaction is a self-pairing that asserts no chemical "
            "transformation. Third, the retained quote is a metabolite-content measurement, the "
            "average diosgenin content of 6.89 mg per g in leaves transiently infiltrated with "
            "Agrobacterium carrying the DZHDZ32 construct, which is the consequence of "
            "regulating a biosynthetic pathway and not the observation of an enzyme converting a "
            "substrate into a product. The paper does not measure any cytochrome P450 activity "
            "in this pathway."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, the identification of DZHDZ32 as an HD-ZIP I "
            "transcription factor and the transient-overexpression strategy; p. 2 Introduction on "
            "the regulatory control of diosgenin accumulation; p. 3 Results, the transient "
            "Agrobacterium infiltration comparison with the 6.89 mg per g leaf diosgenin "
            "content; p. 4-6 Results on the DZHDZ32-overexpressing lines with the elevated "
            "diosgenin, cholesterol and beta-sitosterol contents and the yeast one-hybrid and "
            "dual-luciferase assays; p. 7-9 Discussion"
        ),
        "action": (
            "Remove this event from the catalytic-reaction candidate pool as a mis-attributed "
            "pairing: the recorded catalyst is a transcription factor, and the substrate and "
            "product are the same compound. If a catalytic event is wanted for the diosgenin "
            "pathway in Dioscorea zingiberensis, the actual oxidising enzymes must be identified "
            "from the paper's own discussion of the pathway and attached to the real enzymes; the "
            "two cytosol-facing sterol oxidases and the cytochrome P450 family members implied by "
            "the cholesterol and beta-sitosterol intermediates should be reviewed separately. Do "
            "not promote the present record under any evidence tier."
        ),
        "limitation": (
            "The paper reports pathway-level regulation of diosgenin accumulation and does not "
            "contain a catalytic experiment for any P450, so it cannot supply a source-grounded "
            "enzyme-substrate-product closure for any member of the pathway."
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
