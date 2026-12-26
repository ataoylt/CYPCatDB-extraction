"""Decisions for P1 remaining-98, PMID 33637576 (CYP71D13 / PM17, M. piperita).

Evidence read from the local PDF: p.6 Results, p.7 Fig. 5 and the enantiomer
comparison, p.9 Discussion, p.12 Table 2 (pBSYA1Z_PM17 = CYP71D13 cDNA).
Rendered pages were inspected because the PDF text layer drops the plus and
minus glyphs used for the limonene enantiomers.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "33637576"

EXCERPT_PM17_REF = (
    "PM17 from Mentha \x01 piperita, codon optimized for P. pastoris (12), was used as a "
    "reference"
)
EXCERPT_ONLY_TRANS = (
    "Only the pro-\nduction of trans-isopiperitenol was clearly increased compared to the "
    "negative control\nwhen the fungal or plant L3H was present (Fig. 5B)."
)
EXCERPT_PM17_BOTH = (
    "PM17 is reported to convert (2)-limonene and (1)-limonene exclusively into the "
    "respective trans-isopiperite-"
)

DECISIONS = {
    # (-)-limonene -> (-)-trans-isopiperitenol, via CYP71D13 (PM17)
    "PCYP_EVT_1e09f07484fc20f9": {
        "verdict": "VERIFIED",
        "basis": (
            "PM17, the Mentha x piperita limonene-3-hydroxylase encoded by CYP71D13, was "
            "codon optimized for Pichia pastoris and expressed from the pBSYA1Z vector "
            "(Table 2). Whole-cell biotransformation with (-)-limonene gave trans-"
            "isopiperitenol by GC-MS (Fig. 5A, 5B, 5C); trans-isopiperitenol was "
            "identified by retention time and mass spectrum against an isopiperitenol "
            "reference substance, and the production was clearly increased relative to the "
            "empty-vector negative control (Fig. 5B). Enzyme, substrate, product and "
            "direction are linked within one experiment, and the enzyme member identity "
            "CYP71D13 is confirmed by the Table 2 construct description. The paper states "
            "that PM17 is reported to convert both limonene enantiomers exclusively into "
            "the respective trans-isopiperitenols."
        ),
        "locator": (
            "PDF p. 6 Results (heterologous expression of 20 CYP sequences, PM17 as "
            "reference enzyme); p. 7 Results, Fig. 5A-C, GC-MS chromatograms against "
            "isopiperitenol reference, +/- empty-vector control; p. 9 Discussion (PM17 "
            "converts both enantiomers exclusively into the respective trans-"
            "isopiperitenols); p. 12 Table 2, pBSYA1Z_PM17 = CYP71D13 cDNA from Mentha x "
            "piperita"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP71D13 with (-)-limonene "
            "as substrate and (-)-trans-isopiperitenol as product. Eligible for G6 review; "
            "note that the enzyme was assayed heterologously in Pichia pastoris rather "
            "than in its native peppermint trichomes."
        ),
        "limitation": (
            "The PDF text layer renders the enantiomer signs as (1) and (2); the minus and "
            "plus assignments were confirmed from the rendered pages. PM17 is a reference "
            "enzyme in this study and produced less trans-isopiperitenol than the fungal "
            "L3H.Ap, and the authors note that its activity in Pichia pastoris depends on "
            "the native yeast CPR and may differ from the plant system. Supplementary "
            "Figs. S2-S4 are cited but not present locally."
        ),
        "excerpt": EXCERPT_PM17_REF,
        "page": 6,
    },
    # (+)-limonene -> (+)-trans-isopiperitenol, via CYP71D13 (PM17)
    "PCYP_EVT_a8826bedc85fdb99": {
        "verdict": "VERIFIED",
        "basis": (
            "In the same biotransformation series, Pichia pastoris strains expressing "
            "PM17 (CYP71D13) were incubated with (+)-limonene, and trans-isopiperitenol "
            "production was clearly increased over the empty-vector control (Fig. 5B, "
            "Fig. S3). The Discussion states that PM17 converts the two limonene "
            "enantiomers exclusively into the respective trans-isopiperitenols, and the "
            "paper describes PM17 as showing an inverse preference, favouring (-)-limonene "
            "over (+)-limonene by comparison with the fungal enzyme. Enzyme, substrate, "
            "product and direction are therefore closed within the same experimental "
            "series, with the enantiomer assignment confirmed from the rendered pages."
        ),
        "locator": (
            "PDF p. 7 Results, Fig. 5B and Fig. S3 ((+)- and (-)-limonene comparison, "
            "empty-vector control, only trans-isopiperitenol clearly increased); p. 9 "
            "Discussion (PM17 converts both enantiomers exclusively into the respective "
            "trans-isopiperitenols; inverse preference of the fungal enzyme); p. 12 "
            "Table 2, pBSYA1Z_PM17 = CYP71D13 cDNA"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP71D13 with (+)-limonene "
            "as substrate and (+)-trans-isopiperitenol as product. Eligible for G6 review "
            "as a distinct enantiomer-specific reaction from the (-)-limonene row."
        ),
        "limitation": (
            "With (+)-limonene several additional products were formed, and the authors "
            "report that these appeared to a similar extent with the empty-vector "
            "control, so only the trans-isopiperitenol increment is attributable to the "
            "enzyme. Fig. S3 is not present locally. The enantiomer signs were read from "
            "the rendered pages because the text layer drops them."
        ),
        "excerpt": EXCERPT_ONLY_TRANS,
        "page": 8,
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
