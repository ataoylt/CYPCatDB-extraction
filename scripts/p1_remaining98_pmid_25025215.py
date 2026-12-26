"""Decisions for P1 remaining-98, PMID 25025215 (CYP79A1, S. bicolor -> Synechococcus).

Evidence read from the local PDF: p.5-7 Results, p.4 Methods (in vivo activity,
LC-MS and radiolabelled TLC assays), p.8-9 Discussion, Fig. 4 and Fig. 5.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "25025215"

EXCERPT_INVIVO = (
    "clearly demonstrating that the engineered cyanobacterial strain\ncan convert "
    "tyrosine into the corresponding oxime"
)
EXCERPT_TYROSINE_TO_OXIME = (
    "converts the substrate tyrosine into p-hydroxyphenylacetaldoxime"
)

DECISIONS = {
    # tyrosine -> p-hydroxyphenylacetaldoxime
    "PCYP_EVT_327d61461e6d9c23": {
        "verdict": "VERIFIED",
        "basis": (
            "The paper provides two independent experiments closing enzyme, substrate, "
            "product and conversion. In vivo, the catalytic domain of Sorghum bicolor "
            "CYP79A1 was fused to the cyanobacterial PsaM subunit and stably expressed in "
            "Synechococcus sp. PCC 7002; LC-MS of culture medium and cell extracts showed "
            "a product with retention time identical to the p-hydroxyphenylacetaldoxime "
            "standard, present only in the engineered strain and not in wild type "
            "(Fig. 4). In vitro, isolated thylakoids of the engineered strain were "
            "incubated with tyrosine; radiolabelled product was separated by TLC and "
            "visualised by autoradiography, and unlabelled product was analysed by "
            "LC-MS against the oxime standard, with only the PsaM-CYP79A1 thylakoids "
            "producing oxime and a 27-fold increase in the light versus dark (Fig. 5A, "
            "5B). The product is excreted into the growth medium at about 4 ng/mL. The "
            "enzyme is a PsaM fusion to the native CYP79A1 catalytic domain, which is "
            "explicitly stated in the construct design and the Discussion."
        ),
        "locator": (
            "PDF p. 2 Introduction (CYP79A1 as first enzyme of the dhurrin pathway "
            "converting tyrosine into p-hydroxyphenylacetaldoxime); p. 4 Methods, 'In vivo "
            "PsaM-CYP79A1 activity' and the radiolabelled TLC assay; p. 5 Results, 'In "
            "vivo PsaM-CYP79A1 activity', Fig. 4; p. 6 Results, 'PsaM-CYP79A1 activity in "
            "isolated thylakoids', Fig. 5A-B"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP79A1 with tyrosine as "
            "substrate and p-hydroxyphenylacetaldoxime as product. Eligible for G6 review. "
            "Record that the enzyme was assayed as a PsaM-CYP79A1 fusion in a "
            "cyanobacterial host, not as the native plant membrane-anchored enzyme."
        ),
        "limitation": (
            "The paper does not report the oxime stereochemistry: it names the product "
            "only as p-hydroxyphenylacetaldoxime and compares retention time against an "
            "oxime standard, without a separate E or Z assignment and without NMR. "
            "Supporting Information is referenced but not present in the local PDF."
        ),
        "excerpt": EXCERPT_INVIVO,
        "page": 6,
    },
    # tyrosine -> E-4-hydroxyphenylacetaldoxime
    "PCYP_EVT_6370fa09a69d80c9": {
        "verdict": "PARTIAL",
        "basis": (
            "The catalytic experiment is the same as for the p-hydroxyphenylacetaldoxime "
            "row and is well supported: PsaM-CYP79A1 thylakoids convert tyrosine into an "
            "oxime, verified by radiolabelled TLC autoradiography and LC-MS against a "
            "standard. What the paper does not provide is the stereochemical detail this "
            "event requires. The name 'E-4-hydroxyphenylacetaldoxime' appears nowhere in "
            "the PDF; the product is called only p-hydroxyphenylacetaldoxime or 'the "
            "corresponding oxime', with no E or Z designation, no epimer resolution and no "
            "NMR. The reaction therefore closes for the oxime but not for the specific E "
            "isomer, so the source supports the transformation while the product identity "
            "of the event lacks confirmation."
        ),
        "locator": (
            "PDF p. 2 Introduction; p. 5 Results, 'In vivo PsaM-CYP79A1 activity', Fig. 4; "
            "p. 6 Results, 'PsaM-CYP79A1 activity in isolated thylakoids', Fig. 5A-B; "
            "p. 8 Discussion (the PsaM-CYP79A1 fusion protein was shown to hydroxylate "
            "tyrosine to the corresponding oxime both in vivo and in vitro)"
        ),
        "action": (
            "Keep as PARTIAL pending product-level confirmation of the E configuration, "
            "for example by NMR of the isolated oxime or by comparison with a "
            "stereochemically defined standard. Do not merge with the "
            "p-hydroxyphenylacetaldoxime row as if the isomers were identical, and do not "
            "admit to G6 while the E assignment is unverified."
        ),
        "limitation": (
            "No stereochemical characterisation of the oxime is present in the local PDF. "
            "The native dhurrin pathway product is the (E)-oxime according to the "
            "background literature cited as [19,20], but that is a statement about the "
            "plant enzyme and is not evidence produced by this experiment."
        ),
        "excerpt": EXCERPT_TYROSINE_TO_OXIME,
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
