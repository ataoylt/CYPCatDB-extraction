"""Decisions for P1 remaining-98, PMID 23261061 (CYP107N3, Streptomyces sp.).

Evidence read from the local PDF: p.1 title and abstract, p.2 Results
(homology modelling, docking, expression and spectral analysis, Fig. 1-3),
p.3 Results, 'Protein assay for epoxidation', Fig. 4A-4C and Discussion,
p.4-5 Materials and Methods, p.5-6 Discussion.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "23261061"

EXCERPT_ASSAY = (
    "The epoxidase activity of CYP107N3 was determined with ole-\nic acid as a substrate. The "
    "protein extracts from E. coli mutant, \nharboring only expression vector (pET28a), were used "
    "as a\nnegative control."
)
EXCERPT_PRODUCT = (
    "Furthermore, \nGC-MS analysis showed the major peak with m/z of 155 and \n185 along with 298 "
    "which is characteristic mass\nfragmentation patterns of epoxidated oleic acid"
)
EXCERPT_DISCUSSION = (
    "The reaction product obtained\nfrom in vitro enzyme assay, using spinach ferredoxin and fer-\n"
    "redoxin reductase as redox partner, was analyzed and found to\nbe the epoxidated product of "
    "oleic acid, i.e. 9,10-epoxystearic\nacid."
)
EXCERPT_SPECTRUM = (
    "Incubation of CYP107N3 \nwith oleic acid results in a type I spectrum indicating oleic \n"
)

DECISIONS = {
    # oleic acid -> 9,10-epoxystearic acid
    "PCYP_EVT_d2102b0f4cb664da": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed experimentally. CYP107N3 was expressed as a His-tag fusion "
            "in Escherichia coli BL21(DE3) and purified by Co2+ affinity chromatography; the "
            "purified protein gave a characteristic 450 nm absorbance for the FeII(CO) complex, "
            "showing an active P450 form, and the addition of oleic acid produced a type I "
            "spectrum indicating that the fatty acid binds at the catalytic site near the heme. "
            "In the epoxidation assay, protein extract from the empty-vector E. coli mutant was "
            "used as the negative control, and the product of the reaction with spinach "
            "ferredoxin and ferredoxin reductase as redox partner was identified as the "
            "epoxidated oleic acid: ESI-MS gave a mass of 297.2, LC-MS gave the molecular ion "
            "at m/z 297.5 in negative mode, and GC-MS gave the characteristic fragmentation "
            "with m/z 155, 185 and 298 (Fig. 4A-4C). Enzyme, substrate, product and direction "
            "are established within this paper."
        ),
        "locator": (
            "PDF p. 2 Results, 'Expression and spectral analysis of CYP107N3' (Co2+ "
            "chromatography, 12% SDS-PAGE, type I substrate spectrum, CO-difference spectrum "
            "at 450 nm, Fig. 3A-3B); p. 3 Results, 'Protein assay for epoxidation' with the "
            "empty-vector negative control and Fig. 4A-4C ESI-MS, LC-MS and GC-MS; p. 3-4 "
            "Discussion; p. 4-5 Materials and Methods, expression, purification and assay "
            "conditions"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP107N3 with oleic acid as "
            "substrate and 9,10-epoxystearic acid as product. Eligible for G6 review. The "
            "enzyme is a bacterial, soluble Streptomyces P450, so it belongs in the bacterial "
            "branch of the database rather than with the plant entries."
        ),
        "limitation": (
            "The product was identified by mass spectrometry and characteristic "
            "fragmentation only, without isolation and NMR of 9,10-epoxystearic acid, so the "
            "regiochemistry rests on the diagnostic fragments rather than on full structural "
            "proof. The enzyme was expressed heterologously in E. coli, and the paper does not "
            "report a kinetic characterisation."
        ),
        "excerpt": EXCERPT_DISCUSSION,
        "page": 4,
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
