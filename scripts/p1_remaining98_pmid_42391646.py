"""Decisions for P1 remaining-98, PMID 42391646 (GmIF6H1 / GmCYP76F17, Glycine max).

Evidence read from the local PDF: p.1 title and Abstract, p.3 Results (GWAS and
isoflavonoid content), p.4 Results, yeast feeding assay, Fig. 3C-E, Km, and the
renaming of GmCYP76F17 to GmIF6H1, Fig. 4D kinetic constants and Fig. 4F
mutagenesis; p.6 Results, CRISPR knockout and overexpression lines, LC-qToF-MS
of glycitein-type and 6-hydroxydaidzein derivatives, and the stable isotope
labelling experiment; p.9-10 Methods.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "42391646"

EXCERPT_YEAST = (
    "Cultures were supplied with a panel of (iso)flavonoids \ncommonly found in soybean: daidzein, "
    "genistein, glycitein, \nliquiritigenin, and isoliquiritigenin chalcone. Of these, only daidzein \n"
    "yielded a product (Fig.\xa0 3C), identified as 6-\xadhydroxydaidzein, \nwhich undergoes 6-\xadO-\xad"
    "methylation to form glycitein (Fig.\xa0 1)."
)
EXCERPT_KM = (
    "The \nKm value of GmCYP76F17 toward daidzein was then determined \nas 7.49 ± 0.73 μM (n = 3)."
)
EXCERPT_KEFF = (
    "Further detailed biochemical characterization showed that the \nHap2 protein (Kcat/Km = 1.48 ± 0.17 s−1 "
    "M−1, n = 3) exhib\­ited fivefold higher catalytic efficiency than Hap1 (Kcat/Km =0.28 ± 0.042 s−1 M−1, n = 3) "
    "toward daidzein (Fig. 4D)."
)
EXCERPT_INPLANTA = (
    "However, glycosylated and malonylglycosylated 6-hydroxydaidzein (one intermediate for glycitein production) "
    "accumulated to ~2 to 3 folds higher levels relative to W82 ( Fig. 5E )."
)

DECISIONS = {
    # daidzein -> 6-hydroxydaidzein
    "PCYP_EVT_0f0da43188aab75b": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed in this paper by a substrate-feeding assay with a product "
            "identity assignment, and then corroborated in planta. A codon-optimized "
            "GmCYP76F17 (Hap1 or Hap2) was expressed in Saccharomyces cerevisiae WAT11 with "
            "the pESC-His vector and the cultures were fed a panel of soybean isoflavonoids; "
            "of these, only daidzein yielded a product, identified as 6-hydroxydaidzein "
            "(Fig. 3C), with no additional products from genistein, glycitein, liquiritigenin "
            "or isoliquiritigenin chalcone. Microsomal assays gave a Km toward daidzein of "
            "7.49 plus or minus 0.73 uM, and detailed kinetics gave a Kcat/Km of 1.48 for Hap2 "
            "and 0.28 for Hap1 toward daidzein (Fig. 4D), with site-directed mutagenesis at "
            "position 248 (Fig. 4F). The enzyme was redesignated GmIF6H1, isoflavone "
            "6-hydroxylase 1, on the basis of this activity. In planta, three CRISPR-Cas9 "
            "loss-of-function lines showed glycitein-type isoflavonoids nearly absent in the "
            "hypocotyls, while an overexpression line accumulated 2- to 3-fold higher levels of "
            "glycosylated and malonylglycosylated 6-hydroxydaidzein, and a daidzein-d6 stable "
            "isotope labelling experiment was used to confirm daidzein as the direct substrate. "
            "Enzyme member, substrate, product and direction are all established here."
        ),
        "locator": (
            "PDF p. 4 Results, yeast feeding assay ('Of these, only daidzein yielded a product "
            "(Fig. 3C), identified as 6-hydroxydaidzein'), the Km determination for daidzein, "
            "Fig. 3C-E and the renaming of GmCYP76F17 as GmIF6H1, Fig. 4D kinetic constants and "
            "Fig. 4F position-248 mutagenesis; p. 6 Results, CRISPR knockout lines gmif6h1-1/2/3 "
            "and the GmIF6H1OE-1 overexpression line with LC-qToF-MS of glycitein-type and "
            "6-hydroxydaidzein derivatives (Fig. 5E), and the daidzein-d6 stable isotope "
            "labelling experiment (Fig. 5F)"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for GmIF6H1 with daidzein as "
            "substrate and 6-hydroxydaidzein as product. Eligible for G6 review. Record that "
            "the enzyme was originally annotated GmCYP76F17 and redesignated GmIF6H1 in this "
            "paper, that the product is the 6-hydroxylated isoflavone, and that the paper "
            "also reports activity toward formononetin and biochanin-A."
        ),
        "limitation": (
            "The enzyme was assayed as heterologously expressed yeast microsomal protein, "
            "and the product assignment in the feeding assay rests on the mass spectrum rather "
            "than on isolation and NMR. The 6-hydroxyl position of the new compound "
            "putatively annotated as 6-hydroxybiochanin A is explicitly stated to need further "
            "determination. The reaction in the native plant is corroborated by knockout and "
            "overexpression lines and by isotope labelling rather than by a direct in planta "
            "enzyme assay."
        ),
        "excerpt": EXCERPT_YEAST,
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
