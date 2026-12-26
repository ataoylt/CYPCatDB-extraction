"""Decisions for P1 remaining-98, PMID 42083269 (CYP107J1, Bacillus subtilis 168).

Evidence read from the local PDF: p.1 title and Abstract, p.2-3 Introduction and
Materials and Methods, p.4-5 Results on the redox-partner reconstitution and the
4-alkylbenzoic acid screen, p.6-7 Results on the peroxygenase engineering and the
His95 mutagenesis, p.8 Results section 3.6 'Indigo Production Using CYP107J1-QE'
with Fig. 6A-C, p.9 Results and Discussion, p.10-11 Methods and References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "42083269"

EXCERPT_HPLC = (
    "HPLC analysis \nrevealed that CYP107J1-\xadQE produced the valuable dye com\xad\npound indigo from indole based on the retention time and UV–\n"
    "vis absorption spectrum (Figure\xa06B, Figures\xa0S27 and S28A,D)."
)
EXCERPT_INCELL = (
    "The whole cells produced 0.10\u2009mM indigo from 2\u2009mM \nindole for 4\u2009h."
)
EXCERPT_BYP = (
    "2-\xadOxindole and isatin were detected as by\xadproducts in the enzy\xadmatic pathway leading to the generation of indigo from indole"
)
EXCERPT_ABSTRACT = (
    "Only two amino acid substitutions \nin the active site of CYP107J1 were required for a peroxygenase variant exhibiting 28 times higher catalytic activ"
)

DECISIONS = {
    # indole -> indigo
    "PCYP_EVT_ce53caf3c93eaea3": {
        "verdict": "VERIFIED",
        "basis": (
            "The conversion is demonstrated experimentally in this paper in two independent "
            "systems. Because no cognate reductase could be identified in the Bacillus subtilis "
            "genome, putidaredoxin and its reductase were used to reconstitute the activity of "
            "CYP107J1, and the enzyme was then engineered into a hydrogen peroxide-driven "
            "peroxygenase form, CYP107J1-QE, by two active-site substitutions. The QE variant "
            "exhibits catalytic activity toward indole and produces a blue dye; HPLC analysis "
            "showed that CYP107J1-QE produced indigo from indole, with the assignment based on "
            "the retention time and the UV-vis absorption spectrum against the reference in "
            "Fig. 6B and Supplementary Figs. S27 and S28. The enzymatic pathway was further "
            "delineated by the detection of 2-oxindole and isatin as by-products, whose "
            "retention times and UV-vis spectra matched authentic samples, and molecular "
            "docking placed the C-2 and C-3 positions of indole near the heme iron. "
            "Independently, whole-cell assays with Escherichia coli co-expressing CYP107J1 with "
            "Pdx and PdR produced 0.10 mM indigo from 2 mM indole in 4 h, and the QE variant "
            "reached 30 micromol per mol P450 per minute at pH 8.0 and 30 degrees C, giving an "
            "indigo yield of 0.15 mM, 39 mg per litre, in 10 minutes. Enzyme member, substrate, "
            "product and direction are all closed within this paper."
        ),
        "locator": (
            "PDF p. 1 title and Abstract; p. 4-5 Results on the redox-partner reconstitution and "
            "the oxidation of 4-alkylbenzoic acids; p. 6-7 Results on the peroxygenase "
            "engineering and the H95A and N98A mutagenesis with Fig. 5B; p. 8 Results section "
            "3.6 'Indigo Production Using CYP107J1-QE' with Fig. 6A-C, the HPLC assignment, "
            "the 2-oxindole and isatin by-products, the docking result in Supplementary "
            "Fig. S30 and the whole-cell E. coli assay; p. 9 Results and Discussion; p. 10-11 "
            "Materials and Methods and References"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP107J1 with indole as "
            "substrate and indigo as product. Eligible for G6 review. Record that the active "
            "catalyst is the engineered peroxygenase variant CYP107J1-QE, that the native "
            "reconstituted enzyme is far less active, and that 2-oxindole and isatin are the "
            "by-products. Note that the enzyme is a bacterial P450 from Bacillus subtilis 168 "
            "rather than a plant enzyme."
        ),
        "limitation": (
            "The indigo assignment rests on retention time and UV-vis absorption spectrum "
            "rather than on isolation and NMR, so the structural identification is "
            "spectroscopic but not definitive. The high activity is that of an engineered "
            "two-substitution variant using hydrogen peroxide rather than NADPH, and the "
            "turnover rate is given per mol P450 rather than as a classic substrate "
            "saturation constant."
        ),
        "excerpt": EXCERPT_HPLC,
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
