"""Decisions for P1 remaining-98, PMID 41713248 (CYP82D213 tri-epoxidase, Tripterygium wilfordii).

Evidence read from the local PDF: p.1 title, keywords and Abstract on the structure-guided
engineering of CYP82D213, p.1-2 Introduction with the role of CYP82D213 and the reference to the
earlier determination of its tri-epoxidation activity, p.2 Materials and Methods with the
strains, vectors, the chemical standards and the heterologous expression in tobacco and yeast,
p.2-3 Results section 3.1 with the tobacco and yeast functional characterisation, p.3-5 Results
section 3.2 with the active site mutagenesis, p.5-7 Results sections 3.3 to 3.6 with the motif
and surface engineering and the scale-up fermentation, p.7 Conclusion, p.7-8 CRediT authorship
contribution statement, Acknowledgements and References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41713248"

EXCERPT = (
    "To verify the functional characteristics of CYP82D213, we first \nemployed a heterologous plant system. The CYP82D213 was obtained \nthrough transcriptome and transiently expressed in tobacco leaves, \n"
    "which were fed with the substrate triptophenolide (TL). LC-MS analysis \nof leaf extracts confirmed the conversion of TL to TN (Fig. 1B), thereby"
)
EXCERPT_YEAST = (
    "For quantitative assessment, we expressed CYP82D213 with \ncytochrome P450 oxidoreductase 3 (TwPOR3) in BY4741 yeast strain \nusing the pESC-LEU plasmid. When supplemented with TL, TN was also \ndetected in the yeast extract."
)
EXCERPT_NEG = (
    "Mutations at residues G128, L396, and G392 resulted in \ncomplete loss of detectable epoxidation product (Fig. 2A)."
)
EXCERPT_QUANT = (
    "In a 10 mL scale yeast culture fed with 40 μM substrate, this engi­\nneered mutant produced triptonide at a final titer of 1.01 mg⋅L−1, as \nquantified against a standard curve."
)

DECISIONS = {
    # triptophenolide -> triptonide
    "PCYP_EVT_df88d886fb5c0c55": {
        "verdict": "VERIFIED",
        "basis": (
            "The paper demonstrates the reaction experimentally and closes enzyme, substrate and "
            "product within its own data. CYP82D213 of Tripterygium wilfordii was "
            "transiently expressed in tobacco leaves which were then fed with the substrate "
            "triptophenolide, TL, and LC-MS analysis of the leaf extracts confirmed the "
            "conversion of TL to triptonide, TN, in Fig. 1B. The same reaction was reproduced "
            "quantitatively in Saccharomyces cerevisiae BY4741 expressing CYP82D213 together "
            "with the cytochrome P450 oxidoreductase 3, TwPOR3, on the pESC-LEU plasmid, where "
            "supplementation with TL gave TN in the yeast extract, in Fig. 1D, with an empty "
            "vector strain lacking the cytochrome P450 as the control, and the yield was "
            "quantified against a standard curve of the purchased authentic triptonide and "
            "triptophenolide standards. The causal link between the enzyme and the product is "
            "additionally supported by loss-of-function mutants: substitutions at G128, L396 and "
            "G392 gave complete loss of the detectable epoxidation product in Fig. 2A, and the "
            "engineered triple mutant H425Q/L459M/T365R reached a triptonide titer of 1.01 "
            "mg per litre in a 10 mL scale culture fed with 40 micromolar substrate. The "
            "transformation itself is the terminal tri-epoxidation of triptophenolide, forming "
            "the epoxide bridges at C7-C8, C9-C11 and C12-C13."
        ),
        "locator": (
            "PDF p. 1 title, keywords and Abstract; p. 1-2 Introduction, the statement that "
            "CYP82D213 is responsible for catalyzing the formation of tri-epoxides at the "
            "C7-C8, C9-C11 and C12-C13 positions of triptophenolide with the earlier reference "
            "16, and the objective of confirming the activity in tobacco and yeast; p. 2 "
            "Materials and Methods sections 2.1 and 2.2 with the yeast strain BY4741-TwPOR3, the "
            "pESC-LeU and pCAMBIA1300 vectors, the purchase of the triptophenolide and "
            "triptonide chemical standards, the GAL10 and GAL1 promoter constructs and the "
            "feeding of TL to 50 micromolar; p. 2-3 Results section 3.1 with the tobacco "
            "transient expression and the LC-MS confirmation in Fig. 1B, the yeast expression in "
            "Fig. 1C and 1D, and the Fig. 1 caption describing the empty vector control; p. 3-5 "
            "Results section 3.2 with the active site mutagenesis and the loss of detectable "
            "epoxidation product in Fig. 2A; p. 5-7 Results sections 3.3 to 3.6 with the "
            "133 single mutants, the double mutant H425Q/L459M, the triple mutant "
            "H425Q/L459M/T365R in Fig. 5A and 5B, the 1.01 mg per litre scale-up titer, the "
            "substrate repositioning mechanism and Fig. 4C; p. 7 Conclusion; p. 7-8 CRediT "
            "authorship contribution statement, Acknowledgements and References"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP82D213 with triptophenolide "
            "as substrate and triptonide as product. Eligible for G6 review. Record the "
            "transformation as a terminal tri-epoxidation installing three epoxide bridges at "
            "C7-C8, C9-C11 and C12-C13 in one enzyme event, and record that the reaction was "
            "shown both in transiently transformed Nicotiana tabacum leaves and in engineered "
            "S. cerevisiae with the partner reductase TwPOR3, since the electron transfer "
            "partner is required and must not be dropped from the reaction definition. The "
            "engineered variants H425Q/L459M/T365R and the loss-of-function alleles G128A, "
            "L396A and G392A belong to the same event and should be recorded as the mutational "
            "series of this reaction rather than as separate reactions."
        ),
        "limitation": (
            "The reaction is measured in whole cells rather than with a purified enzyme and no "
            "kinetic parameters or turnover number are reported, and the wild-type enzyme has a "
            "very low intrinsic activity so the tobacco experiment rests on a single transient "
            "expression event. Product identification is by LC-MS against the purchased "
            "authentic triptonide standard rather than by isolation and NMR, and the relative "
            "stereochemistry of the three new epoxide centres is not established by the data "
            "reported."
        ),
        "excerpt": EXCERPT,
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
