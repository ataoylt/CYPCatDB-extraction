"""Decisions for P1 remaining-98, PMID 37007471 (CloA clavine oxidase, Claviceps purpurea).

Evidence read from the local PDF: p.1 title, Abstract and Introduction with the historical
microsomal evidence for the agroclavine to elymoclavine oxidation and the disruption of
cloA, p.2 Materials and Methods on the synthesis and cloning of CloA, the yeast expression
and the LC-MS and targeted MS/MS methods with the commercial standards, p.3 Results
section 3.1 on the sequence similarity network and the selection of fifteen orthologs,
p.3-5 Results section 3.2 on the cofactor optimisation with 5-ALA and FeCl3 and Table 1,
p.5 Results section 3.3 on the ortholog screen, the AT5 and 9Hypo single-oxidation and
double-oxidation phenotypes in Table 2, and Fig. 4, p.6-7 Results sections 3.4 to 3.6 on
the Phyre2 modelling and the chimeric AT5 variants with Tables 3 and 4, p.8-9 Summary and
References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "37007471"

EXCERPT = (
    "AT5\n0.412 (± 0.185)\n2.75 (± 0.098)\nN.D*\n9Hypo\nN.D*\n2.23 (± 0.173)\n0.174 (± 0.014)"
)
EXCERPT_CONTROL = (
    "pYES2\n4.12 (± 0.263)\nN.D*\nN.D*\n"
)
EXCERPT_SCREEN = (
    "found that 8 of\nthe 15 displayed activity on agroclavine. More interestingly, of the 8 active orthologs, 5 were able to produce lysergic acid and elymoclavine, \n"
    "while the remaining three were limited to producing elymoclavine."
)
EXCERPT_METHODS = (
    "Determination of compound identities was performed by the \ncomparison of retention time and MS/MS product ion spectrum \nagainst commercially obtainable standards where available (D-lysergic \n"
    "acid; Chiron; agroclavine; Chiron/Toronto Research Chemicals; \nelymoclavine; Toronto Research Chemicals; lysergol; Toronto \nResearch Chemicals)."
)

DECISIONS = {
    # agroclavin -> elymoclavin
    "PCYP_EVT_88690268ac21563a": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is realised experimentally in this paper and quantified. Fifteen CloA "
            "orthologues were selected from an EFI-EST sequence similarity network and expressed "
            "individually in Saccharomyces cerevisiae under the inducible GAL1 promoter with "
            "5-aminolevulinic acid and iron chloride added to overcome heme depletion. Screening "
            "found eight orthologues with activity on agroclavine, and of those five produced "
            "both lysergic acid and elymoclavine while three were limited to producing "
            "elymoclavine. Table 2 gives the quantitative closure for the single-oxidation "
            "orthologue AT5: the agroclavine concentration fell from 4.12 plus or minus 0.263 "
            "micromolar per OD600 in the empty-vector pYES2 control to 0.412 plus or minus 0.185 "
            "in the AT5 strain, while elymoclavine accumulated at 2.75 plus or minus 0.098 "
            "micromolar per OD600 and lysergic acid was not detectable. The empty-vector control "
            "produces neither elymoclavine nor lysergic acid, so the substrate consumption and "
            "the product appearance are both enzyme-dependent. Product identity was established "
            "by liquid chromatography with targeted MS/MS, comparing retention time and "
            "fragmentation pattern against commercial agroclavine, elymoclavine, lysergic acid and "
            "lysergol standards, and the target masses were set at 239.1543, 269.1285 and "
            "255.1492. Enzyme member, substrate, product and direction are therefore all closed "
            "within this paper."
        ),
        "locator": (
            "PDF p. 1 title, Abstract and Introduction, including the historical microsomal "
            "evidence for the NADPH- and oxygen-dependent agroclavine oxidation and the "
            "accumulation of agroclavine and elymoclavine on cloA disruption; p. 2 Materials and "
            "Methods, the synthesis and cloning of CloA, the yeast transformation and expression "
            "conditions, and the LC-MS and targeted MS/MS methods with the commercial standards "
            "and the target masses; p. 3 Results section 3.1, the EFI-EST sequence similarity "
            "network in Fig. 2 and the selection of the fifteen orthologues including AT5 and "
            "9Hypo; p. 3-5 Results section 3.2 on the 5-ALA and FeCl3 cofactor optimisation with "
            "Fig. 3 and Table 1; p. 5 Results section 3.3, the ortholog screen and Table 2 with "
            "the AT5, 9Hypo, pYES2 and AT5 9Hypo rows, and Fig. 4; p. 6-7 Results sections 3.4 to "
            "3.6 on the Phyre2 modelling and the additional AT5 chimeras with Tables 3 and 4 and "
            "Fig. 7; p. 8-9 Summary and References"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for the clavine oxidase CloA with "
            "agroclavine as substrate and elymoclavine as product. Eligible for G6 review. Record "
            "that the enzyme is a fungal P450 from Claviceps purpurea and its orthologues, not a "
            "plant enzyme, that the reaction is the first of a two-step oxidation in which the "
            "second step to lysergic acid is performed only by some orthologues, and that the "
            "single-oxidation AT5 orthologue is the specific enzyme demonstrated to give "
            "elymoclavine as its sole detected product. The enzyme identifier recorded as cloA "
            "is a gene-family name and should be expanded to the specific orthologue, and the "
            "second oxidation step to lysergic acid should be registered as a separate event "
            "with the double-oxidation orthologues such as Cpur and 9Hypo."
        ),
        "limitation": (
            "The reaction is measured in a whole-cell yeast expression system read out by "
            "LC-MS, so the substrate is not dosed to a defined concentration in a purified "
            "enzyme system and no kinetic parameters or turnover numbers are given. The elymoclavine "
            "assignment rests on retention time and MS/MS against a commercial standard rather "
            "than on isolation and NMR. The enzyme is a membrane-bound P450 coexpressed in yeast "
            "without a deliberately supplied reductase, so the electron donor is not controlled."
        ),
        "excerpt": EXCERPT,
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
