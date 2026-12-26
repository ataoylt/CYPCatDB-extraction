"""Decisions for P1 remaining-98, PMID 12351158 (CYP1A2, human/rat hepatocytes).

Evidence read from the local PDF: p.1 abstract and Abbreviations, p.2
Introduction and abstract continuation, p.3 Materials and Methods and Results,
p.7-8 Results and Discussion. The full text was searched for caffeine,
paraxanthine, theophylline, xanthine and demethylation, with zero hits.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "12351158"

EXCERPT_ABSTRACT = (
    "The genotoxic metabolites 2-(hydroxyamino)-\n3,8-dimethylimidazo[4,5-f]quinoxaline "
    "(HONH-MeIQx) and 2-(hydroxyamino)-1-methyl-6-phenylimidazo[4,5-b]pyridine\n"
    "(HONH-PhIP), which are formed by cytochrome P4501A2 (CYP1A2), were detected as stable "
    "N2-glucuronide and N2- and\nN3-glucuronide conjugates, respectively."
)
EXCERPT_COMPOUNDS = (
    "The metabolism of 2-amino-3,8-dimethylimidazo[4,5-f]quinoxaline (MeIQx) and 2-amino-1-methyl-6-phenylimidazo\n"
    "[4,5-b]pyridine (PhIP) was investigated in primary human and rat hepatocytes."
)

DECISIONS = {
    # caffeine -> paraxanthine
    "PCYP_EVT_053e7c8b0174419f": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "This paper does not address caffeine metabolism at all. Its subject is the "
            "metabolism of the heterocyclic aromatic amines MeIQx and PhIP in primary human "
            "and rat hepatocytes, with CYP1A2 N-oxidation to the genotoxic hydroxyamines "
            "HONH-MeIQx and HONH-PhIP, their glucuronide and sulfate conjugates, the "
            "5-hydroxy and 7-oxo derivatives of MeIQx, and the novel CYP1A2-derived "
            "metabolite IQx-8-COOH, and with rat CYP1A2 shown to differ from the human "
            "ortholog in 4'-hydroxylation of PhIP. A full-text search of the PDF returns "
            "zero occurrences of caffeine, paraxanthine, theophylline, xanthine, "
            "1,3,7-trimethylxanthine or demethylation, so the claimed caffeine "
            "3-demethylation to paraxanthine is neither measured nor discussed. The "
            "reaction itself is a well-established CYP1A2 reaction, but this paper cannot "
            "be its source."
        ),
        "locator": (
            "PDF p. 1 Abstract and Abbreviations (CYP1A2, HONH-MeIQx, HONH-PhIP, IQx-8-COOH "
            "and the full metabolite list, none of which concerns caffeine); p. 2 "
            "Introduction (N-oxidation of MeIQx and PhIP by CYP1A2, CYP1A1 and CYP1B1); "
            "p. 3 Materials and Methods, hepatocyte isolation and culture, and Results; "
            "p. 7-8 Results and Discussion on interspecies differences in regioselectivity. "
            "Full-text search for caffeine, paraxanthine, theophylline, xanthine and "
            "demethylation returns no match."
        ),
        "action": (
            "Remove this PMID as the source for the caffeine to paraxanthine event and "
            "re-source the reaction to a paper that actually measures caffeine 3-O-"
            "demethylation, for example a reconstituted or microsomal CYP1A2 caffeine "
            "metabolism study. Keep the enzyme and the reaction as chemically valid; only "
            "the citation is wrong."
        ),
        "limitation": (
            "The paper concerns carcinogen metabolism in primary hepatocytes, and CYP1A2 is "
            "identified here through mechanism-based inhibition by furafylline and "
            "induction by 3-methylcholanthrene rather than through recombinant enzyme, so "
            "even the CYP1A2 attribution in this paper is indirect for individual "
            "metabolites."
        ),
        "excerpt": EXCERPT_ABSTRACT,
        "page": 1,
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
