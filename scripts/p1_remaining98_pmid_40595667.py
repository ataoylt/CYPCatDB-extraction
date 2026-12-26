"""Decisions for P1 remaining-98, PMID 40595667 (CYP93A1, Aconitum coreanum / A. carmicaelii).

Evidence read from the local PDF: p.5 Results 'Multifunctional P450s from Aconitum
spp. enable biosynthesis of cryptic atiserenoids', Fig. 2 caption, p.6-7 Results
(LC-MS and GC-MS of the 14 functional P450s and NMR elucidation of A4-18 and
K9-11), p.8-10 Results and Discussion, p.12 Methods.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40595667"

EXCERPT_MAIN = (
    "Notably, AcoCYP93A1 and Aco-\nCYP725A1 could oxidize 2 at three and four distinct sites to generate A8-10 and A7, 13, 15, respectively, "
    "when coexpressed with genes for synthesizing 2 in N. benthamiana."
)
EXCERPT_SCOPE = (
    "The 14 functional P450s belong to seven diverse CYP subfamilies\nspanning across the CYP71, 85 and 72 clans, including CYP93A, CYP71A, "
    "CYP701A, CYP725A, CYP82C. CYP716B and CYP72A"
)
EXCERPT_NMR = (
    "We \nsuccessfully isolated 18 oxidized products of 2 and 3 for NMR-based\nstructural elucidation."
)

DECISIONS = {
    # isoflavone -> hydroxyisoflavanone
    "PCYP_EVT_2bbeba7374d1bfe8": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The paper is a diterpenoid biosynthesis study of Aconitum coreanum and "
            "Aconitum carmicaelii. The preserved quote is its own accurate statement, but it "
            "describes the oxidation of the diterpene scaffold ent-atiserene by the "
            "multifunctional P450s AcoCYP93A1 and AcoCYP725A1 in N. benthamiana, generating "
            "the atiserenoids A8-10 and A7, 13, 15, with the site selectivity established by "
            "LC-MS, GC-MS and NMR elucidation of 18 isolated products. A full-text search of "
            "the paper returns zero occurrences of 'isoflavone' and zero of 'isoflavanone', "
            "so neither the substrate nor the product of the recorded event exists anywhere "
            "in this article. The CYP93A sub-family is indeed also known for isoflavonoid 3-"
            "hydroxylases in other species, but in this paper AcaCYP93A1 and AcoCYP93A1 are "
            "diterpene oxidases acting on ent-atiserene and ent-kaurene, not on isoflavone. "
            "The substrate, the product and the chemical context of the event are all "
            "materially wrong for this source."
        ),
        "locator": (
            "PDF p. 5 Results, 'Multifunctional P450s from Aconitum spp. enable biosynthesis of "
            "cryptic atiserenoids' (screening of 58 coexpressed P450s on ent-kaurene and "
            "ent-atiserene in N. benthamiana, LC-MS and GC-MS analysis, combinatorial "
            "co-expression with AcoCYP725A1, Fig. 2 caption and Fig. 3); p. 6-7 Results, "
            "isolation of 18 oxidized products for NMR structural elucidation and the "
            "assignment of oxidation sites C3, C15, C16, C17, C18, C19 and C20; p. 8-10 "
            "Results and Discussion on multifunctionality of AcoCYP93A1 and AcoCYP725A1; "
            "p. 12 Methods"
        ),
        "action": (
            "Reject this pairing. Re-route the event to a genuine isoflavone 3-hydroxylase "
            "source, for example a Glycyrrhiza glabrate or Glycyrrhiza uralensis CYP93A1 "
            "characterisation, and keep this paper for the diterpene reactions it really "
            "establishes, AcaCYP93A1 and AcoCYP93A1 acting on ent-atiserene and "
            "ent-kaurene. The sub-family name CYP93A alone is not sufficient grounds to "
            "attach an isoflavone reaction to this paper."
        ),
        "limitation": (
            "The paper contains no flavonoid, isoflavone or isoflavanone chemistry of any "
            "kind. Its CYP93A members are diterpene oxidases, and their products were "
            "characterised as atiserenoid and kaurenoid diterpenes by NMR, so the substrate "
            "class of the event is contradicted rather than merely unaddressed."
        ),
        "excerpt": EXCERPT_MAIN,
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
