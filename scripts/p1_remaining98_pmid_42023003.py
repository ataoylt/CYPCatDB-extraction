"""Decisions for P1 remaining-98, PMID 42023003 (CYP20-3, Arabidopsis thaliana).

Evidence read from the local PDF: p.1 title and Abstract, p.2 Results with the
wound and elevated-CO2 response and the Abbreviations list defining CYP20-3,
p.3-11 Results and Discussion on photosynthesis, redox state and jasmonate
signalling, p.12-13 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "42023003"

EXCERPT_QUOTE = (
    "In mechanically damaged leaves of arabidopsis grown at eCO2, the increased flux through the pETC may lead to higher reduction of "
    "CYP20-3, increasing its binding to wound-associated increases in OPDA"
)
EXCERPT_ABBREV = (
    "CYP20-3, cyclophilin 20-3"
)
EXCERPT_CIP = (
    "Dominguez-Solis, J. R., He, Z., Lima, A., Ting, J., Buchanan, B. B., and Luan, S. (2008). A cyclophilin links redox and light signals "
    "to cysteine biosynthesis and stress responses in chloroplasts."
)

DECISIONS = {
    # 12-oxo-phytodienoic acid -> 12-oxo-phytodienoic acid
    "PCYP_EVT_4f2c7b5131c22b3d": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The name CYP20-3 in this paper denotes the chloroplast cyclophilin CYP20-3 and "
            "not a cytochrome P450. The paper defines it explicitly in its Abbreviations list "
            "as 'CYP20-3, cyclophilin 20-3', and the preserved quote concerns the reduction of "
            "this cyclophilin in the photosynthetic electron transport chain and its binding "
            "to the wound-associated increase in OPDA, which is a redox and protein-interaction "
            "statement rather than an enzyme reaction. The paper contains no OPDA isomerase "
            "characterisation, no 'OPDA isomerase' or '13-OPDA' occurrence anywhere, and no "
            "heterologous expression, no substrate addition and no product detection for a "
            "conversion of 12-oxo-phytodienoic acid. The enzyme identity of the event is "
            "therefore wrong at the level of the protein family itself: the plant enzyme that "
            "isomises 12-oxo-phytodienoic acid is a CYP74-family P450, not the cyclophilin "
            "CYP20-3 that this paper describes."
        ),
        "locator": (
            "PDF p. 1 title and Abstract; p. 2 Results, the wound and elevated-CO2 passage "
            "'the increased flux through the pETC may lead to higher reduction of CYP20-3, "
            "increasing its binding to wound-associated increases in OPDA' and the Abbreviations "
            "list defining 'CYP20-3, cyclophilin 20-3'; p. 3-11 Results and Discussion on "
            "chloroplast redox state, ascorbate and jasmonate signalling; p. 12-13 References, "
            "including Dominguez-Solis et al. 2008 on the cyclophilin"
        ),
        "action": (
            "Reject this pairing and re-route the event to a source that characterises the "
            "CYP74-family 12-oxo-phytodienoic acid isomerase, for example the Arabidopsis "
            "OPR3 or CYP74C1 work. Flag the naming collision explicitly, since 'CYP20-3' in "
            "this paper is a cyclophilin and 'CYP20' in the P450 nomenclature is a completely "
            "different protein, and apply the same check to any other event whose enzyme "
            "label could collide with a non-P450 protein family name."
        ),
        "limitation": (
            "The paper is a physiological study of the wound and elevated-CO2 response of "
            "Arabidopsis. It provides no enzyme purification, no catalysis and no product "
            "identification for any OPDA transformation, and the recorded quote is about "
            "redox state and protein binding rather than a chemical conversion."
        ),
        "excerpt": EXCERPT_QUOTE,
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
