"""Decisions for P1 remaining-98, PMID 20148030 (CYP90B1, Brachypodium distachyon).

The local PDF is the Brachypodium distachyon genome paper (Nature 463, 2010).
A full-text search returns zero occurrences of 'CYP90B1',
'22-hydroxycampesterol', 'campesterol', '22S', 'docking', 'oxysterol',
'brassinosteroid', 'hydroxylase' or 'oxygenase'; 'P450' occurs once, in the
sentence listing grass-specific gene families.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "20148030"

EXCERPT_P450_MENTION = (
    "Grass-specific genes include trans-\nmembrane receptor protein kinases, glycosyltransferases, "
    "peroxidases\nand P450 proteins (Supplementary Table 7B)."
)

DECISIONS = {
    # campesterol -> (22S)-22-hydroxycampesterol
    "PCYP_EVT_684cc3a986388566": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The local PDF for this PMID is the Brachypodium distachyon genome paper, "
            "Genome sequencing and analysis of the model grass Brachypodium distachyon, "
            "Nature 463, 763-768 (2010). It reports genome assembly, gene prediction, small "
            "RNA profiling, transposable element analysis, comparative genomics with rice and "
            "sorghum, and manual annotation of 2,755 gene models in 97 families. It contains "
            "no CYP90B1, no campesterol, no sterol or oxysterol chemistry, no docking "
            "simulation and no enzyme assay: a full-text search returns zero occurrences of "
            "'CYP90B1', '22-hydroxycampesterol', 'campesterol', '22S', 'docking', "
            "'oxysterol', 'brassinosteroid', 'hydroxylase' and 'oxygenase', while 'P450' "
            "occurs exactly once, in the sentence listing grass-specific gene families "
            "together with receptor kinases, glycosyltransferases and peroxidases. The quoted "
            "text about steric hindrance between the heme plane and the C24-methyl group of "
            "campesterol is not present in this document, so the event cannot be sourced "
            "here. The reaction itself, CYP90B1 catalysing 22-hydroxylation of campesterol, "
            "is an established brassinosteroid biosynthesis step, but this paper is not its "
            "source."
        ),
        "locator": (
            "PDF p. 1 Abstract and 'Genome sequence assembly and annotation'; p. 2 'Between "
            "77 and 84% of gene families ... Grass-specific genes include transmembrane "
            "receptor protein kinases, glycosyltransferases, peroxidases and P450 proteins' "
            "(Supplementary Table 7B) and the manual annotation of 2,755 gene models; p. 5-6 "
            "References and Author Information. Full-text search for CYP90B1, campesterol, "
            "22-hydroxycampesterol, docking, oxysterol and brassinosteroid returns no match."
        ),
        "action": (
            "Remove this PMID as the source for the CYP90B1 campesterol 22-hydroxylation "
            "event and re-source the reaction to the paper that actually characterises "
            "CYP90B1, for example the Arabidopsis CYP90B1 and VDM literature. This genome "
            "paper may still be retained as a source for Brachypodium P450 gene family "
            "annotation and locus information, which is a genuine contribution."
        ),
        "limitation": (
            "The quoted sentence appears to come from a different document, possibly a "
            "supplementary or later version of the paper, and cannot be verified against "
            "this local PDF. Supplementary Tables 1-14 and Supplementary Figs. 1-11 are "
            "cited but not present locally."
        ),
        "excerpt": EXCERPT_P450_MENTION,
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
