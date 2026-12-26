"""Decisions for P1 remaining-98, PMID 20150424 (CYP71P1 / SL, Oryza sativa).

Evidence read from the local PDF: p.1 abstract, p.3 Methods ('Measurement of SL
Activities', baculovirus expression, reconstitution, HPLC) and Results ('SL
Belongs to the CYP71 Family'), p.4 Results ('SL Protein Possesses Tryptamine
5-Hydroxylase Activity', Fig. 2A-C), p.5-6 Discussion.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "20150424"

EXCERPT_HPLC = (
    "HPLC analy-\nsis of the reaction products showed a specific peak at the same\nretention time as "
    "that of serotonin when fractions containing\nthe wild type SL protein, but not the SL-G455D "
    "mutant protein,\nwere used (Fig. 2C)."
)
EXCERPT_KINETICS = (
    "The SL protein catalyzed the 5-hydroxyla-\ntion of tryptamine with a high affinity and "
    "efficiency (Km \n7.3 0.8 µM and kcat 45 1.5 min1), although the SL\nprotein did not "
    "metabolize tryptophan, indole 3-acetic acid, or\ntyramine."
)
EXCERPT_CONCLUSION = (
    "Thus,\nit is likely that the SL protein is tryptamine\n5-hydroxylase that catalyzes the "
    "conversion of tryptamine to\nserotonin."
)
EXCERPT_P450 = (
    "The microsomal fractions from insect cells ex-\npressing the recombinant SL proteins were used "
    "in enzyme\nassays with tryptamine as the potential substrate."
)

DECISIONS = {
    # tryptamine -> serotonin
    "PCYP_EVT_b551b33502809b71": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed by a single coherent experiment. The SL gene of rice was "
            "cloned and shown to encode CYP71P1, and recombinant SL protein was produced by "
            "baculovirus expression in Spodoptera frugiperda Sf9 cells; the microsomal "
            "fractions gave a cytochrome P450-specific reduced CO difference spectrum with an "
            "absorption peak at 450 nm, whereas the heme-binding mutant SL-G455D gave no such "
            "spectrum. With purified Arabidopsis NADPH-P450 reductase and NADPH, 100 uM "
            "tryptamine was converted to a product whose HPLC peak had the same retention time "
            "as authentic serotonin, and this peak was absent with the SL-G455D mutant "
            "fractions (Fig. 2C). The enzyme is characterised as a tryptamine 5-hydroxylase "
            "with Km 7.3 uM and kcat 45 per min, and it did not metabolize tryptophan, indole "
            "3-acetic acid or tyramine. Enzyme member, substrate, product, position of "
            "hydroxylation and direction are all established within this paper."
        ),
        "locator": (
            "PDF p. 3 Methods, 'Measurement of SL Activities' (baculovirus expression, "
            "microsomal preparation, reconstitution with NADPH-P450 reductase and NADPH, "
            "HPLC with authentic retention times of 6.5 min for serotonin and 14.5 min for "
            "tryptamine, LC-MS confirmation) and Results, 'SL Belongs to the CYP71 Family'; "
            "p. 4 Results, 'SL Protein Possesses Tryptamine 5-Hydroxylase Activity', Fig. 2A-2C "
            "including the CO difference spectrum and the HPLC product profile; p. 5-6 "
            "Discussion"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP71P1 with tryptamine as "
            "substrate and serotonin as product. Eligible for G6 review. Record the SL gene "
            "name alongside CYP71P1 and note that the activity was measured with the "
            "recombinant enzyme rather than in planta."
        ),
        "limitation": (
            "The enzyme was assayed as baculovirus-expressed microsomal protein, not "
            "purified, and the product identity rests on HPLC retention time against an "
            "authentic serotonin standard plus the previously published LC-MS procedure, "
            "rather than on isolation and NMR of the product. Supplemental Tables S1-S2 and "
            "Figs. S1-S3 are cited but not present in the local PDF."
        ),
        "excerpt": EXCERPT_HPLC,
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
