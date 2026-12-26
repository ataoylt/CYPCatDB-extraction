"""Decisions for P1 remaining-98, PMID 22838966 (FNSII / CYP93G3, Sorghum bicolor).

Evidence read from the local PDF: p.8 Results (FNSII upregulation and the
background statement with reference [33]) and the Fig. 4 legend.
This paper is a transcriptome study; it does not assay the reaction.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "22838966"

EXCERPT_FNSII = (
    "FNSII is a\ncytochrome P450 protein (CYP93G3) that converts fla-"
)
EXCERPT_FIG4 = (
    "FNSII converts\nnaringenin to flavone through the formation of 2-hydroxyflavanones."
)

DECISIONS = {
    # naringenin -> 2-hydroxynaringenin
    "PCYP_EVT_271e79880566fd8f": {
        "verdict": "SECONDARY",
        "basis": (
            "This is a transcriptome study of sorghum secondary metabolism after "
            "Bipolaris sorghicola infection. It reports that the FNSII gene "
            "Sb02g000220.1 was upregulated among four putative paralogs by RNA-seq "
            "(Fig. 4B), and states in the Results that FNSII is a cytochrome P450 "
            "(CYP93G3) converting flavanones to flavones through 2-hydroxyflavanones, "
            "citing reference [33] for that function. The reaction assignment is "
            "therefore background cited from another study. The paper contains no "
            "enzyme assay, no recombinant protein, no substrate challenge with "
            "naringenin and no product detection for 2-hydroxynaringenin. The 2-hydroxy-"
            "flavanone step exists only inside a pathway schematic (Fig. 4a) drawn to "
            "explain the metabolite profile, and Fig. 4d is a TLC of apigeninidin, an "
            "unrelated anthocyanidin."
        ),
        "locator": (
            "PDF p. 8 Results, 'The FNSII gene Sb02g000220.1 was upregulated among four "
            "putative paralogs (Figure 4B)', with function statement citing reference "
            "[33]; p. 7 Fig. 4a pathway schematic and Fig. 4b expression bars; p. 8 "
            "Fig. 4 legend"
        ),
        "action": (
            "Do not count as a catalytic reaction for CYP93G3. It may be retained only "
            "as a literature association, and it must not be relabelled as "
            "ORIGINAL_PDF evidence. If the reaction is wanted as a catalytic Event, it "
            "needs the primary enzymatic source behind reference [33]."
        ),
        "limitation": (
            "The decisive reference [33] is not included in the local PDF, so the primary "
            "experimental report for this conversion cannot be inspected here. The "
            "supplemental expression tables are cited but not present locally."
        ),
        "excerpt": EXCERPT_FNSII,
        "page": 8,
    },
    # naringenin -> flavone
    "PCYP_EVT_9b01d8bf8cbd904e": {
        "verdict": "SECONDARY",
        "basis": (
            "The naringenin to flavone step is stated only as background in the Results "
            "and drawn in the Fig. 4a pathway schematic, with the underlying function "
            "attributed to reference [33]. The study itself provides transcript "
            "abundance for FNSII genes and a TLC detection of apigeninidin in infected "
            "sorghum leaves; it contains no flavone detection, no enzymatic assay and no "
            "product identification for flavone. Both events of this paper therefore rest "
            "on the same cited background statement, which is why they receive the same "
            "tier."
        ),
        "locator": (
            "PDF p. 8 Results, FNSII paragraph with reference [33]; p. 7 Fig. 4a "
            "schematic; p. 8 Fig. 4 legend (FNSII converts naringenin to flavone through "
            "the formation of 2-hydroxyflavanones)"
        ),
        "action": (
            "Do not count as a catalytic reaction for CYP93G3. Retain as literature "
            "association only, and route any claim to the primary source behind "
            "reference [33]."
        ),
        "limitation": (
            "Reference [33] and the supplemental expression tables are not in the local "
            "PDF. Figure 4a is a hand-drawn pathway schematic, not experimental data."
        ),
        "excerpt": EXCERPT_FIG4,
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
