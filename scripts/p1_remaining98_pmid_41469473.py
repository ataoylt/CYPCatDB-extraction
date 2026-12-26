"""Decisions for P1 remaining-98, PMID 41469473 (SSR2 sterol side chain reductase, tomato and potato).

Evidence read from the local PDF: p.1 title and Abstract on the GAME9 transcription factor
controlling steroidal glycoalkaloid biosynthesis, p.2 Introduction with the Sawai et al.
statement on SSR2 D24(25) reductase activity, p.2-4 Results on the co-expression network
analysis and the RNA in situ hybridisation, p.4-6 Results with the GAME9 knockdown and
overexpression lines, the metabolite profiling of the sterol intermediates and the gene set
analysis, p.7-8 Results with the transactivation assays and the electrophoretic mobility
shift assays, p.9-11 Discussion, p.11-14 Materials and Methods, p.14-18 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41469473"

EXCERPT = (
    "Recent work reported one of the four\ngenes, namely SSR2, a sterol side chain reductase catalyzing the\nﬁrst committed step towards cholesterol formation in the\n"
    "Solanaceae19 (the conversion of cycloartenol to cycloartanol;\nFig. 6)."
)
EXCERPT_SAWAI = (
    "Sawai et al.19 demonstrated\nthat STEROL SIDE CHAIN REDUCTASE 2 (SSR2) exhibits\nD24(25)\nreductase\nactivity\nthat\nconverts\ncycloartenol\nto\ncycloartanol in the ﬁrst committed step towards cholesterol\nformation."
)
EXCERPT_EMSA = (
    "Electrophoretic mobility shift assays (EMSA) were further performed to determine the in vitro binding of GAME9 to its putative binding sites in C5-SD and SSR2 promoters."
)

DECISIONS = {
    # cycloartenol -> cycloartanol
    "PCYP_EVT_a8b90f33ed6af4a3": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "Two independent problems prevent this from standing as a cytochrome P450 catalytic "
            "reaction. First, the catalyst is not a cytochrome P450: SSR2 is a sterol side chain "
            "reductase, an NADPH-dependent reductase of the delta-24(25) double bond, and the "
            "paper itself says so in the sentence that is retained, naming it a sterol side chain "
            "reductase. A record of this kind cannot be admitted to a cytochrome P450 reaction "
            "set regardless of the chemical correctness of the transformation. Second, this "
            "paper contains no catalytic experiment for SSR2: the retained sentence is "
            "explicitly introduced as Recent work reported and cites reference 19, Sawai et al., "
            "and the Introduction states in the same way that Sawai et al. demonstrated that "
            "SSR2 exhibits D24(25) reductase activity converting cycloartenol to cycloartanol. "
            "What the paper itself contributes for SSR2 is co-expression, the observation that "
            "SSR2 is co-expressed with GAME9 in both tomato and potato and that its transcript "
            "changes in the knockdown and overexpression lines, together with the metabolite "
            "profiling of the cholesterol-pathway intermediates. The four occurrences of in "
            "vitro in the document all refer to the electrophoretic mobility shift assay with "
            "purified GAME9 and SlMYC2 proteins or to in vitro transcription for the RNA "
            "probe, never to an enzyme reaction."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, the GAME9 knockdown and overexpression altering the "
            "expression of the cholesterol biosynthesis gene SSR2 and the levels of the sterol "
            "intermediates; p. 2 Introduction, the statement that Sawai et al. demonstrated the "
            "D24(25) reductase activity of SSR2 converting cycloartenol to cycloartanol and the "
            "contrasting role of SMT1; p. 2-4 Results on the Cytoscape co-expression network, "
            "the co-expression of CAS and SSR2 with GAME9 in Fig. 1a and Supplementary Data 1, "
            "and the RNA in situ hybridisation; p. 4-6 Results with the GAME9 knockdown and "
            "overexpression lines, the metabolite profiling and the gene set analysis in "
            "Supplementary Table 4; p. 6 Results, the passage beginning 'Recent work reported "
            "one of the four genes, namely SSR2' in Fig. 6; p. 7-8 Results with the dual "
            "luciferase transactivation assays and the electrophoretic mobility shift assays on "
            "the C5-SD and SSR2 promoters in Fig. 8d; p. 9-11 Discussion; p. 11-14 Materials and "
            "Methods; p. 14-18 References"
        ),
        "action": (
            "Remove this event from the cytochrome P450 catalytic-reaction pool. The catalyst is "
            "a sterol side chain reductase and not a P450, and it should be handled in a "
            "non-P450 enzyme table, where the transformation cycloartenol to cycloartanol is "
            "chemically correct and can be credited to the paper that actually demonstrates it, "
            "Sawai et al. in reference 19. The paper under review here should be retained only "
            "as evidence that SSR2 is a GAME9-responsive cholesterol-pathway gene, which is a "
            "transcriptional relationship and not a catalysis. Do not promote the present record "
            "under any P450 evidence tier."
        ),
        "limitation": (
            "The document contains no enzyme reaction for SSR2, no expression of the protein and "
            "no measurement of a cycloartenol to cycloartanol conversion, so the recorded "
            "transformation is supported here only by a citation to another group and by "
            "expression correlations."
        ),
        "excerpt": EXCERPT,
        "page": 6,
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
