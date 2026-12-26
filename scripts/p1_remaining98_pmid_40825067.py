"""Decisions for P1 remaining-98, PMID 40825067 (MpSOS / MpCYP1, M. parvifolia).

Evidence read from the local PDF: p.9 Results (correlation and candidate
identification), p.10 Results and Fig. 6 legend (N. benthamiana feeding assays),
p.11 Results (substrate stereochemistry, controls, renaming of MpCYP1 as
MpSOS), p.12 Discussion.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40825067"

EXCERPT_SUBSTRATE_STEREO = (
    "Thus, \n(3R)-epi-ajmalicine, not (3S) ajmalicine, is the substrate for  MpCYP1."
)
EXCERPT_MSMS_STANDARDS = (
    "The MS/MS  spectra of the products were identical to the authentic standards  "
    "mitraphylline and isomitraphylline"
)
EXCERPT_COSEXPRESSION = (
    "The spirooxindole  formation activity was observed only when MpAO, MpDAR, and \n"
    "MpCYP1 were co-expressed in N. benthamiana."
)
EXCERPT_RENAMED = (
    "MpCYP1 was, therefore, designated as M. parvifolia spirooxindole \nsynthase (MpSOS)"
)

DECISIONS = {
    # (3R)-epi-ajmalicine -> isomitraphylline
    "PCYP_EVT_04ffec6491d1824e": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed experimentally. M. parvifolia candidate CYPs of the "
            "CYP71AU subfamily were co-expressed with MpAO and MpDAR in Nicotiana "
            "benthamiana and fed (3S)-ajmalicine; the two-step reduction by MpAO and "
            "MpDAR generates (3R)-epi-ajmalicine, which MpCYP1 then oxidises by 16 amu to "
            "mitraphylline and isomitraphylline. Extracted ion chromatograms for m/z 369 "
            "resolved mitraphylline at retention time 2.63 min and isomitraphylline at "
            "2.45 min, and the MS/MS spectra of the products were identical to the "
            "authentic standards of both alkaloids (Fig. 6C, Supplementary Fig. S14). "
            "The paper also establishes the substrate stereochemistry explicitly: "
            "(3R)-epi-ajmalicine rather than (3S)-ajmalicine is the substrate for "
            "MpCYP1, and the enzyme was renamed M. parvifolia spirooxindole synthase, "
            "MpSOS. The enzyme member identity, substrate, product and direction are "
            "therefore all established within this paper."
        ),
        "locator": (
            "PDF p. 9 Results, 'The biosynthesis of mitraphylline and its isomer in M. "
            "parvifolia'; p. 10 Results, feeding of (3S)-ajmalicine and formation of "
            "mitraphylline and isomitraphylline, Fig. 6A-C and the Fig. 6 legend "
            "(EIC for m/z 353 and 369, retention times 3.39, 4.41, 2.63 and 2.45 min); "
            "p. 11 Results, substrate stereochemistry and renaming as MpSOS; p. 12 "
            "Discussion"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for MpSOS (MpCYP1, CYP71AU "
            "subfamily) with (3R)-epi-ajmalicine as substrate and isomitraphylline as "
            "product. Eligible for G6 review. Replace the generic enzyme label 'CYP71' "
            "with the named member MpSOS, and record that the reaction requires the "
            "MpAO and MpDAR upstream pair to supply the (3R) substrate."
        ),
        "limitation": (
            "The enzyme was assayed by transient co-expression in Nicotiana benthamiana "
            "rather than as a purified protein, and the assay is a three-enzyme cascade, "
            "so MpSOS activity is only observed when MpAO and MpDAR are present. "
            "Supplementary Figs. S14-S23 and Supplementary Tables S10-S12 are cited but "
            "not present in the local PDF, so the MS/MS spectra against the authentic "
            "standards cannot be re-read locally."
        ),
        "excerpt": EXCERPT_SUBSTRATE_STEREO,
        "page": 11,
    },
    # ajmalicine -> mitraphylline
    "PCYP_EVT_51a37f72b5b89475": {
        "verdict": "PARTIAL",
        "basis": (
            "The product half of this reaction is fully established: mitraphylline is "
            "produced by the MpAO/MpDAR/MpSOS cascade in N. benthamiana, resolved at "
            "retention time 2.63 min, with MS/MS identical to the authentic mitraphylline "
            "standard (Fig. 6C). What is not established is the substrate as written. The "
            "paper is emphatic that the substrate for MpSOS is (3R)-epi-ajmalicine and "
            "explicitly not (3S)-ajmalicine, and it reports that assaying MpCYP1 alone "
            "with (3S)-ajmalicine or other (3S) substrates produced no spirooxindole at "
            "all (Fig. 6C). The event names the substrate simply as 'ajmalicine' with no "
            "stereochemical designation, and the two ajmalicine stereoisomers used in "
            "the assay were deliberately distinguished by the authors. Reading the row as "
            "the (3S) isomer would contradict the paper, while reading it as the (3R) "
            "epimer goes beyond what the substrate field states. The transformation and "
            "the product are solid, but the substrate identity carries a specific "
            "unresolved ambiguity."
        ),
        "locator": (
            "PDF p. 10 Results, formation of mitraphylline and isomitraphylline, Fig. 6A-C "
            "and the Fig. 6 legend (EIC m/z 369, mitraphylline RT 2.63 min, isomitraphylline "
            "RT 2.45 min); p. 11 Results, 'Assay of MpCYP1 with (3S)-ajmalicine or other "
            "(3S) substrates alone did not produce any spirooxindole (Fig. 6C)' and the "
            "substrate stereochemistry statement; p. 7 Results, 'MIA accumulation and "
            "differential gene expression', ajmalicine isomer quantification, Fig. 5A"
        ),
        "action": (
            "Keep as PARTIAL until the substrate stereochemistry is fixed to (3R)-epi-"
            "ajmalicine. Do not admit to G6 while the substrate field is ambiguous, and "
            "do not merge with the isomitraphylline row as a single reaction without "
            "recording that they are the two products of one substrate. Replace the "
            "generic enzyme label 'CYP71' with MpSOS."
        ),
        "limitation": (
            "The ajmalicine stereoisomers were resolved by retention time and MS/MS in "
            "the metabolite profiling, but the event substrate field carries no such "
            "designation, so the mapping cannot be made unambiguous from the event "
            "record alone. Supplementary Fig. S14 and Supplementary Tables S10-S11 are "
            "not in the local PDF."
        ),
        "excerpt": EXCERPT_MSMS_STANDARDS,
        "page": 11,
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
