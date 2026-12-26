"""Decisions for P1 remaining-98, PMID 36821810 (AaCYP88A154, Ailanthus altissima).

Evidence read from the local PDF: p.1 title, Abstract and Introduction, p.2-3 Results
on the RNA-seq self-organizing map analysis and the functional screening of the oxidoreductase
candidates, p.4 Results 'Epoxidation of Melianol (8) by AaCYP88A154' with the LC-MS
consumption of melianol and the new peaks at m/z 511, the m-CPBA chemical control, the NMR
structure elucidation of 9 and 10, and the conclusion that AaCYP88A154 is the epoxidase,
p.5 Results on the isomerases AaISM1 and AaISM2, p.6-7 Discussion, p.8-11 Materials and
Methods and Supporting Information description, p.12-13 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "36821810"

EXCERPT = (
    "Gratifyingly, co-expression of\none candidate gene (AaCYP88A154), encoding a cytochrome\nP450 monooxygenase, showed a clear decrease of melianol (8)\n"
    "compared to controls and other samples (Figure 3), whereas\nall other candidates showed no or inconsistent activity on\nmelianol (8) or its precursors 6 or 7."
)
EXCERPT_CONTROL = (
    "Indeed, analysis of the reaction proﬁle showed\nthe complete disappearance of 8 and the same three peaks as judged by retention times and\nmass spectra (Figure 3A)."
)
EXCERPT_CONCLUSION = (
    "we conclude that the epoxidase AaCYP88A154 catalyzes a central step in the\nbiosynthetic pathway of apoprotolimonoids, quassinoids, and\nlimonoids, and that 7,8-epoxymelianol (9) and isomeliandiol\n"
    "(10) are true biosynthetic intermediates that have so far been\noverlooked due to their instability and rapid conversion."
)
EXCERPT_NMR = (
    "We succeeded to purify 9 and 10 as mixtures of lactol epimers and fully elucidate their structures\nby NMR spectroscopy (Figure 3B)."
)

DECISIONS = {
    # melianol -> 7,8-epoxymelianol
    "PCYP_EVT_b140a46c97f7d529": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is realised experimentally in this paper and the product is fully "
            "structurally established. Melianol, compound 8, was generated in situ in Nicotiana "
            "benthamiana by co-expressing the melianol biosynthetic genes AaOSC2, AaCYP71CD4 and "
            "AaCYP71BQ17 together with the mevalonate pathway genes, and the twenty oxidoreductase "
            "candidates were screened against it. Co-expression of AaCYP88A154, encoding a "
            "cytochrome P450 monooxygenase, gave a clear decrease of melianol compared with the "
            "controls and with all other candidate samples, while every other candidate showed no "
            "or inconsistent activity, and two major new peaks appeared with putative molecular "
            "ions at m/z 511, which is one oxygen more than melianol at m/z 495. The chemical "
            "control with meta-chloroperoxybenzoic acid gave the complete disappearance of "
            "melianol and the same three peaks judged by retention times and mass spectra, "
            "which ties the enzymatically formed peak to the chemically epoxidised product. Both "
            "products were purified and their structures were elucidated by NMR spectroscopy, and "
            "the loss of the C-7,8 double bond signals together with two new carbon signals at "
            "63.22 and 55.05 ppm established the epoxide position, giving 7,8-epoxymelianol. The "
            "authors conclude that the epoxidase AaCYP88A154 catalyzes this central step."
        ),
        "locator": (
            "PDF p. 1 title, Abstract and Introduction; p. 2-3 Results, the RNA-seq self-"
            "organizing map analysis, the filtering of the 20 oxidoreductase candidates and the "
            "section 'Epoxidation of Melianol (8) by AaCYP88A154'; p. 4 Results, the LC-MS "
            "screen with the melianol decrease and the new peaks at m/z 511 in Figure 3, the "
            "m-CPBA chemical control, the purification of 9 and 10 and the NMR structure "
            "elucidation in Figure 3B, and the conclusion that AaCYP88A154 is the epoxidase; "
            "p. 5 Results, the isomerases AaISM1 and AaISM2 in Figure 4; p. 6-7 Discussion; "
            "p. 8-11 Materials and Methods and Supporting Information description; p. 12-13 "
            "References"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for AaCYP88A154 with melianol as "
            "substrate and 7,8-epoxymelianol as product. Eligible for G6 review. Record that the "
            "species is Ailanthus altissima and that the product was named by the authors as a "
            "new natural product, 7,8-epoxymelianol, compound 9, and that it was obtained as a "
            "mixture of lactol epimers. Note that the two downstream isomerases AaISM1 and "
            "AaISM2 act on the same epoxide substrate, which are separate reactions and should be "
            "registered separately, and that the homologues Cs7g22820.1 in Citrus sinensis and "
            "CgUng000240.1 in Citrus grandis are cited with 85 and 87 percent identity and may be "
            "candidates for the corresponding limonoid epoxidation events."
        ),
        "limitation": (
            "The reaction is measured in a transient plant co-expression system in which "
            "melianol is produced in situ, so the substrate concentration is not externally "
            "controlled and no kinetic parameters are reported. The product was isolated as a "
            "mixture of lactol epimers and the epoxide is unstable under acidic conditions, so "
            "the stereochemistry at the newly formed epoxide carbon is not resolved, and the "
            "assignment of the peak as the epoxide relies on the mass and retention-time match "
            "with the chemical control rather than on co-injection of an isolated standard."
        ),
        "excerpt": EXCERPT,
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
