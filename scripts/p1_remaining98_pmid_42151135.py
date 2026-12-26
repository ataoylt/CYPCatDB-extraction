"""Decisions for P1 remaining-98, PMID 42151135 (A622 / NaGR nicotinic acid N-glucoside reductase,
Nicotiana tabacum).

Evidence read from the local PDF: p.1 title and Abstract on the in vitro reconstruction of the
four-enzyme nicotine cascade and the cryptic activating glucosylation, p.2 Introduction with the
history of A622 and BBL, the silencing phenotype, the failure of the earlier recombinant assays
with 2 and 10, and the description of A622 as a cytosolic isoflavone reductase-like enzyme,
p.2-3 Results with the proposal of glucosylated intermediates and the genomic cluster,
p.3-4 Results with the in vitro reconstitution in Fig. 3, p.4-5 Results with the BBL and NicGH
steps, the isotopic labelling in Fig. 5 and the negative control on pyridine glucoside in
Supplementary Fig. 6A, p.6-9 Discussion, p.9-14 Materials and Methods, p.14-19 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "42151135"

EXCERPT = (
    "A622 was determined to be a nicotinic acid N-glucoside reductase\n(NaGR), catalysing the NADPH-dependent reduction of 10 (Fig. 3 and\nSupplementary Fig. 5), with the inferred product 1,2-dihydropyridine\n"
    "glucoside (4b) undergoing non-enzymatic oxidation to yield pyridine\nglucoside (12)."
)
EXCERPT_NEG = (
    "Notably, NaGR\nfailed to catalyse the reduction of pyridine glucoside (12), conﬁrming\nthat this is a dead-end shunt metabolite (Supplementary Fig. 6A)."
)
EXCERPT_NOPRODUCT = (
    "No peak corresponding to the expected mass of 1,2-\ndihydropyridine glucoside (4b) ([M + H]+ = m/z 244) could be observed\nin NaGR-catalysed reactions."
)
EXCERPT_CLASS = (
    "suggesting that A622, a cytosolically localised isoﬂavone reductase-\nlike enzyme32, is responsible for the reduction of 2 or a derivative."
)

DECISIONS = {
    # pyridine glucoside -> pyridine glucoside
    "PCYP_EVT_7c9088bbe2dc8629": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The recorded pair is contradicted by this paper and does not describe what A622 "
            "actually does. The event names pyridine glucoside as both substrate and product, "
            "with the identical structure string on both sides, and that string is the "
            "N-methylpyridinium nicotinamide glycoside of nicotine rather than pyridine "
            "glucoside, compound 12. The paper reports the opposite of the recorded reaction: "
            "in the in vitro reconstitution of nicotine biosynthesis in Fig. 3, A622 was "
            "determined to be a nicotinic acid N-glucoside reductase, NaGR, catalysing the "
            "NADPH-dependent reduction of compound 10, nicotinic acid N-glucoside, with the "
            "inferred product 1,2-dihydropyridine glucoside, compound 4b, undergoing "
            "non-enzymatic oxidation to yield pyridine glucoside, compound 12. The paper then "
            "reports the negative control directly: NaGR failed to catalyse the reduction of "
            "pyridine glucoside, compound 12, confirming that this is a dead-end shunt "
            "metabolite. So compound 12 is neither the substrate nor the enzymatic product of "
            "A622; it is a shunt metabolite that the enzyme demonstrably does not reduce, and it "
            "arises by non-enzymatic oxidation of the reduced intermediate. The enzymatic "
            "product 4b is itself only inferred, because no peak corresponding to the expected "
            "mass of 1,2-dihydropyridine glucoside, [M+H]+ = m/z 244, could be observed in "
            "NaGR-catalysed reactions. A third problem is that A622 is not a cytochrome P450 at "
            "all: the Introduction describes it as a cytosolically localised isoflavone "
            "reductase-like enzyme, and the gene cluster on chromosome 8 contains A622 with a "
            "nicotine-related tonoplastic MATE1 transporter and a vacuolar localised "
            "beta-glucosidase, with no P450 in this pathway."
        ),
        "locator": (
            "PDF p. 1 title and Abstract on the in vitro reconstruction of the four-enzyme "
            "cascade; p. 2 Introduction with the silencing phenotype for A622 and A622L, the "
            "failure of the earlier recombinant assays with 2 and 10, the description of A622 "
            "as a cytosolically localised isoflavone reductase-like enzyme, and the description "
            "of BBL as a vacuolar-localised flavin-containing oxidase; p. 2-3 Results with the "
            "proposal of glucosylated intermediates, the genomic cluster of A622, MATE1 and "
            "beta-GD1 in Fig. 2A and the co-expression analysis in Fig. 2B and 2C; p. 3 Results, "
            "the sentence naming A622 as NaGR and the inferred product 4b, the absence of the "
            "m/z 244 peak and the non-enzymatic tautomerisation and decarboxylation from "
            "compound 14 in Supplementary Fig. 5C, together with the in vitro reconstitution in "
            "Fig. 3 and Supplementary Fig. 5; p. 4-5 Results with the BBLa and NicGH steps in "
            "Figs. 4A and 4B, the isotopic labelling experiments in Fig. 5, and the negative "
            "control that NaGR failed to catalyse the reduction of compound 12 in "
            "Supplementary Fig. 6A; p. 6-9 Discussion; p. 9-14 Materials and Methods; "
            "p. 14-19 References"
        ),
        "action": (
            "Remove this event from the cytochrome P450 catalytic-reaction pool on three "
            "independent grounds: the enzyme is an isoflavone reductase-like oxidoreductase and "
            "not a P450, the recorded substrate is the compound the enzyme was shown not to "
            "reduce, and the recorded product is a non-enzymatic oxidation product rather than "
            "an enzymatic product. If the A622 chemistry is to be kept anywhere, it must be "
            "relinked to a non-P450 table with substrate nicotinic acid N-glucoside, compound 10, "
            "and product 1,2-dihydropyridine glucoside, compound 4b, and it must carry the "
            "limitation that 4b was inferred rather than observed, that its mass was not detected "
            "in the NaGR reactions, and that the deuteride-labelling result in Fig. 5C supports "
            "hydride delivery to C6 by NaGR in the cascade. The structure fields must be "
            "corrected to the actual pyridine glucoside and nicotinic acid N-glucoside "
            "structures, since the present string encodes nicotine."
        ),
        "limitation": (
            "The enzymatic product is inferred rather than measured, no peak at the expected "
            "m/z 244 was observed for compound 4b in the NaGR-catalysed reactions, and the "
            "recorded pair in the event is the one pair for which the paper reports a negative "
            "result."
        ),
        "excerpt": EXCERPT,
        "page": 3,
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
