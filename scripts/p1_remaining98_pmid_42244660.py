"""Decisions for P1 remaining-98, PMID 42244660 (NseB, Nemania serpens).

Evidence read from the local PDF: p.1 title and graphical abstract, p.2 Abstract,
p.3 Main introduction, p.5 Fig. 1 legend, p.6-8 Results on the DFT mechanism with
Fig. 2, p.9-10 Results on the Aspergillus nidulans heterologous system and the
knockout tests, p.11-12 Results on PpnB and the ppn pathway, p.13 Results on the
nse BGC and the NseB feeding experiment, p.14 Fig. 4 legend and the mechanism
investigation, p.15-16 Results on the deuterium labelling and Fig. 5 with the
enzymatic assays, p.17 Discussion, p.25-28 Online Methods, p.33 and p.35-36
Extended Data Figs. 4, 6 and 7.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "42244660"

EXCERPT_SUPPORT = (
    "NseB is solely responsible for catalyzing the C(sp2)-demethylative alkyne formation from 7 to 6."
)
EXCERPT_FEEDING = (
    "Direct feeding of O-prenyl-L-Tyr (7) to A. nidulans expressing \nnseB also resulted in the formation of 6 and 1 in the same ratio (4:1)"
)
EXCERPT_DISCUSSION = (
    "whereas NseB, a homolog of PpnB, catalyzes the demethylative internal alkyne formation of 7 \nto O-but-2-ynyl L-Tyr (6)."
)
EXCERPT_FIG5 = (
    "b, LC/QTOF analysis of PpnB and NseB-catalyzed reactions with the putative substrates such as 7 (trace vi \n"
    "for PpnB and trace x for NseB), 17 (trace vii for PpnB and trace xi for NseB), 18 (trace viii for PpnB and trace xii for \n"
    "NseB)."
)

DECISIONS = {
    # O-prenyl-L-tyrosine -> O-but-2-ynyl-L-tyrosine
    "PCYP_EVT_73ddbfb38446dcda": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed experimentally in this paper by two independent systems. "
            "First, direct feeding of O-prenyl-L-tyrosine (7) to Aspergillus nidulans "
            "transformants expressing nseB gave the alkyne product 6, O-2-butyn-1-yl-L-Tyr, "
            "together with the allene 1 as a minor product in a 4:1 ratio, and the authors state "
            "that these results support NseB being solely responsible for the C(sp2)-"
            "demethylative alkyne formation from 7 to 6. Second, and more directly, Fig. 5b "
            "reports LC/QTOF enzymatic assays with microsomal fractions of N. nidulans "
            "transformants expressing NseB, run in 100 uL of 50 mM Tris-HCl with 100 uM "
            "substrate and 2 mM NADPH at 28 degrees C for 16 h, in which the NseB plus 7 trace "
            "shows the product 6 at the same retention time and extracted ion count as the 6 "
            "standard, while the empty-vector control plus 7 trace shows no product. The "
            "identity of 6 was established by isolation and NMR. The reaction was further "
            "mechanistically dissected with deuterated substrates, in which 5,5,5-[d3]-7 gave a "
            "+3 Da shift for 6 and 2-[d1]-7 lost its label, localising the second hydrogen "
            "abstraction to the vinylogous C2 position and confirming regioselective removal of "
            "the cis C4 methyl group. Enzyme member, substrate, product and direction are all "
            "closed within this paper."
        ),
        "locator": (
            "PDF p. 2 Abstract ('Two fungal cytochrome P450 monooxygenases, PpnB and NseB, from "
            "the penipratynolene and sinuxylamide biosynthetic pathways, respectively, were "
            "shown to catalyze oxidative removal of a C(sp2) methyl group in O-prenyl-L-tyrosine "
            "to afford O-homoallenyl-L-tyrosine and O-but-2-ynyl-L-tyrosine, respectively'); "
            "p. 9-10 Results, heterologous expression of the nse cassette in A. nidulans; "
            "p. 13 Results, the nse BGC from Nemania serpens, the direct feeding of O-prenyl-L-Tyr "
            "to A. nidulans expressing nseB and the isolation and NMR of the product, Fig. 4b; "
            "p. 15-16 Results, the deuterium labelling experiments and Fig. 5a-c with the "
            "enzymatic assay conditions and the empty-vector controls; p. 17 Discussion, the "
            "mechanistic bifurcation; p. 25-28 Online Methods; p. 33, 35-36 Extended Data Figs. 4, "
            "6 and 7"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for NseB with O-prenyl-L-tyrosine as "
            "substrate and O-but-2-ynyl-L-tyrosine as product. Eligible for G6 review. Record "
            "that the transformation is an oxidative C(sp2)-demethylation rather than a simple "
            "hydroxylation, that the enzyme also generates the terminal allene "
            "O-homoallenyl-L-tyrosine as a minor product in a 4:1 ratio, and that the enzyme is "
            "the sinuxylamide-pathway P450 from Nemania serpens. Note that the paper is a "
            "bioRxiv preprint and has not been peer reviewed at the time of this review."
        ),
        "limitation": (
            "The enzyme is a membrane-anchored eukaryotic P450 and was assayed as a microsomal "
            "fraction rather than a purified protein, so no kinetic constants are reported and "
            "the authors state that further biochemical characterisation is needed. The "
            "major/minor product ratio is reported for the heterologous system only. The "
            "underlying article is a bioRxiv preprint, so it should not be promoted to a "
            "peer-reviewed source without checking the final publication."
        ),
        "excerpt": EXCERPT_SUPPORT,
        "page": 13,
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
