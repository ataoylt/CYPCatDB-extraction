"""Decisions for P1 remaining-98, PMID 40169603 (CYP736 family peucenin cyclase SdPC,
Saposhnikovia divaricata).

Evidence read from the local PDF: p.1 title and Abstract on the complete furochromone
biosynthetic pathway, p.2-3 Results on the prenyltransferase SdPT and the identification of
peucenin by NMR, p.3 Results with the screening of the CYP736 family candidates, the
microsomal incubation and the NMR confirmation of visamminol in Fig. 2c, p.4-7 Results on the
methyltransferase, the hydroxylase, the glycosyltransferases and the de novo biosynthesis in
N. benthamiana, p.8-10 Results with the comparative genomics and the cloning of the other ten
potential peucenin cyclases, p.10-12 Discussion, p.13-16 Materials and Methods, p.16-20
References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40169603"

EXCERPT = (
    "By incubating the microsomes of\nSdPC recombinant yeast WAT11 cells with 3 and NADPH, a new pro-\nduct was yielded. LC/MS analysis showed an [M + H]+ ion at m/z 277,\n"
    "which could be fragmented into m/z 259 and m/z 205. Its structure\nwas proposed to be visamminol (4)."
)
EXCERPT_NMR = (
    "As no reference standard was\navailable, we prepared 4 through hydrolysis of visamminol 3’-O-glu-\ncoside catalyzed by β-glucosidase (Supplementary Fig. 18), and\n"
    "conﬁrmed its structure by NMR analysis."
)
EXCERPT_NMRDATA = (
    "The\n1H-NMR spectrum\nshowed two methyl signals at δH 1.13 (s, H-4′) and δH 1.14 (s, H-5′), a\ntertiary proton signal at δH 4.71 (t, J = 8.6 Hz, H-2′), and a methylene\n"
    "signal at δH 3.02 (d, J = 8.6 Hz, H-1′), indicating the presence of a furan\nring."
)
EXCERPT_HPLC = (
    "HPLC and LC/MS analyses indicated the product had the\nsame retention time and mass spectra with 4 (Fig. 2c)."
)

DECISIONS = {
    # peucenin -> visamminol
    "PCYP_EVT_baa0772e51863369": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is realised experimentally in this paper and the product is structurally "
            "established. Peucenin, compound 3, was first identified from the SdPT prenylation "
            "product by NMR, with the HMBC correlations locating the isoprenyl group at C-6 and "
            "the product assigned as peucenin in Supplementary Table 9. Four CYP736 family "
            "candidates from Saposhnikovia divaricata whose expression correlated with the "
            "furochromone content were then expressed in Saccharomyces cerevisiae WAT11, and "
            "incubation of the microsomes of the SdPC recombinant strain with compound 3 and "
            "NADPH yielded a new product. LC/MS gave an (M+H)+ ion at m/z 277 fragmenting to "
            "m/z 259 and m/z 205, and the structure was proposed to be visamminol, compound 4. "
            "Because no reference standard was available, compound 4 was prepared by "
            "beta-glucosidase hydrolysis of visamminol 3'-O-glucoside and its structure was "
            "confirmed by NMR, with the 1H spectrum showing the two methyl singlets at "
            "delta H 1.13 and 1.14, the tertiary proton at delta H 4.71 and the methylene at "
            "delta H 3.02 indicating a furan ring, and the HMBC cross peaks from H-2' to C-1', "
            "C-7 and C-6 showing that the furan ring is conjugated with the benzene ring. HPLC "
            "and LC/MS then showed the enzymatically generated product had the same retention "
            "time and mass spectra as the authentic compound 4 in Fig. 2c. Enzyme member, "
            "substrate, product and direction are all closed within this paper."
        ),
        "locator": (
            "PDF p. 1 title and Abstract; p. 2-3 Results, the identification of peucenin as "
            "compound 3 by NMR with the HMBC correlations in Supplementary Figs. 13-16 and "
            "Supplementary Table 9, the screening of the four CYP736 candidates with PCC above "
            "0.90 in Supplementary Table 10, the microsomal incubation of SdPC with compound 3 "
            "and NADPH, the LC/MS fragmentation pattern, the preparation of compound 4 and the "
            "NMR confirmation in Supplementary Figs. 18-22 and Supplementary Table 9, and the "
            "HPLC and LC/MS comparison in Fig. 2c; p. 4-7 Results on the methyltransferase, the "
            "hydroxylase, the glycosyltransferases and the de novo biosynthesis in "
            "N. benthamiana; p. 8-10 Results with the comparative genomics, the phylogenetic "
            "tree in Fig. 7b and the cloning of the other ten potential peucenin cyclases; "
            "p. 10-12 Discussion; p. 13-16 Materials and Methods; p. 16-20 References"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for the SdPC peucenin cyclase with "
            "peucenin as substrate and visamminol as product. Eligible for G6 review. The "
            "enzyme identifier recorded as CYP736 is a family name and must be corrected to "
            "SdPC, the SdPC gene of Saposhnikovia divaricata, which is the enzyme shown to "
            "catalyse the oxidative cyclisation of the isoprenyl group; the family is only the "
            "basis on which the four candidates were selected. Record that the transformation is "
            "an oxidative cyclisation of the isoprenyl phenol to the furochromone skeleton, that "
            "the product was prepared independently from visamminol 3'-O-glucoside for the NMR "
            "comparison, and that the ten further potential peucenin cyclases cloned from other "
            "Apiaceae species, which showed no activity, are negative results that should be "
            "recorded as such rather than as candidates."
        ),
        "limitation": (
            "The reaction is measured in yeast microsomes rather than with a purified enzyme, so "
            "no kinetic parameters are reported and the electron transfer partner is not "
            "controlled. The product was identified as visamminol by NMR on material prepared by "
            "hydrolysis of visamminol 3'-O-glucoside rather than on material isolated from the "
            "enzyme reaction itself, and the stereochemistry at the newly formed ring is not "
            "established from the reported NMR data."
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
