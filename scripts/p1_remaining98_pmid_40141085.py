"""Decisions for P1 remaining-98, PMID 40141085 (CYP71AV1, Artemisia annua artemisinin pathway).

Evidence read from the local PDF: p.1 title and Abstract on the AaMYB121 R2-MYB-like
transcription factor, p.2 Introduction with the enzymatic cascade of ADS, CYP71AV1, DBR2 and
ALDH1 and the known MYB regulators, p.3 Results on the clustering analysis of the MYB family
and the co-expression network in Fig. 1, p.4 Results with the sequence comparison in Fig. 2,
p.4-6 Results with the transgenic lines, the qRT-PCR of the pathway genes in Fig. 4e and 4f
and the HPLC quantification of DHAA and artemisinin in Fig. 4g, p.6 Discussion with the
pathway statement, p.7 Results with the promoter binding assays, p.8-11 Materials and
Methods, p.12-15 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40141085"

EXCERPT = (
    "In the\nartemisinin biosynthetic pathway, farnesyl diphosphate (FPP) is sequentially converted into\nDHAA through the catalytic actions of ADS, CYP71AV1, DBR2, and ALDH1 enzymes [29]."
)
EXCERPT_DHAA = (
    "This suggested that overexpression of AaMYB121 promotes the conversion of FPP to DHAA, a crucial intermediate in artemisinin biosynthesis, by enhancing the expression of pathway-related enzymes."
)
EXCERPT_CASCADE = (
    "This intricate process is governed by enzymatic cascades, including amorpha-4,11-diene synthase (ADS), cytochrome P450 monooxygenase (CYP71AV1), double bond reductase 2 (DBR2), and aldehyde dehydrogenase 1 (ALDH1)"
)

DECISIONS = {
    # farnesyl diphosphate -> dihydroartemisinic acid
    "PCYP_EVT_77ecf2069aa801f0": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The recorded reaction is a four-enzyme cascade that has been compressed onto a "
            "single enzyme, and the paper contains no catalytic experiment for any of them. The "
            "study identifies AaMYB121, a novel R2-MYB-like transcription factor, by clustering "
            "of published RNA-seq data, establishes its overexpression in Artemisia annua, shows "
            "by quantitative reverse transcription PCR that DBR2, ALDH1, CYP71AV1 and ADS are "
            "co-up-regulated, and measures by HPLC that dihydroartemisinic acid and artemisinin "
            "accumulate to about 6 mg per g dry weight, one to two times the control. The retained "
            "sentence says that in the artemisinin biosynthetic pathway farnesyl diphosphate is "
            "sequentially converted into dihydroartemisinic acid through the catalytic actions "
            "of ADS, CYP71AV1, DBR2 and ALDH1, and it explicitly attributes the conversion to "
            "four enzymes jointly. The recorded pairing nonetheless attributes the whole "
            "conversion to CYP71AV1 alone, and the chemistry does not support it: farnesyl "
            "diphosphate is the substrate of the amorpha-4,11-diene synthase ADS, and the "
            "substrate and product of CYP71AV1 are amorpha-4,11-diene and "
            "amorpha-4,11-diene-5-alpha-ol, an intermediate that does not appear in this paper "
            "at all. The words in vitro and enzyme activity never occur in the document, so no "
            "enzyme was assayed."
        ),
        "locator": (
            "PDF p. 1 title and Abstract; p. 2 Introduction with the ADS, CYP71AV1, DBR2 and "
            "ALDH1 cascade and the AaMYB1, AaMYB108 and AaMYB15 regulators; p. 3 Results, the "
            "MYB family clustering and co-expression network with the glandular trichome-specific "
            "expression in Fig. 1; p. 4 Results with the domain architecture comparison in "
            "Fig. 2; p. 4-6 Results with the establishment of the transgenic lines in Fig. 4d, "
            "the qRT-PCR confirmation of AaMYB121 in Fig. 4e, the co-up-regulation of DBR2, "
            "ALDH1, CYP71AV1 and ADS in Fig. 4f, and the HPLC quantification of dihydroartemisinic "
            "acid and artemisinin in Fig. 4g; p. 6 Discussion, the sentence attributing the "
            "conversion of farnesyl diphosphate to dihydroartemisinic acid to the four "
            "enzymes jointly; p. 7 Results with the promoter binding assays; p. 8-11 Materials "
            "and Methods; p. 12-15 References"
        ),
        "action": (
            "Remove this event from the catalytic-reaction pool as a mis-attributed pairing: the "
            "recorded reaction is a four-step cascade, not a single CYP71AV1 step, and the paper "
            "contains no catalytic measurement for any member of it. If the artemisinin pathway "
            "events are wanted they must be recorded one enzyme at a time with the correct "
            "chemistry, ADS catalysing farnesyl diphosphate to amorpha-4,11-diene and CYP71AV1 "
            "catalysing amorpha-4,11-diene to amorpha-4,11-diene-5-alpha-ol, taken from the "
            "primary enzyme papers rather than from this transcription-factor study. The "
            "regulatory finding of this paper, that AaMYB121 binds the promoters of ADS, CYP71AV1, "
            "DBR2 and ALDH1, is a genuine mechanistic result but is a transcriptional "
            "relationship and not a P450 catalytic reaction, so it must not be registered as one."
        ),
        "limitation": (
            "The paper measures only transcript levels and the accumulation of the pathway "
            "end-products dihydroartemisinic acid and artemisinin in transgenic plants, so it "
            "cannot distinguish the contribution of the four enzymes and offers no product peak, "
            "no kinetics and no isolated intermediate."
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
