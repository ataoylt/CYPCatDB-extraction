"""Decisions for P1 remaining-98, PMID 38498451 (CYP79F, Erysimum cheiranthoides).

Evidence read from the local PDF: p.1 title and Abstract on aphid resistance segregating
independently of cardenolide and glucosinolate content in an Erysimum cheiranthoides F2
population, p.2 Introduction on cardenolides, glucosinolates and aphid resistance, p.3-5
Materials and Methods and Results on the glucosinolate content profiling, p.6-8 Results
with the QTL mapping for NMB in Fig. 6 and the CYP79F gene Erche01g017900 analysis in
Figs. S6A and S7, p.9-11 Results on the expression comparison and the sequence comparison
with the Boechera stricta CYP79F enzymes, p.11-13 Discussion, p.13-14 Materials and
Methods, p.15-18 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "38498451"

EXCERPT = (
    "The relative incorporation of methionine and branched\nchain amino acids (valine and isoleucine) into glucosinolate side chains was associated\n"
    "with natural variations in CYP79F enzymes that catalyze the first step of the biosynthesis\npathway."
)
EXCERPT_DISCUSSION = (
    "Cytochrome P450 enzymes in the CYP79F family have been associated with\nthe differential incorporation of methionine or branched-chain amino acids into B. stricta\n"
    "glucosinolates [40], and Erche01g017900, a gene encoding a predicted CYP79F enzyme, is\nwithin the confidence interval of an NMB QTL on chromosome 1 (Figure 6A)."
)
EXCERPT_BS = (
    "BsBCMA1 and BsBCMA3, two B. stricta enzymes that preferentially catalyze the incorpora-\ntion of branched-chain amino acids rather than methionine into glucosinolates [40], have a serine in this position"
)

DECISIONS = {
    # methionine -> n-methylbutylglucosinolate
    "PCYP_EVT_d5127c72f30296a4": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The paper contains no catalytic experiment and the recorded product is not the "
            "product of this enzyme. The study is a quantitative genetic analysis of aphid "
            "resistance, cardenolide content and glucosinolate content in an Erysimum "
            "cheiranthoides F2 population, and the CYP79F work consists of QTL interval "
            "narrowing, expression measurement and sequence comparison, with the candidate gene "
            "Erche01g017900 described as a predicted CYP79F enzyme whose catalytic activity is "
            "never assayed, since the words in vitro and enzyme assay do not occur in the "
            "document. The family-level statement that is retained says that the relative "
            "incorporation of methionine and branched-chain amino acids into glucosinolate side "
            "chains was associated with natural variations in CYP79F enzymes that catalyze the "
            "first step of the biosynthesis pathway, and the Discussion attributes the family "
            "role to the work on Boechera stricta in reference 40. The recorded pairing is also "
            "chemically wrong: CYP79F catalyses the first step, the NADPH-dependent oxidation of "
            "the side-chain amino acid to the corresponding aldoxime, and the glucosinolate itself "
            "is assembled in two further steps by a glucosyltransferase of the UGT74 family and a "
            "sulfotransferase, so n-methylbutylglucosinolate cannot be the product of a CYP79F. "
            "The enzyme name recorded is also a family name rather than a single enzyme, and the "
            "paper explicitly says the biosynthetic enzymes for the glucosinolates present in E. "
            "cheiranthoides but not in Arabidopsis remain to be discovered."
        ),
        "locator": (
            "PDF p. 1 title and Abstract; p. 2 Introduction; p. 3-5 Materials and Methods and "
            "Results on the glucosinolate content profiling and the cardenolide analysis; p. 6-8 "
            "Results with the NMB quantitative trait locus on chromosome 1 in Fig. 6A and 6B, the "
            "identification of the CYP79F gene Erche01g017900 in the interval and its comparison "
            "with the Arabidopsis, Boechera stricta and Brassica oleracea homologues in Figs. S6A "
            "and S7, and the passage reporting that the relative incorporation of methionine and "
            "branched-chain amino acids was associated with natural variations in CYP79F enzymes; "
            "p. 9-11 Results on the expression comparison in Fig. S6B and the amino-acid "
            "comparison with BsBCMA1, BsBCMA3 and BsBCMA2; p. 11-13 Discussion, the statement "
            "that CYP79F family enzymes have been associated with differential incorporation in "
            "B. stricta glucosinolates and the statement that the biosynthetic enzymes for the "
            "E. cheiranthoides-specific glucosinolates remain to be discovered; p. 13-14 "
            "Materials and Methods; p. 15-18 References"
        ),
        "action": (
            "Remove this event from the catalytic-reaction pool as a mis-attributed pairing: the "
            "recorded product is a pathway end product that is assembled after the P450 step, the "
            "paper contains no catalytic experiment for any CYP79F, and the enzyme identifier is "
            "a family name. If a methionine oxidation event is wanted it must be recorded with "
            "the aldoxime as the product, taken from the primary enzyme papers such as the "
            "Boechera stricta CYP79F work in reference 40 or the Arabidopsis CYP79F1 and CYP79F2 "
            "characterisation, and the UGT74 and SULT steps should be registered separately. The "
            "Erche01g017900 candidate itself should stay in the unverified candidate layer until "
            "an assay exists."
        ),
        "limitation": (
            "There is no enzyme activity measurement, no heterologous expression and no product "
            "identification for CYP79F in this paper, and the aldoxime intermediates are never "
            "mentioned, so neither the recorded product nor any direct catalytic evidence can be "
            "located in this document."
        ),
        "excerpt": EXCERPT,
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
