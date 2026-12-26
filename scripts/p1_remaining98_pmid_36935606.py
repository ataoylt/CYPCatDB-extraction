"""Decisions for P1 remaining-98, PMID 36935606 (CYP98A1, p-coumaroyl shikimate to caffeoyl shikimate).

Evidence read from the local PDF: p.1 title and Abstract describing the identification of
the BAHD acyltransferase SHCT and the CYP98 hydroxylase OBH by transcriptome mining and in
vitro enzymatic assays, p.2-4 Results on the transcriptome mining and the naming of CYP98A20,
CYP98A167, CYP98A192, CYP98A193 and CYP98A194, p.4-6 Results with the yeast whole-cell and
microsome assays on osmanthuside B and the Fig. 5 experiments, p.6 Discussion, p.7-8
Materials and Methods, p.8-10 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "36935606"

EXCERPT = (
    "CYP98\nmembers,\nsuch\nas\nCYP98A35\nfrom Coffea canephora, are known to cata-\nlyze p-coumaroyl shikimate or quinate hy-\ndroxylation to form caffeoyl shikimate and\n"
    "chlorogenic acid (Mahesh et al., 2007)."
)
EXCERPT_QUINIC = (
    "Commercially available p-coumaroylquinic\nacid was tested as a substrate for OBHs."
)
EXCERPT_LIGU = (
    "an enzyme\nsuch as LrCYP98A194 may transform ligupurpuroside B into ligu-\npurpuroside A (Figure 5A)."
)

DECISIONS = {
    # 4-coumaroyl shikimate -> caffeoyl shikimate
    "PCYP_EVT_880b900035bd2996": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The enzyme identifier is a truncation artifact and the substrate-product pair is "
            "never tested in this paper. The string CYP98A1 does not occur anywhere in the "
            "document; all twenty-seven apparent hits are substrings of CYP98A167, CYP98A192, "
            "CYP98A193, CYP98A194 and CYP98A20, the five osmanthuside B 3,3'-hydroxylase "
            "homologues named in this study. The paper's own experiments use osmanthuside B as "
            "the substrate and osmanthuside A and salidroside as the negative substrates, and the "
            "only aromatic-acid substrate actually assayed is p-coumaroylquinic acid, which was "
            "converted to chlorogenic acid at less than 5 percent conversion rate, not to "
            "caffeoyl shikimate. The p-coumaroyl shikimate to caffeoyl shikimate relation "
            "appears once, in a sentence introducing prior work, that CYP98 members such as "
            "CYP98A35 from Coffea canephora are known to catalyze p-coumaroyl shikimate or "
            "quinate hydroxylation, citing Mahesh et al. 2007. That is a second-hand statement "
            "about a different enzyme, CYP98A35, in a different species, and no shikimate ester "
            "was assayed here. The retained quote about ligupurpuroside B to ligupurpuroside A is "
            "a speculative proposal that an enzyme such as LrCYP98A194 may perform that step."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, the transcriptome mining and in vitro enzymatic assay "
            "design for SHCT and OBH; p. 2-4 Results on the transcriptome mining and the naming "
            "of CYP98A20, CYP98A167, CYP98A192, CYP98A193 and CYP98A194 by the Cytochrome P450 "
            "Nomenclature Committee; p. 4-6 Results, the yeast whole-cell screening and the "
            "microsome assays with osmanthuside B as substrate and with osmanthuside A and "
            "salidroside as the negative substrates, the p-coumaroylquinic acid test giving "
            "chlorogenic acid at below 5 percent conversion in Supplemental Figure 13, and the "
            "ligupurpuroside B and ligurobustoside N experiment in Fig. 5B and Supplemental "
            "Figure 11D; p. 6 Discussion; p. 7-8 Materials and Methods; p. 8-10 References"
        ),
        "action": (
            "Remove this event from the catalytic-reaction pool as a mis-attributed pairing: the "
            "enzyme name is a truncated form of the CYP98A167, CYP98A192, CYP98A193, CYP98A194 "
            "and CYP98A20 identifiers used in this paper, and no CYP98A1 was examined here. If a "
            "caffeoyl-shikimate forming event is wanted it must come from the Arabidopsis "
            "CYP98A1 caffeic acid hydroxylase literature or from Mahesh et al. 2007 on Coffea "
            "canephora CYP98A35, with the enzyme identifier corrected accordingly. Separately, "
            "the genuine reactions reported here, osmanthuside B to osmanthuside A by the five "
            "OBH homologues and p-coumaroylquinic acid to chlorogenic acid, should be registered "
            "as their own events under the correct enzyme identifiers."
        ),
        "limitation": (
            "The paper contains no CYP98A1 and no shikimate ester substrate, so it cannot supply "
            "a source-grounded closure for the recorded pairing. The only statement about "
            "p-coumaroyl shikimate is a citation of prior work on a different enzyme and "
            "species, and the retained quote is explicitly hedged with 'may'."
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
