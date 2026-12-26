"""Decisions for P1 remaining-98, PMID 38358983 (CYP93C, Arachis hypogaea peanut).

Evidence read from the local PDF: p.1 title and Abstract on the transcriptome of peanut
roots co-cultured with Tsukamurella tyrosinosolvens P9, p.2 Introduction on the
phenylpropanoid and flavonoid responses, p.3-4 Results on the co-culture system and the
differentially expressed gene sets, p.5-9 Results with the DEG analysis, the volcano
plots, the Venn diagram and the KEGG enrichment in Figs. 3, 4 and 5, p.9-12 Discussion
including the passage on the up-regulation of CYP93C and CYP81E, p.13-14 Materials and
Methods, p.15-18 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "38358983"

EXCERPT = (
    "Genes encoding 2-hydroxyisoflavanone synthase (CYP93C), iso-\nflavone 7-O-methyltransferase, isoflavone 40-O-methyltransferase (HI40OMT), isoflavone/40-\n"
    "methoxyisoflavone 20-hydroxylase (I20H), and vestitone reductase (VR) were up-regulated,\nand the synthesis of isoflavones increased significantly."
)
EXCERPT_DISCUSSION = (
    "The up-regulated expression of CYP93C and CYP81E (I20H), members of the cytochrome P450 (CYP) superfamily, can protect plants from stress injury"
)
EXCERPT_Kegg = (
    "14 metabolic pathways were significantly enriched in DEGs: ﬂavonoid biosynthesis; circadian rhythm-plant; isoﬂavone biosynthesis"
)

DECISIONS = {
    # 2-hydroxyisoflavanone -> isoflavone
    "PCYP_EVT_b74d2776bdecce13": {
        "verdict": "SECONDARY",
        "basis": (
            "The paper names the catalytic identity of the enzyme explicitly, so the recorded "
            "substrate and product are correct, but the paper contains no catalytic experiment. "
            "It is a transcriptome study of peanut roots co-cultured for 24 and 72 hours with the "
            "plant growth-promoting rhizobacterium Tsukamurella tyrosinosolvens P9, and the "
            "isoflavone pathway appears only through differential expression, with the genes "
            "encoding 2-hydroxyisoflavanone synthase, which is the functional designation of "
            "CYP93C, together with isoflavone 7-O-methyltransferase, isoflavone 4'-O-"
            "methyltransferase, isoflavone 4'-methoxyisoflavone 2'-hydroxylase and vestitone "
            "reductase reported as up-regulated, and with the isoflavone biosynthesis pathway "
            "significantly enriched in the KEGG analysis. The functional name attached to CYP93C, "
            "2-hydroxyisoflavanone synthase, states the conversion of 2-hydroxyisoflavanone to "
            "isoflavone, and the Discussion repeats only that the up-regulated expression of "
            "CYP93C and CYP81E can protect plants from stress injury. There is no enzyme assay, "
            "no in vitro reaction, no product peak and no metabolite quantification anywhere in "
            "the document."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, the 24 and 72 hour co-culture transcriptome design; "
            "p. 2 Introduction on the phenylpropanoid, flavonoid and isoflavone responses; p. 3-4 "
            "Results on the co-culture system and the differentially expressed gene sets; p. 5-9 "
            "Results with the DEG analysis, the volcano plots, the Venn diagram in Fig. 3 and the "
            "KEGG enrichment in Figs. 4 and 5 listing isoflavone biosynthesis among the fourteen "
            "significantly enriched metabolic pathways; p. 9-12 Discussion, the passage on the "
            "up-regulated expression of CYP93C and CYP81E; p. 13-14 Materials and Methods; p. 15-18 "
            "References"
        ),
        "action": (
            "Keep as a literature-association record rather than a source-grounded catalytic "
            "reaction for this paper, because the only observation is transcript abundance. The "
            "chemical claim itself is well established elsewhere, with the CYP93C isoflavone "
            "synthase characterised by Hashimoto and colleagues, so the event should be relinked "
            "to those primary enzyme papers and this PMID kept only as a co-culture response "
            "citation. Eligible for external corroboration review, not for direct-evidence "
            "admission on the basis of this paper. Note that the recorded pairing is the "
            "dehydratase step of the isoflavone synthase, and that the neighbouring "
            "HI4OMT, HI4OMT-derived I2'H and vestitone reductase steps of the same pathway are "
            "separate reactions and must not be merged into this record."
        ),
        "limitation": (
            "There is no catalytic or biochemical observation of any kind in this paper: no "
            "enzyme activity measurement, no in vitro reaction, no isolated product and no "
            "metabolite quantification of 2-hydroxyisoflavanone or isoflavone, so the enzyme-"
            "substrate-product relation rests entirely on the annotation name attached to the "
            "differentially expressed gene."
        ),
        "excerpt": EXCERPT,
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
