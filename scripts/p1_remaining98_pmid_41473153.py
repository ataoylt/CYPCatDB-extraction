"""Decisions for P1 remaining-98, PMID 41473153 (CoGES geraniol synthase, Camphora officinarum).

Evidence read from the local PDF: p.1 title and Abstract on the integrated transcriptomic and
metabolomic analysis of the citral chemotypes, p.2 Introduction with the citral content
variation and the breeding objective, p.3-4 Materials and Methods on the plant material, the
metabolomic and transcriptomic platforms, p.4-6 Results with the essential oil composition by
GC-MS and the monoterpenoid metabolome, p.6-9 Results with the transcriptome quality control,
the differential expression analysis and the volcano and Venn plots, p.9-13 Results and
Discussion with the KEGG annotation of the terpenoid genes in Fig. 7, p.13-15 Discussion with
the gene-by-gene analysis of CoGES and the other monoterpene genes, p.15-16 Conclusion and
References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41473153"

EXCERPT = (
    "Consistent with its role in citral biosynthesis, GES expression\nwas signiﬁcantly elevated in the citral-type. The encoded enzyme,\nCoGES, was localized to chloroplasts. Functional characterization\n"
    "via transient expression in N. benthamiana conﬁrmed that CoGES\ncontributes to the biosynthesis of both nerol and geraniol in our\nprevious study (Hou et al., 2024)."
)
EXCERPT_GES = (
    "The monoterpene synthase\ngeraniol synthase (GES) has been identiﬁed in Camphora\ntenuipilis (geraniol-type) (Yang et al., 2005), Litsea cubeba\n(Sangwan et al., 1994; Wang et al., 2022a), and Cymbopogon\ncitratus (Sangwan et al., 1994; Wang et al., 2022a), where \n"
    "it catalyzes the conversion of geranyl diphosphate (GPP) into\ngeraniol."
)
EXCERPT_ABSTRACT = (
    "The geraniol synthase (CoGES) and alcohol dehydrogenase (CoADH) involved in citral synthesis were signiﬁcantly up-regulated in citral type C. ofﬁcinarum."
)

DECISIONS = {
    # geranyl diphosphate -> geraniol
    "PCYP_EVT_cb2d7489d364db09": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "Three separate problems keep this record out of a cytochrome P450 reaction set. "
            "First, the catalyst is not a cytochrome P450: CoGES is the geraniol synthase, a "
            "monoterpene synthase of the terpene synthase family, and the paper itself calls it "
            "the monoterpene synthase geraniol synthase, GES. Second, the paper contains no "
            "catalytic experiment for CoGES: the document has no in vitro assay, no recombinant "
            "enzyme and no heterologous expression of its own, and the sentence that carries the "
            "enzyme attribution says that the functional characterization via transient "
            "expression in N. benthamiana was performed in the authors' previous study, Hou et "
            "al., 2024, so the catalytic result is cited from earlier work rather than shown "
            "here. What this paper supplies for CoGES is the transcriptional profile, the "
            "significant up-regulation of GES expression in the citral type and the "
            "chloroplast localisation of the encoded enzyme. Third, the enzyme-substrate-product "
            "statement that the paper does make about the conversion of geranyl diphosphate to "
            "geraniol is made about other species' geraniol synthases, having been identified in "
            "Camphora tenuipilis, Litsea cubeba and Cymbopogon citratus, so even that sentence "
            "does not attribute the chemistry to CoGES of Camphora officinarum."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, the significant up-regulation of the geraniol "
            "synthase CoGES in the citral type; p. 2 Introduction with the variation in citral "
            "content and the breeding objective; p. 3-4 Materials and Methods on the four "
            "accessions, the GC-MS and LC-MS metabolomic platforms and the transcriptome "
            "platform; p. 4-6 Results with the essential oil composition by GC-MS and the "
            "monoterpenoid heatmap in Supplementary Figure S3; p. 6-9 Results with the "
            "sequencing quality control, the differential expression analysis and the volcano "
            "and Venn plots in Figures 2 to 6; p. 9-13 Results and Discussion with the KEGG "
            "annotation of the terpenoid pathway genes in Fig. 7 including CoGES, CoCYP76B6 and "
            "Co10HGO; p. 13-15 Discussion with the chloroplast localisation of CoGES, the "
            "sentence attributing the transient expression functional characterization to the "
            "authors' previous study, and the description of geraniol synthases from other "
            "species catalysing the conversion of geranyl diphosphate into geraniol; p. 15-16 "
            "Conclusion and References"
        ),
        "action": (
            "Remove this event from the cytochrome P450 catalytic-reaction pool. CoGES is a "
            "monoterpene synthase and not a P450, so it belongs in a non-P450 enzyme table. If "
            "the geraniol synthase chemistry is to be kept, it should be relinked to the paper "
            "that actually performed the transient expression in Nicotiana benthamiana, which is "
            "the authors' own Hou et al. 2024 work cited as reference 16, and this PMID should "
            "then be retained only as an evidence that CoGES is up-regulated and "
            "chloroplast-localised in the citral chemotype, which is a transcriptional and "
            "localisation observation and not a catalysis. Note for the record that the paper "
            "also reports the alternative route to geraniol by the RhNUDX1 gene of the Nudix "
            "hydrolase family, which is a second, non-synthase origin for the same product and "
            "should be reflected when the substrate-product pair is registered."
        ),
        "limitation": (
            "No catalytic or biochemical observation of CoGES is made in this paper; the "
            "enzyme-substrate-product relation rests on a cited previous study, on transcript "
            "levels and on a chloroplast localisation, and the geranyl diphosphate to geraniol "
            "chemistry is stated for geraniol synthases of other species."
        ),
        "excerpt": EXCERPT,
        "page": 16,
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
