"""Decisions for P1 remaining-98, PMID 41858938 (CYP84A, Oryza sativa phenylpropanoid pathway).

Evidence read from the local PDF: p.1 title and Abstract on the phytotoxicity of
polyethyleneimine-coated silver nanoparticles on rice primary roots, p.2-3 Introduction and
Materials and Methods on the AgNPs@PEI exposure design, p.3-6 Results with the
physiological measurements, the transcriptome profiling and the differential expression
analysis, p.6-8 Results with the KEGG enrichment in Fig. S7 and the phenylpropanoid
pathway genes in Fig. S8 and the glutathione S-transferase analysis, p.8-10 Discussion,
p.10-13 Materials and Methods, p.13-16 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41858938"

EXCERPT = (
    "The results indicate that CYP84A plays a central role in cata-\nlyzing the conversion of ferulic acid to 5-hydroxyferulate and its\ndownstream derivatives, namely sinapoyl-CoA, sinapaldehyde\n"
    "and sinapyl alcohol."
)
EXCERPT_ENRICH = (
    "In the phenylpropanoid biosynthesis pathway (Fig. S8), the comparison groups exhibited signicant enrichment of 52 (44 up-regulated, 8 down-regulated), 73 (62 up-regulated, 11 down- regulated), and 32 (28 up-regulated, 4 down-regulated) genes, respectively."
)
EXCERPT_ABS = (
    "Transcriptomic proﬁling identiﬁed signiﬁcant downregulation (fold change > 2) of genes involved in nine key metabolic pathways, most notably phenylpropanoid biosynthesis, aromatic amino acid (phenylalanine/tyrosine/tryptophan) biosynthesis, and glutathione metabolism."
)

DECISIONS = {
    # ferulic acid -> 5-hydroxyferulate
    "PCYP_EVT_9a8b41b49968bf75": {
        "verdict": "SECONDARY",
        "basis": (
            "The paper states the enzyme-substrate-product relation explicitly and in the correct "
            "direction, but it does not produce the evidence. The study is an ecotoxicological "
            "investigation of polyethyleneimine-coated silver nanoparticles on Oryza sativa "
            "primary roots, combining physiological measurements, transcriptome profiling and "
            "metabolomic analysis. The strings CYP84A, ferulic acid and 5-hydroxyferulate each "
            "occur exactly once in the whole document, all inside a single Discussion sentence "
            "that interprets the KEGG enrichment result for the phenylpropanoid biosynthesis "
            "pathway and states that the results indicate that CYP84A plays a central role in "
            "catalysing the conversion of ferulic acid to 5-hydroxyferulate and its downstream "
            "derivatives sinapoyl-CoA, sinapaldehyde and sinapyl alcohol, leading to the lignin "
            "monomers. The observation that supports this statement is the enrichment of the "
            "phenylpropanoid pathway genes, with 52, 73 and 32 enriched genes in the three "
            "comparisons, among them 4-coumarate-CoA ligase, cinnamoyl-CoA reductase and "
            "cinnamyl alcohol dehydrogenase. There is no enzyme assay, no heterologous "
            "expression, no recombinant protein, no reaction and no product measurement for "
            "CYP84A."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, the AgNPs@PEI exposure design and the root growth, "
            "biomass, meristem and antioxidant enzyme phenotypes; p. 2-3 Introduction and "
            "Materials and Methods; p. 3-6 Results with the physiological measurements and the "
            "transcriptome profiling and differential expression analysis; p. 6-8 Results with "
            "the KEGG enrichment across the three comparisons in Fig. S7, the phenylpropanoid "
            "pathway gene enrichment in Fig. S8, the glutathione S-transferase analysis, and the "
            "Discussion sentence that names CYP84A with its substrate and product; p. 8-10 "
            "Discussion; p. 10-13 Materials and Methods; p. 13-16 References"
        ),
        "action": (
            "Keep as a literature-association record rather than a source-grounded catalytic "
            "reaction for this paper, because the only support is the pathway enrichment of a "
            "transcriptome and the author interpretation of it. The chemical claim itself is "
            "well established elsewhere, with the rice and Arabidopsis feruloyl-CoA 3'-"
            "hydroxylases of the CYP84 family characterised enzymatically, so the event should be "
            "relinked to those primary enzyme papers and this PMID retained only as an "
            "AgNP-response citation for phenylpropanoid pathway genes. Note for the record that "
            "the strict substrate of CYP84A is feruloyl-CoA rather than the free ferulic acid, "
            "so the structure fields should carry the CoA thioester if a primary enzyme event is "
            "registered. Eligible for external corroboration review, not for direct-evidence "
            "admission on the basis of this paper."
        ),
        "limitation": (
            "There is no catalytic or biochemical observation of CYP84A in this paper, no assay, "
            "no expression of the protein and no measurement of the ferulic acid or 5-hydroxy-"
            "ferulate pair, so the enzyme-substrate-product relation rests on a pathway "
            "enrichment result interpreted in the Discussion."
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
