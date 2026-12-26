"""Decisions for P1 remaining-98, PMID 41768069 (F3'H flavone 3'-hydroxylase, Cymbidium ensifolium).

Evidence read from the local PDF: p.1 title and Abstract on the integrated transcriptomic and
metabolomic analysis of leaf variegation in Cymbidium ensifolium, p.2 Introduction with the
flavonoid biosynthesis background and the single generic pathway statement that names F3'H,
p.3-4 Materials and Methods on the plant material, the five sample groups and the transcriptomic
and metabolomic platforms, p.4-8 Results with the quality control, the differential expression
analysis, the co-expression analysis and the WGCNA modules, p.8-11 Results with the flavonoid
metabolite profiling and the candidate structural genes, p.11-13 Discussion, p.13-16
Materials and Methods, p.16-19 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41768069"

EXCERPT = (
    "Its key intermediate, dihydroﬂavonol, is primarily synthesized\nthrough the catalytic actions of CHS, CHI, F3H, and two\ncytochrome P450 enzymes (F3’H or F3’5’H) (Saito et al., 2013;\n"
    "Sun et al., 2015; Nabavi et al., 2020). Dihydroﬂavonol can then be\nconverted into kaempferol, quercetin, and myricetin by ﬂavonol\nsynthase (FLS) (Meng et al., 2019), or into anthocyanins and proantho"
)
EXCERPT_CCOAMT = (
    "Twenty-four DEGs involved in ﬂavonoid biosynthesis, including structural genes such as CCOAMT"
)
EXCERPT_KO = (
    "These DEGs were signiﬁcantly enriched in phenylpropanoid biosynthesis, zeatin biosynthesis, and ﬂavonoid biosynthesis pathways."
)

DECISIONS = {
    # dihydroflavonol -> dihydroquercetin
    "PCYP_EVT_dd9bf40b8eb4b9e1": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "Nothing in this paper supports the recorded transformation, and the recorded "
            "structure pair does not describe the chemistry of F3'H. The study is an integrated "
            "transcriptomic and metabolomic analysis of leaf variegation in the orchid Cymbidium "
            "ensifolium, comparing wild type with two variegated mutants. The string F3'H occurs "
            "exactly once in the whole document, in the Introduction, inside a generic statement "
            "of the flavonoid pathway in which dihydroflavonol is said to be synthesized through "
            "the catalytic actions of CHS, CHI, F3H and two cytochrome P450 enzymes, F3'H or "
            "F3'5'H, with the support coming from three cited sources, Saito et al. 2013, Sun et "
            "al. 2015 and Nabavi et al. 2020. The retained quote, which is the sentence that "
            "follows, does not concern F3'H at all: it assigns the conversion of dihydroflavonol "
            "into kaempferol, quercetin and myricetin to flavonol synthase, FLS, and the "
            "conversion into anthocyanins and proanthocyanidins to dihydroflavonol 4-reductase, "
            "DFR, both with citations. The paper contains no F3'H enzyme assay, no heterologous "
            "expression, no recombinant protein and no measurement of any F3'H substrate or "
            "product, and no F3'H gene appears among the identified structural genes, which are "
            "described generically. The structural fields are also wrong: the recorded substrate "
            "string encodes a flavanone with no hydroxyl group at all, no 3-hydroxyl and no "
            "5, 7 or 4'-hydroxyl, so it is neither dihydroflavonol nor dihydrokaempferol, while "
            "the product string does encode dihydroquercetin. The real reaction of F3'H is the "
            "3'-hydroxylation of dihydrokaempferol to dihydroquercetin, and the recorded pair "
            "does not express it."
        ),
        "locator": (
            "PDF p. 1 title and Abstract on the five sample groups and the enrichment of the "
            "phenylpropanoid, zeatin and flavonoid pathways; p. 2 Introduction, the flavonoid "
            "subclass background and the single generic pathway statement naming F3'H with the "
            "citations to Saito et al., Sun et al. and Nabavi et al., followed by the retained "
            "sentence on flavonol synthase and dihydroflavonol 4-reductase; p. 3-4 Materials and "
            "Methods on the plant material and the transcriptomic and metabolomic platforms; "
            "p. 4-8 Results with the quality control, the differential expression analysis in "
            "Figures 2 to 6, the co-expression analysis and the WGCNA modules; p. 8-11 Results "
            "with the flavonoid metabolite profiling, the 24 flavonoid structural genes "
            "including CCOAMT and the correlation analysis; p. 11-13 Discussion; p. 13-16 "
            "Materials and Methods; p. 16-19 References"
        ),
        "action": (
            "Remove this event from the cytochrome P450 catalytic-reaction pool. The paper "
            "supplies no evidence for it, the retained quote describes two other enzymes rather "
            "than F3'H, and the substrate structure is a hydroxylation-free flavanone that cannot "
            "be the substrate of a 3'-hydroxylase. If the F3'H chemistry is to be retained, it "
            "must be relinked to a primary enzymological paper and the substrate structure "
            "corrected to dihydrokaempferol, with dihydroquercetin as product, and the relation "
            "must be stated as a 3'-hydroxylation rather than as an unspecified flavanol "
            "conversion. The paper under review should be retained only as a statement that the "
            "flavonoid branch of the pathway is under transcriptional regulation in the variegated "
            "orchid."
        ),
        "limitation": (
            "No enzymatic or biochemical observation of F3'H exists in this paper, and the only "
            "mention is a review-level pathway sentence supported by three external citations "
            "rather than by any data of this study."
        ),
        "excerpt": EXCERPT,
        "page": 2,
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
