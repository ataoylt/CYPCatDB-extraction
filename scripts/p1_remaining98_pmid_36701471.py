"""Decisions for P1 remaining-98, PMID 36701471 (CYP88A3, Citrus sinensis / Melia azedarach).

Evidence read from the local PDF: p.4 Results, genome and co-expression analysis,
the transient N. benthamiana screen with CsCYP88A51 and MaCYP88A108; p.5 Results,
melianol oxide isomerases CsMOI1-3 and MaMOI2 and the NMR structure of
apo-melianol; p.6 Results, 'Citrus and Melia cytochrome P450s catalyze distinct
limonoid A-ring modifications' with CsCYP716AC1 and CsCYP88A37; p.7 Results,
NMR characterisation of 1-hydroxy-luvungin A and the CsCYP88A37 C1
hydroxylation assignment; p.14 and p.17-18 Fig. 3 and Fig. 4 legends.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "36701471"

EXCERPT_QUOTE = (
    "Further Citrus and Melia candidate screens (Figure 2A, 2C) revealed activity of two Citrus \n"
    "CYPs, CsCYP716AC1 and CsCYP88A37, each capable of oxidizing (6) directly to (7) and (8) or \n"
    "consecutively to (9), and one CYP from Melia (MaCYP88A164, a homolog of CsCYP88A37) \nalso capable of "
    "oxidizing (6) to (8) (Figure 4A, Fig. S17 to S20)."
)
EXCERPT_C1 = (
    "Additional NMR product characterization suggested that CsCYP716AC1 is \nresponsible for A-ring lactone formation "
    "and CsCYP88A37 is responsible for C1 hydroxylation \n(Table S9)."
)
EXCERPT_MELIANOL = (
    "NMR analysis revealed the product of MaMOI2 to be the epimeric mixture apo-melianol (3) bearing the characteristic "
    "limonoid scaffold with a migrated C-30 \nmethyl group on C-8, a C-14/15 double bond, and C-7 hydroxylation (Figure 3E, Table S3)"
)

DECISIONS = {
    # ent-kaurenoic acid -> ent-7alpha-hydroxy-kaurenoic acid
    "PCYP_EVT_2c3ba54130814a64": {
        "verdict": "MISATTRIBUTED",
        "basis": (
            "The paper studies limonoid biosynthesis in Citrus sinensis and Melia azedarach and "
            "contains no diterpene or gibberellin chemistry. A full-text search returns zero "
            "occurrences of 'kaurenoic' and zero of '7alpha-hydroxy', so neither the substrate "
            "nor the product of the recorded event exists in this article. The enzyme itself is "
            "also absent: the eight textual matches for 'CYP88A3' are all substrings of the "
            "differently numbered CsCYP88A37, and the other CYP88A members studied here are "
            "CsCYP88A51, MaCYP88A108 and MaCYP88A164. The preserved quote is an accurate "
            "statement of the paper but concerns the limonoid protolimonoid scaffold, where "
            "CsCYP716AC1 and CsCYP88A37 oxidise intermediate (6) to (7), (8) and (9), with NMR "
            "showing CsCYP88A37 to perform the C1 hydroxylation that gives 1-hydroxy-luvungin A. "
            "Every component of the recorded reaction, enzyme identity, substrate and product, "
            "is wrong for this source."
        ),
        "locator": (
            "PDF p. 4 Results, genome assembly and co-expression candidate selection and the "
            "N. benthamiana screen with CsCYP88A51 and MaCYP88A108; p. 5 Results, the melianol "
            "oxide isomerases and the NMR structure of apo-melianol; p. 6 Results, 'Citrus and "
            "Melia cytochrome P450s catalyze distinct limonoid A-ring modifications'; p. 7 "
            "Results, NMR characterisation of 1-hydroxy-luvungin A and the assignment of C1 "
            "hydroxylation to CsCYP88A37; p. 17-18 Fig. 3 and Fig. 4 legends"
        ),
        "action": (
            "Reject this pairing and re-route the event to a source that characterises a "
            "CYP88A3 ent-kaurenoic acid 7alpha-hydroxylase, if such a source exists. Flag the "
            "enzyme-name collision explicitly, since the matching here is a substring artefact "
            "between CYP88A3 and the CsCYP88A37 studied in this paper, and apply the same "
            "check to every other event whose enzyme name is a prefix of a CYP88A identifier. "
            "This paper remains a valid source for the limonoid reactions it genuinely "
            "establishes, CsCYP88A51 and MaCYP88A108 on melianol, CsCYP88A37 C1 hydroxylation "
            "and CsCYP716AC1 A-ring lactone formation."
        ),
        "limitation": (
            "The paper is a bioRxiv preprint on limonoid pathway engineering in Citrus and "
            "Melia and contains no ent-kaurane, gibberellin or terpenoid C20 oxidation work. "
            "The characterisations that do exist are supported by transient N. benthamiana "
            "expression and NMR of isolated products, which is a different substrate class "
            "entirely."
        ),
        "excerpt": EXCERPT_QUOTE,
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
