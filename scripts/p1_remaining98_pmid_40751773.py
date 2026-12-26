"""Decisions for P1 remaining-98, PMID 40751773 (CYP90D2 / OsD2, Oryza sativa).

Evidence read from the local PDF: p.1 title page with the Rice 2025 reference and the
Introduction, p.2-4 Materials and Methods and Results on the OsGF14h lines and the
brassinolide sensitivity assay, p.5 Results on the qRT-PCR analysis of the brassinoloid
biosynthetic and metabolic genes, p.6 Results with the passage naming OsBR6OX2 encoding
CYP85A2 and OsD2 encoding CYP90D2 and their expression changes, p.7-9 Discussion,
p.10-13 Materials and Methods, p.14-17 References.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "40751773"

EXCERPT = (
    "OsD2 (OsD\xad\nWARF 2), encoding a cytochrome P450, CYP90D2 which \nfunctions at the C-3 dehydrogenation steps, convert\xad\ning teasterone (TE) to 3-dehydroteasterone (3DT) and \n"
    "6-deoxoTE to 6-deoxo3DT (Zhao and Li 2012), were sig\xad\nnificantly upregulated in osgf14h-Cas9 plants but signifi\xad\ncantly downregulated in OsGF14h-OE plants"
)
EXCERPT_6OX = (
    "OsBR6OX2 (BRASSINOSTEROID-6-OXIDASE 2), \nencoding CYP85A2 which catalyzes C-6 oxidation con\xad\nverting castasterone to brassionolide"
)

DECISIONS = {
    # teasterone -> 3-dehydroteasterone
    "PCYP_EVT_de29221ab45c339a": {
        "verdict": "SECONDARY",
        "basis": (
            "The paper states the catalytic relation explicitly and in the correct direction, so "
            "the recorded pairing is chemically sound, but the paper does not produce the "
            "evidence. The study is a genetic analysis of the rice OsGF14h protein in brassinoloid "
            "signalling, using knockout and overexpression lines, a brassinolide sensitivity "
            "assay and quantitative reverse transcription PCR of brassinoloid pathway genes. The "
            "string CYP90D2 occurs exactly once in the whole document, inside the description "
            "of the qRT-PCR results, where the sentence says that OsD2, OsDWARF 2, encodes a "
            "cytochrome P450, CYP90D2, which functions at the C-3 dehydrogenation steps, "
            "converting teasterone to 3-dehydroteasterone and 6-deoxoTE to 6-deoxo3DT, with the "
            "catalytic attribution explicitly credited to Zhao and Li 2012, and the only "
            "observation made here is that this transcript is significantly up-regulated in the "
            "osgf14h-Cas9 plants and significantly down-regulated in the OsGF14h-OE plants. There "
            "is no heterologous expression, no recombinant enzyme, no in vitro reaction, no "
            "enzyme assay and no product peak anywhere in the document."
        ),
        "locator": (
            "PDF p. 1 title page and Introduction; p. 2-4 Materials and Methods and Results on "
            "the OsGF14h knockout and overexpression lines and the brassinolide sensitivity "
            "assay in Fig. 4A and 4B; p. 5-6 Results, the qRT-PCR analysis of the brassinoloid "
            "pathway genes with the passage naming OsBR6OX2, encoding CYP85A2, and OsD2, encoding "
            "CYP90D2, together with the brassinoloid metabolic genes CYP734A2 and CYP734A4; p. 7-9 "
            "Discussion; p. 10-13 Materials and Methods; p. 14-17 References"
        ),
        "action": (
            "Keep as a literature-association record rather than a source-grounded catalytic "
            "reaction for this paper, since the only observation is transcript abundance and the "
            "catalytic statement is a citation of Zhao and Li 2012. The event should be relinked "
            "to that primary paper, which is where the C-3 dehydrogenation of teasterone to "
            "3-dehydroteasterone by the rice OsD2 CYP90D2 was actually demonstrated, and this "
            "PMID kept only as a brassinoloid-signalling expression citation. The second "
            "substrate-product pair of the same enzyme, 6-deoxoTE to 6-deoxo3DT, is stated in "
            "the same sentence and is a separate reaction that should be registered separately "
            "and likewise attributed to Zhao and Li 2012. Eligible for external corroboration "
            "review, not for direct-evidence admission on the basis of this paper."
        ),
        "limitation": (
            "There is no catalytic or biochemical observation of CYP90D2 in this paper: no assay, "
            "no heterologous expression, no isolated product and no metabolite measurement, so "
            "the enzyme-substrate-product relation is carried entirely by a reference to another "
            "group's work and by the functional annotation of the gene."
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
