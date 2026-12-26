"""Decisions for P1 remaining-98, PMID 41897800 (CYP716C2, Eriobotrya japonica loquat).

Evidence read from the local PDF: p.1 title and Abstract, p.2 Introduction with the
sentence that states the EjCYP716C1/EjCYP716C2 C-2alpha hydroxylation of OA and UA and
cites reference 14, p.3 Materials and Methods on the MeJA treatment of loquat callus,
p.9-10 Results on the transcriptomic correlation with the triterpene biosynthetic genes
and the PlantCARE promoter analysis, p.12-13 Discussion, p.14-15 References with
reference 14.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "41897800"

EXCERPT = (
    "Then, EjCYP716C1 and EjCYP716C2 catalyzed\nC-2α hydroxylation of OA and UA to form maslinic acid (MA) and corosolic acid (CA),\n"
    "respectively [14]."
)
EXCERPT_METHODS = (
    "an integrated targeted metabolomic\nand transcriptomic approach to investigate the effect of exogenous MeJA on terpenoid\nbiosynthesis in loquat callus."
)

DECISIONS = {
    # ursolic acid -> corosolic acid
    "PCYP_EVT_f93c867b34577542": {
        "verdict": "SECONDARY",
        "basis": (
            "The paper states the catalytic relation explicitly and in the correct direction, "
            "namely that EjCYP716C1 and EjCYP716C2 catalyzed C-2alpha hydroxylation of OA and UA "
            "to form maslinic acid and corosolic acid respectively, so enzyme member, substrate, "
            "product and reaction direction are all correct for the recorded pairing. However the "
            "statement is a retrospective citation of the authors' own earlier work rather than "
            "a result produced in this paper, the preceding sentence reads 'Previously, we had "
            "characterized key steps in loquat triterpene biosynthesis', and the citation is "
            "reference 14, Su W. et al., Polyploidy underlies co-option and diversification of "
            "biosynthetic triterpene pathways in the apple tribe, PNAS 2021, in which Wenbing Su "
            "is the corresponding author of the present paper. The experiments performed in this "
            "paper are the methyl jasmonate treatment of loquat callus followed by targeted "
            "metabolomics and transcriptomics; the only handling of EjCYP716C2 inside the Results "
            "is a positive transcript correlation with jasmonate response genes and the "
            "identification of a MeJA-responsive TGACG cis-element in its promoter, neither of "
            "which measures any catalytic activity."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, the MeJA callus metabolomic and transcriptomic design; "
            "p. 2 Introduction, the paragraph stating the EjCYP716C1/EjCYP716C2 C-2alpha "
            "hydroxylation of OA and UA with the citation to reference 14; p. 3 Materials and "
            "Methods on the MeJA elicitation and the metabolomic and transcriptomic workflow; "
            "p. 9-10 Results, the correlation of EjCYP716C1 and EjCYP716C2 with jasmonate "
            "response genes in Figure 7 and the PlantCARE TGACG motif analysis of the "
            "EjCYP716A1, EjCYP716A2 and EjCYP716C2 promoters in Table S4; p. 12-13 Discussion; "
            "p. 14-15 References, entry 14 for the PNAS 2021 paper"
        ),
        "action": (
            "Retain as a literature-association level record rather than a source-grounded "
            "catalytic reaction for this paper. The chemical claim itself is sound and should be "
            "credited to reference 14, Su W. et al., PNAS 2021, 118, e2101767118, which is the "
            "paper that actually carries the EjCYP716C2 C-2alpha hydroxylation of ursolic acid "
            "experiment. Register the redirect there and, if the event must stay attached to this "
            "PMID, mark it as an author-reported secondary citation with the limitation stated "
            "explicitly. Eligible for external corroboration review, not for direct-evidence "
            "admission on the basis of this paper."
        ),
        "limitation": (
            "No catalytic assay, no product peak and no enzyme-substrate-product closure is "
            "reported in this paper for EjCYP716C2. The functional statement is a self-citation "
            "of an earlier paper by the same corresponding author, and the paper itself states "
            "that further functional validation is needed for the regulatory model it proposes, "
            "which indicates the authors treat the regulatory role as a hypothesis."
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
