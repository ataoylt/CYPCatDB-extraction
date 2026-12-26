"""Decisions for P1 remaining-98, PMID 9681018 (CYP80B1, Eschscholzia californica).

Evidence read from the local PDF: p.4 Results (baculovirus expression, HPLC and
CI-MS product identification, Fig. 3), p.5 Results (substrate specificity,
characterisation, Km), p.6 Discussion.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "9681018"

EXCERPT_MS_HPLC = (
    "When either Sf9 cells or\nmicrosomes were provided with 100 µM (S)-N-methylco-\nclaurine in "
    "the presence of 400 µM NADPH, a more polar\nproduct was formed with two of the three "
    "cytochromes\ntested, as detected by HPLC."
)
EXCERPT_PRODUCT_ID = (
    "Isolation of the enzymatic reaction\nproduct followed by UV and mass spectrometric "
    "analysis\nidentiﬁed it as consistent with the chemical structure of\n39-hydroxy-N-methylcoclaurine"
)
EXCERPT_KM = (
    "a Km of 15 µM for the substrate (S)-N-methylcoclaurine."
)

DECISIONS = {
    # (S)-N-methylcoclaurine -> (S)-3'-hydroxy-N-methylcoclaurine
    "PCYP_EVT_c4b5e39e9c33adfd": {
        "verdict": "VERIFIED",
        "basis": (
            "The reaction is closed by direct experimentation. CYP80B1v1 and CYP80B1v2 from "
            "Eschscholzia californica were expressed in baculovirus-infected Spodoptera "
            "frugiperda Sf9 cells, and with 100 uM (S)-N-methylcoclaurine and 400 uM NADPH "
            "a more polar product was formed, resolved by HPLC (Fig. 3a-b) with the "
            "uninfected-cell lane showing no transformation. The product was identified by "
            "UV and mass spectrometry as 3'-hydroxy-N-methylcoclaurine (CI-MS m/z 316, 192, "
            "123), and the retention time matched (S)-6-O-methyllaudanosoline at 14.7 min "
            "against the substrate at 16.5 min. Activity required the E. californica P450 "
            "reductase, rising from 100 pkat without it to 330 pkat with it, and the "
            "enzyme was characterised as (S)-N-methylcoclaurine 3'-hydroxylase with a Km of "
            "15 uM. Enzyme member, source organism, substrate, product, position and "
            "direction are therefore all established within this paper."
        ),
        "locator": (
            "PDF p. 4 Results, 'Nomenclature and substrate specificity of the cytochromes "
            "P-450' (Sf9 and microsomal assays, NADPH dependence, reductase co-expression, "
            "CI-MS product identification, Fig. 3 HPLC chromatograms); p. 5 Results, "
            "'Characterization of (S)-N-methylcoclaurine 3'-hydroxylase' (Km, pH and "
            "temperature optima, substrate specificity, Fig. 4 reaction scheme, Fig. 5 "
            "substrate panel); p. 6 Discussion"
        ),
        "action": (
            "Retain as a source-grounded catalytic reaction for CYP80B1 with "
            "(S)-N-methylcoclaurine as substrate and (S)-3'-hydroxy-N-methylcoclaurine as "
            "product. Eligible for G6 review. Record the two alleles CYP80B1v1 and "
            "CYP80B1v2 as the enzyme members and note that the product is also named "
            "(S)-6-O-methyllaudanosoline."
        ),
        "limitation": (
            "The enzyme was assayed as baculovirus-expressed microsomal protein rather "
            "than purified enzyme, and the product identity rests on UV, CI-MS and "
            "retention time rather than on isolation and NMR of the product. The paper "
            "reports the reaction position as 3', which corresponds to the "
            "3'-hydroxylation product named in the event."
        ),
        "excerpt": EXCERPT_MS_HPLC,
        "page": 4,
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
