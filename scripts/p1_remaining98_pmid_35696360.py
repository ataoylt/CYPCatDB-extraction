"""Decisions for P1 remaining-98, PMID 35696360 (CYP716A47, Panax ginseng).

Evidence read from the local PDF: p.1 title and Abstract on heavy-metal content and
ginsenosides across ginseng ages, p.2 Introduction, p.3-4 Results with the measurement of
the rate-limiting enzyme activities HMGR, SQE and CYP450 in Fig. 3 and the correlation
analyses in Fig. 4, p.5-7 Results with the principal component analysis in Figs. 5 and 6
and the discussion of the rate-limiting enzymes, p.8-9 Discussion, p.10 References, in
which entry 24 is the Han et al. 2011 Plant and Cell Physiology paper on CYP716A47.
"""

import sys

sys.path.insert(0, "/Users/yangliantao/Desktop/p450/plant_cyp450_crew/scripts")
import p1_remaining98_review as R

PMID = "35696360"

EXCERPT = (
    "The Cyt P450 enzyme CYP716A47 catalyzes the formation of pro-\ntopanaxadiol from dammarenediol-II during ginsenoside biosynthesis in Panax ginseng."
)
EXCERPT_ACTIVITY = (
    "Accordingly, we measured the activity of these rate-limiting enzymes."
)
EXCERPT_FIG = (
    "Fig 3. Enzyme activity in ginseng in different years. A: HMGR enzyme activity. B: SQE enzyme activity. C: CYP450 enzyme activity."
)

DECISIONS = {
    # dammarenediol-II -> protopanaxadiol
    "PCYP_EVT_f672804640fb7fae": {
        "verdict": "SECONDARY",
        "basis": (
            "The recorded pairing is chemically correct, but this paper does not generate it. "
            "The paper is an environmental and quality study of Panax ginseng of different ages, "
            "determining the heavy-metal content Cu, Cd, Pb, Hg and As in two- to six-year-old "
            "ginseng and the corresponding soils, together with the total ginsenoside content and "
            "the activity of the rate-limiting enzymes HMGR, SQE and CYP450, reported as a "
            "pan-CYP450 activity in units per gram of ginseng in Fig. 3C. The only occurrence of "
            "CYP716A47 in the whole document is inside the title of reference 24, the Han, Kim, "
            "Kwon and Choi 2011 Plant and Cell Physiology paper, whose title states that the "
            "cytochrome P450 enzyme CYP716A47 catalyzes the formation of protopanaxadiol from "
            "dammarenediol-II during ginsenoside biosynthesis in Panax ginseng. The words "
            "dammarenediol and protopanaxadol occur nowhere else, protopanaxadiol not at all, "
            "apart from that reference title. This paper therefore cites the catalytic fact "
            "rather than demonstrating it."
        ),
        "locator": (
            "PDF p. 1 title and Abstract, the heavy-metal and ginsenoside design across ginseng "
            "ages; p. 3 Results, the measurement of the rate-limiting enzyme activities HMGR, "
            "SQE and CYP450 in Fig. 3 and the correlation analyses in Fig. 4; p. 5-7 Results with "
            "the principal component analysis in Figs. 5 and 6; p. 8-9 Discussion; p. 10 "
            "References, entry 24, the Han et al. 2011 Plant and Cell Physiology paper with PMID "
            "22039120, which is the source that actually carries the CYP716A47 catalysis"
        ),
        "action": (
            "Relink the event to the paper that actually carries the experiment, Han JY, Kim HJ, "
            "Kwon YS and Choi YE, The Cyt P450 enzyme CYP716A47 catalyzes the formation of "
            "protopanaxadiol from dammarenediol-II during ginsenoside biosynthesis in Panax "
            "ginseng, Plant and Cell Physiology 2011, 52, 2062-2073, PMID 22039120, and keep "
            "the present paper only as a background citation for the rate-limiting enzyme "
            "concept in ginsenoside biosynthesis. Mark the present record as an author-reported "
            "secondary citation with the limitation stated explicitly, and do not admit it on "
            "direct evidence. Eligible for external corroboration review."
        ),
        "limitation": (
            "The citation is a bibliographic reference whose title happens to state the catalytic "
            "relation, so there is no experimental observation of the reaction in this paper, no "
            "product peak, no enzyme assay specific to CYP716A47 and no kinetic data. The "
            "paper's own CYP450 measurement is a generic activity that is not attributed to "
            "CYP716A47 and cannot be linked to the dammarenediol-II to protopanaxadiol step."
        ),
        "excerpt": EXCERPT,
        "page": 10,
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
