"""Tests for extraction_sanity hard-rule gateway."""

from extraction_sanity import (
    apply_citation_evidence_downgrade,
    apply_hard_sanity_checks,
    apply_section_evidence_gate,
    fails_enzyme_hard_rule,
    fails_organism_institution,
    reaction_direction_is_ambiguous,
)


def test_blocks_pathway_abbrev_enzyme():
    blocked, reason = fails_enzyme_hard_rule("DC")
    assert blocked and "pathway_diagram_abbrev" in reason


def test_allows_cyp_name():
    blocked, _ = fails_enzyme_hard_rule("CYP716A83")
    assert not blocked


def test_blocks_institution_as_organism():
    blocked, reason = fails_organism_institution("Helliwell et al., University of Oxford")
    assert blocked and "institution_blacklist" in reason


def test_citation_downgrades_in_vitro():
    ev, conf, flag = apply_citation_evidence_downgrade(
        "In vitro", evidence_raw="Previous work showed conversion [14]"
    )
    assert ev == "Pathway_inference"
    assert conf == "Needs_review"
    assert flag == "Citation_Background"


def test_low_trust_section_downgrades():
    ev, conf, flag = apply_section_evidence_gate("In vitro", text_section="Introduction")
    assert ev == "Pathway_inference"
    assert flag == "Low_Trust_Section"


def test_direction_ambiguous_production_and():
    ambig, reason = reaction_direction_is_ambiguous(
        ai_notes="production of asiatic acid and madecassic acid in roots",
        substrate="asiatic acid",
        product="madecassic acid",
    )
    assert ambig and "co_occurrence" in reason


def test_hard_sanity_quarantine_bad_enzyme():
    row = apply_hard_sanity_checks(
        {
            "酶": "KO",
            "source_organism": "Oryza sativa",
            "evidence_type": "In vitro",
            "底物": "A",
            "产物": "B",
        }
    )
    assert row is not None
    assert row["review_flag"] == "Hard_Sanity_Enzyme"
    assert row.get("data_tier_hint") == "Quarantine"
