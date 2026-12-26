from __future__ import annotations

from chem_validation_router import route_family, validate_reaction_pair
from reaction_center_assert import assert_reaction_pair, normalize_assert_type


def test_router_cyclization_not_oxygenation():
    assert route_family("Oxidative cyclization").name == "cyclization"
    assert route_family("Aryl-aryl ether formation").name == "cyclization"
    assert route_family("methylenedioxy bridge").name == "cyclization"
    assert route_family("Hydrolysis").name == "pending"
    assert route_family("Hydroxylation").name == "oxygenation"
    assert route_family("O-Demethylation").name == "chain_trim"
    assert route_family("Ring expansion").name == "rearrangement"
    assert route_family("C-C cleavage").name == "cleavage"
    assert route_family("Glycosylation").name == "pending"
    assert normalize_assert_type("Cyclization") == "Cyclization"


def test_hydroxylation_mcs_strict():
    hit = validate_reaction_pair("c1ccccc1", "Oc1ccccc1", "Hydroxylation")
    assert hit.status == "PASS"
    assert hit.validation_family == "oxygenation"
    assert hit.mcs_veto is True


def test_demethylation_chain_trim():
    hit = validate_reaction_pair("COc1ccccc1", "Oc1ccccc1", "Demethylation")
    assert hit.status == "PASS"
    assert hit.validation_family == "chain_trim"


def test_oxidative_cyclization_ring_plus_one_dmass_h2():
    # diarylethane-diol C–C coupling: new ring, −2H
    sub = "Oc1ccccc1CCc1ccccc1O"
    prod = "Oc1cccc2c1CCc1cccc(O)c1-2"
    hit = validate_reaction_pair(sub, prod, "Oxidative cyclization")
    assert hit.validation_family == "cyclization"
    assert hit.mcs_veto is False
    assert hit.status == "PASS"
    assert hit.subtype == "oxidative_cyclization"
    assert "RingCount" in hit.note


def test_cyclization_not_killed_by_mcs75():
    sub = "Oc1ccccc1CCc1ccccc1O"
    prod = "Oc1cccc2c1CCc1cccc(O)c1-2"
    via_alias = assert_reaction_pair(sub, prod, "ring closure")
    assert via_alias.status == "PASS"
    assert via_alias.mcs_veto is False


def test_dimerization_heavy_atom_doubling():
    hit = validate_reaction_pair("Oc1ccccc1", "Oc1ccc(-c2ccc(O)cc2)cc1", "Dimerization")
    assert hit.validation_family == "cyclization"
    assert hit.status == "PASS"
    assert hit.subtype == "dimerization_or_coupling"


def test_rearrangement_ring_size_change_net_zero():
    # methylenecyclopentane → cyclohexene, Δ~0, ring size 5→6
    hit = validate_reaction_pair("C=C1CCCC1", "C1=CCCCC1", "Rearrangement")
    assert hit.validation_family == "rearrangement"
    assert hit.status == "PASS"


def test_cleavage_product_subset():
    hit = validate_reaction_pair("CCc1ccccc1", "c1ccccc1", "C-C cleavage")
    assert hit.validation_family == "cleavage"
    assert hit.status == "PASS"
    assert hit.subtype == "product_subset_of_substrate"


def test_unknown_type_is_rule_pending_not_fail():
    hit = validate_reaction_pair("CCO", "CC=O", "Glycosylation")
    assert hit.status == "RULE_PENDING"
    assert hit.subtype == "false_positive_not_p450_step"


def test_oxidation_dispatches_to_cyclization():
    sub = "Oc1ccccc1CCc1ccccc1O"
    prod = "Oc1cccc2c1CCc1cccc(O)c1-2"
    hit = validate_reaction_pair(sub, prod, "Oxidation")
    assert hit.validation_family == "cyclization"
    assert hit.status == "PASS"
    assert hit.dispatch_reason.startswith("Δrings=")


def test_oxidation_three_shot_to_carboxyl():
    hit = validate_reaction_pair("Cc1ccccc1", "O=C(O)c1ccccc1", "Oxidation")
    assert hit.validation_family == "oxygenation"
    assert hit.status == "PASS"
    assert hit.subtype in {"methyl_to_carboxyl", "double_oxygen_insertion"}


def test_oxidation_plus14_to_aldehyde():
    hit = validate_reaction_pair("Cc1ccccc1", "O=Cc1ccccc1", "Oxidation")
    assert hit.status == "PASS"
    assert hit.subtype in {"methyl_to_carbonyl", "oxo_from_CH2"}


def test_other_unclassified_is_review_not_fail():
    # same heavy scaffold, no ring/C/O cue
    hit = validate_reaction_pair("CCCC", "CCCC", "Other")
    assert hit.status == "REVIEW"
    assert hit.subtype == "structure_unclassified"


def test_text_label_mode_ignores_structure():
    hit = validate_reaction_pair("CCO", "c1ccccc1", "Hydroxylation", mode="text_label")
    assert hit.status == "PASS"


def test_global_mcs_rejects_unrelated_pair():
    hit = validate_reaction_pair("CCO", "c1ccccc1", "Hydroxylation", mode="global_mcs")
    assert hit.status == "FAIL"


def test_no_dispatcher_keeps_oxidation_in_oxygenation():
    sub = "Oc1ccccc1CCc1ccccc1O"
    prod = "Oc1cccc2c1CCc1cccc(O)c1-2"
    off = validate_reaction_pair(sub, prod, "Oxidation", mode="no_dispatcher")
    on = validate_reaction_pair(sub, prod, "Oxidation", mode="full")
    assert on.validation_family == "cyclization"
    assert off.dispatch_reason == "dispatcher_off"
