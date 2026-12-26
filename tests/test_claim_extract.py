"""Claim extractor: no window stitching, no negated-as-positive."""

from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from claim_extract import (  # noqa: E402
    enzyme_is_negated,
    extract_claim_sentence,
    join_hyphen_linebreaks,
    looks_like_layout_stitch,
)


def test_hyphen_linebreak():
    raw = "correspond-\ning in vitro conversions"
    assert "corresponding" in join_hyphen_linebreaks(raw)


def test_exception_of_cyp267a1_is_negated():
    sent = (
        "Thus, all of the tested P450s closely related to EpoK, "
        "with the exception of CYP267A1, are able to convert epothilone D."
    )
    assert enzyme_is_negated(sent, "CYP267A1")
    assert not enzyme_is_negated(sent, "CYP266A1")
    hit = extract_claim_sentence(sent, "CYP267A1", "epothilone D")
    assert hit is None


def test_positive_cyp266a1_kept():
    sent = (
        "As shown in Table 3, CYP265A1 and CYP266A1 are able to convert "
        "epothilone D, with this compound representing the first presently "
        "identified substrate for each of these P450s."
    )
    hit = extract_claim_sentence(sent, "CYP266A1", "epothilone D")
    assert hit is not None
    assert "CYP266A1" in hit.text
    assert hit.verbatim


def test_reject_column_stitch():
    stitched = (
        "1B1 and especially CYP2J2 can rapidly metabolize dasatinib, imatinib, "
        "nilotinib and dasatinib target cells) of treated patients"
    )
    assert looks_like_layout_stitch(stitched)
    hit = extract_claim_sentence(stitched, "CYP2J2", "nilotinib")
    assert hit is None


def test_no_conversions_sentence_negated():
    sent = (
        "For the members of CYP109, CYP260 and CYP264 families and for CYP267A1, "
        "no conversions of epothilone D with any of the redox systems were observed."
    )
    assert enzyme_is_negated(sent, "CYP267A1")
    assert extract_claim_sentence(sent, "CYP267A1", "epothilone D") is None
    md = REPO / "output" / "literature_from_pdf" / "26445909.md"
    if not md.is_file():
        return
    text = md.read_text(encoding="utf-8")
    assert extract_claim_sentence(text, "CYP267A1", "epothilone D") is None
    pos = extract_claim_sentence(text, "CYP266A1", "epothilone D")
    assert pos is not None
    assert "exception of CYP267A1" not in pos.text


if __name__ == "__main__":
    test_hyphen_linebreak()
    test_exception_of_cyp267a1_is_negated()
    test_positive_cyp266a1_kept()
    test_reject_column_stitch()
    test_no_conversions_sentence_negated()
    print("ok")
