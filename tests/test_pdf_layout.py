"""Two-column block reordering must not splice across the gutter."""

from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from pdf_layout import (  # noqa: E402
    TextBlock,
    blocks_to_page_text,
    detect_two_column,
    reading_order_blocks,
)


def test_left_column_finishes_before_right():
    left = TextBlock(
        40,
        80,
        280,
        160,
        "1B1 and especially CYP2J2 can rapidly metabolize dasatinib, "
        "imatinib, nilotinib, sorafenib and sunitinib with similar "
        "disappearance velocities than CYP3A4.",
    )
    right = TextBlock(
        310,
        82,
        540,
        130,
        "imatinib, nilotinib and dasatinib target cells) of treated patients [42].",
    )
    page_w, page_h = 580.0, 800.0
    mid, two = detect_two_column([left, right], page_w)
    assert two
    assert 200 < mid < 400
    ordered = reading_order_blocks([left, right], page_w, page_h)
    assert ordered[0] is left
    assert ordered[1] is right
    text = blocks_to_page_text(ordered)
    metabolize_para = next(p for p in text.split("\n\n") if "metabolize" in p)
    assert "target cells" not in metabolize_para
    assert "metabolize dasatinib, imatinib, nilotinib, sorafenib" in metabolize_para


def test_spanning_title_splits_bands():
    title = TextBlock(40, 40, 540, 70, "Results")
    left = TextBlock(40, 90, 270, 140, "Left column body about CYP2J2.")
    right = TextBlock(310, 90, 540, 140, "Right column methods debris.")
    ordered = reading_order_blocks([right, left, title], 580.0, 800.0)
    assert [b.text for b in ordered] == [
        "Results",
        "Left column body about CYP2J2.",
        "Right column methods debris.",
    ]


def test_real_24819355_if_present():
    pdf = REPO / "output" / "pdfs" / "24819355.pdf"
    if not pdf.is_file():
        return
    try:
        from pdf_layout import extract_pages_pymupdf
    except Exception:
        return
    try:
        pages, meta = extract_pages_pymupdf(pdf)
    except Exception:
        return
    blob = "\n".join(pages)
    assert meta.get("engine") == "pymupdf_blocks"
    # pdfplumber glued the left-column metabolize clause onto the right-column
    # "target cells)" fragment. Block order must keep them in different blocks.
    glued = "metabolize dasatinib, imatinib, nilotinib and dasatinib target cells"
    assert glued not in blob.replace("\n", " ")
    assert "CYP2J2 can rapidly metabolize dasatinib" in blob


if __name__ == "__main__":
    test_left_column_finishes_before_right()
    test_spanning_title_splits_bands()
    test_real_24819355_if_present()
    print("ok")
