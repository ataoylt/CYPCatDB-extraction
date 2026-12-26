from biosynth_microbe_panel import (
    is_biosynth_microbe_extraction_row,
    salvage_panel_organism,
)


def test_filipin_paper_kept():
    assert is_biosynth_microbe_extraction_row(
        "This is",
        "Functional analysis of filipin tailoring genes from Streptomyces filipinensis",
        "FilC",
    )
    assert salvage_panel_organism(
        "This is",
        "Functional analysis of filipin tailoring genes from Streptomyces filipinensis",
        "FilC",
    ).lower().startswith("streptomyces")


def test_epothilone_paper_kept():
    assert is_biosynth_microbe_extraction_row(
        "Enzyme is",
        "Highly Efficient CYP167A1 (EpoK) dependent Epothilone B Formation",
        "CYP266A1",
    )


def test_mibig_pubmed_strings():
    import json
    from pathlib import Path
    from harvest_biosynth_microbe import collect_reference_ids

    p = Path("data/mibig/mibig_json_4.0/BGC0000055.json")
    if not p.is_file():
        return
    pmids, _ = collect_reference_ids(json.loads(p.read_text()))
    assert "11336289" in pmids

    assert not is_biosynth_microbe_extraction_row(
        "Enzyme is",
        "Higher sterol content regulated by CYP51 with concomitant lower phospholipid content",
        "CYP51",
    )
