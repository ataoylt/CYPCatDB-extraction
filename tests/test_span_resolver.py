"""Tests for v3 evidence span resolver."""

from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from span_resolver import (  # noqa: E402
    EvidenceSpanResult,
    build_document_index,
    resolve_evidence_span,
    resolve_md_path,
)


def test_resolve_md_path_doi_csv_columns():
    md = REPO / "output" / "literature_from_pdf" / "10.1101_2024.09.24.614729.md"
    if not md.is_file():
        return
    hit = resolve_md_path(
        REPO,
        "",
        "",
        row={
            "PDF文件名": "10.1101_2024.09.24.614729.pdf",
            "文献ID": "DOI:10.1101/2024.09.24.614729",
            "对应Markdown路径": str(md).replace("/", "\\"),
        },
    )
    assert hit is not None
    assert hit.resolve() == md.resolve()


def test_35595763_isoliquiritigenin_span():
    md_path = REPO / "output" / "literature_from_pdf" / "35595763.md"
    if not md_path.is_file():
        return

    row = {
        "酶": "CYP75B",
        "底物": "isoliquiritigenin",
        "产物": "butein",
        "source_file": "35595763.pdf",
        "PubMed_ID": "35595763",
        "text_section": "Results",
        "ai_notes": (
            "Recombinant DvCH3H (CYP75B) converted isoliquiritigenin to butein "
            "in the presence of CrCPR and NADPH."
        ),
    }
    result = resolve_evidence_span(row, repo_root=REPO, md_path=md_path)
    assert result.span_match_method != "unresolved"
    assert result.evidence_span
    assert "isoliquiritigenin" in result.evidence_span.lower()
    assert "butein" in result.evidence_span.lower()
    assert result.evidence_start is not None
    assert result.evidence_end is not None
    assert result.source_sha256

    doc = build_document_index(md_path)
    assert doc.text[result.evidence_start : result.evidence_end] == result.evidence_span

    as_result = EvidenceSpanResult(**result.__dict__)
    assert as_result.validate_slice()


if __name__ == "__main__":
    test_resolve_md_path_doi_csv_columns()
    test_35595763_isoliquiritigenin_span()
    print("ok")
