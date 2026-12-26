"""Shared helpers for the P1 remaining-98 original-PDF review.

Produces the same validated JSONL contract as p1_full_review_runner.py.
Read-only against the working SQLite; writes per-paper JSONL under work/.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
from pathlib import Path

import pymupdf

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
OUT = ROOT / "work/P1_evidence_review_20261118"
PDF_DIR = ROOT / "output/pdfs"
INPUTS = OUT / "runner"
REMAINING = OUT / "P1_REMAINING_98_INPUT.tsv"

VALID_VERDICTS = {"VERIFIED", "PARTIAL", "MISATTRIBUTED", "SECONDARY", "NEGATIVE", "UNRESOLVED"}
REQUIRED = {
    "event_id", "candidate_id", "pmid", "enzyme", "substrate", "product",
    "primary_quote_sha256", "primary_quote_preserved_in_master",
    "p1_ai_review_verdict", "p1_ai_review_basis", "p1_ai_source_locator",
    "p1_ai_recommended_action", "p1_ai_local_pdf_sha256", "p1_ai_limitation",
    "p1_human_verdict", "auto_admit", "formal_db_written",
    "reviewer_type", "review_status",
}


def sha_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def norm(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip().casefold()


def load_remaining() -> list[dict]:
    lines = REMAINING.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:] if line.strip()]


def group_by_pmid(rows: list[dict]) -> dict[str, list[dict]]:
    grouped: dict[str, list[dict]] = {}
    for row in rows:
        grouped.setdefault(row["pmid_assigned"], []).append(row)
    return grouped


def pdf_path(pmid: str) -> Path:
    return PDF_DIR / f"{pmid}.pdf"


def page_texts(pmid: str) -> list[str]:
    doc = pymupdf.open(pdf_path(pmid))
    try:
        return [page.get_text() for page in doc]
    finally:
        doc.close()


def find_pages(pmid: str, needles: list[str]) -> dict[str, list[int]]:
    """Map each needle to the 1-based pages whose text contains it."""
    hits: dict[str, list[int]] = {n: [] for n in needles}
    for index, text in enumerate(page_texts(pmid), start=1):
        flat = norm(text)
        for needle in needles:
            if norm(needle) in flat:
                hits[needle].append(index)
    return hits


def best_excerpt(pmid: str, needles: list[str]) -> tuple[str, int | None]:
    """Return the first verbatim page substring containing any needle."""
    for index, text in enumerate(page_texts(pmid), start=1):
        flat = norm(text)
        for needle in needles:
            key = norm(needle)
            if key and key in flat:
                return text, index
    return "", None


def write_paper(pmid: str, rows: list[dict], decisions: list[dict]) -> Path:
    """Write and self-validate the per-paper JSONL output."""
    pdf = pdf_path(pmid)
    pdf_hash = sha_file(pdf)
    records = []
    for row, decision in zip(rows, decisions):
        record = {
            "event_id": row["event_id"],
            "candidate_id": row["candidate_id"],
            "enzyme": row["enzyme"],
            "substrate": row["substrate"],
            "product": row["product"],
            "pmid": pmid,
            "primary_quote_sha256": sha_text(row["primary_quote"]),
            "primary_quote_preserved_in_master": True,
            "p1_ai_review_verdict": decision["verdict"],
            "p1_ai_review_basis": decision["basis"],
            "p1_ai_source_locator": decision["locator"],
            "p1_ai_recommended_action": decision["action"],
            "p1_ai_local_pdf_sha256": pdf_hash,
            "p1_ai_limitation": decision.get("limitation", ""),
            "p1_human_verdict": "",
            "auto_admit": "N",
            "formal_db_written": "N",
            "reviewer_type": "AI_SOURCE_REVIEW",
            "review_status": "AI_INDEPENDENT_REVIEW_PENDING_HUMAN_BATCH_ACCEPTANCE",
        }
        excerpt = decision.get("excerpt", "")
        page = decision.get("page")
        if excerpt:
            record["p1_ai_original_pdf_excerpt"] = excerpt
            record["p1_ai_original_pdf_page"] = page
        else:
            record["p1_ai_original_pdf_excerpt"] = ""
            record["p1_ai_original_pdf_page"] = None
        records.append(record)

    dest = OUT / f"P1_REVIEW_PMID{pmid}_AI独立复核.jsonl"
    tmp = dest.with_suffix(".jsonl.tmp")
    tmp.write_text(
        "".join(json.dumps(r, ensure_ascii=False) + "\n" for r in records), encoding="utf-8"
    )
    os.replace(tmp, dest)
    validate(pmid, rows, dest, pdf_hash)
    return dest


def validate(pmid: str, rows: list[dict], path: Path, pdf_hash: str) -> None:
    data = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    ids = {r["event_id"] for r in data}
    if len(data) != len(ids) or ids != {r["event_id"] for r in rows}:
        raise SystemExit(f"{pmid}: event-ID set/count mismatch")
    doc = pymupdf.open(pdf_path(pmid))
    try:
        pages = [page.get_text() for page in doc]
    finally:
        doc.close()
    by_id = {r["event_id"]: r for r in rows}
    for record in data:
        source = by_id[record["event_id"]]
        if not REQUIRED.issubset(record):
            raise SystemExit(f"{pmid}: missing required keys")
        if record["candidate_id"] != source["candidate_id"]:
            raise SystemExit(f"{pmid}: identity mismatch")
        if record["p1_ai_review_verdict"] not in VALID_VERDICTS:
            raise SystemExit(f"{pmid}: invalid verdict")
        if record["primary_quote_sha256"] != sha_text(source["primary_quote"]):
            raise SystemExit(f"{pmid}: quote hash mismatch")
        if record["p1_ai_local_pdf_sha256"] != pdf_hash:
            raise SystemExit(f"{pmid}: PDF hash mismatch")
        if record["p1_human_verdict"] != "" or record["auto_admit"] != "N" or record["formal_db_written"] != "N":
            raise SystemExit(f"{pmid}: admission boundary changed")
        if not record["p1_ai_review_basis"].strip() or not record["p1_ai_source_locator"].strip():
            raise SystemExit(f"{pmid}: missing basis/locator")
        excerpt = record.get("p1_ai_original_pdf_excerpt", "")
        page = record.get("p1_ai_original_pdf_page")
        if excerpt:
            if not isinstance(page, int) or page < 1 or page > len(pages):
                raise SystemExit(f"{pmid}: invalid excerpt page")
            if norm(excerpt) not in norm(pages[page - 1]):
                raise SystemExit(f"{pmid}: excerpt not replayed on page {page}")
        elif page not in (None, ""):
            raise SystemExit(f"{pmid}: excerpt page without excerpt")


def build_input(pmid: str, rows: list[dict]) -> Path:
    pdf = pdf_path(pmid)
    payload = {
        "pmid": pmid,
        "pdf": str(pdf),
        "pdf_sha256": sha_file(pdf),
        "events": rows,
        "event_count": len(rows),
    }
    dest = INPUTS / f"input_PMID{pmid}.json"
    dest.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return dest


def summarize() -> None:
    from collections import Counter

    rows = load_remaining()
    done = set()
    counts = Counter()
    for path in OUT.glob("P1_REVIEW_PMID*_AI独立复核.jsonl"):
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                record = json.loads(line)
                done.add(record["event_id"])
                counts[record["p1_ai_review_verdict"]] += 1
    print(f"remaining={len(rows)} done={len(done)} verdicts={dict(counts)}")
