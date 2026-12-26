"""L3 lane: run the six-item G6 checklist against every P450RDB direct candidate.

G6 criteria:
  G1 enzyme member  - a specific CYP family member designation
  G2 source species - the organism that is the actual source of the enzyme
  G3 construct      - expression construct / heterologous system is stated
  G4 co-assay E-S-P - enzyme, substrate and product are tied in one experiment
  G5 product id     - the product is chemically identified (standard, MS, NMR)
  G6 direction/ctrl - reaction direction and empty-vector / negative controls

A candidate may only be promoted out of PENDING_G6 when all six pass. Every
failed item is recorded with the evidence that decided it, so the verdict can be
audited. Nothing is written to SQLite, Gold, G6 or the training set.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sqlite3
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import pymupdf

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "outputs/p1_lane_dispatch_20261122"

# G6 evidence markers, checked against the stored original quote plus the PDF.
G3_MARKERS = ["expressed in", "heterologously", "recombinant", "yeast", "escherichia",
               "e. coli", "insect cell", "baculovirus", "microsom", "plant cell",
               "suspension culture", "protoplast", "transient", "purified"]
G4_MARKERS = ["incubat", "reaction", "assay", "turnover", "conversion", "transformation",
               "produced", "formed", "yielded", "detected", "peak"]
G5_MARKERS = ["hplc", "lc-ms", "lc/ms", "gc-ms", "gc/ms", "ms/ms", "nmr", "m/z",
               "authentic standard", "retention time", "mass spectr", "tandem",
               "coelution", "co-elution"]
G6_MARKERS = ["empty vector", "ev-", "control", "without enzyme", "no enzyme",
               "inactivated", "heat-inactivated", "boiled", "background", "blank",
               "negative control"]


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def score_criterion(text: str, markers: list[str]) -> tuple[bool, str]:
    low = (text or "").lower()
    hits = [m for m in markers if m in low]
    return bool(hits), ("; ".join(hits[:5]) if hits else "no supporting statement found")


def main() -> None:
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)

    # current P450RDB routing state (last reconciliation entry per source row)
    state: dict[str, dict] = {}
    event_of: dict[str, str] = {}
    for sid, aj, eid in conn.execute(
        "SELECT source_row_id, after_json, event_id FROM p450rdb_route_reconciliation_history "
        "ORDER BY id"
    ):
        state[sid] = json.loads(aj)
        event_of[sid] = eid

    ev = {}
    for sid, verdict, pdf_path, pdf_page, quote, doc_key, basis in conn.execute(
        "SELECT source_row_id, scientific_verdict, pdf_path, pdf_page, verbatim_quote, "
        "document_key, scientific_basis FROM p450rdb_original_evidence"
    ):
        ev[sid] = {"verdict": verdict, "pdf_path": pdf_path, "pdf_page": pdf_page,
                   "quote": quote, "document_key": doc_key, "basis": basis or ""}
    conn.close()

    targets = [sid for sid, st in state.items()
               if st.get("review_state") == "P450RDB_ORIGINAL_SOURCE_PENDING_G6"]

    rows = []
    pass_counts: Counter[str] = Counter()
    outcome_counts: Counter[str] = Counter()
    pdf_cache: dict[str, pymupdf.Document] = {}

    for sid in sorted(targets):
        meta = ev.get(sid, {})
        quote = meta.get("quote") or ""
        basis = meta.get("basis") or ""
        pdf_path = meta.get("pdf_path") or ""

        # Confirm the stored quote really exists in the local PDF, so the G6
        # audit is performed on verifiable evidence.
        quote_located = "NOT_CHECKED"
        if pdf_path and Path(pdf_path).exists() and quote:
            doc = pdf_cache.get(pdf_path)
            if doc is None:
                doc = pymupdf.open(pdf_path)
                pdf_cache[pdf_path] = doc
            hit = False
            for i in range(doc.page_count):
                if quote in doc[i].get_text():
                    hit = True
                    break
            quote_located = "EXACT_SUBSTRING_FOUND" if hit else "NOT_FOUND_IN_PDF"

        # The audit corpus is the stored original quote plus the original review
        # basis only. The whole PDF is NOT used for scoring: a G6 criterion must
        # be satisfied by the evidence the record actually carries, otherwise the
        # check would silently pass on unrelated pages of the paper.
        corpus = (quote + " " + basis)

        # G1 enzyme member
        g1_hits = re.findall(r"CYP\s*-?\s*\d+[A-Za-z0-9]*", corpus)
        g1 = bool(g1_hits)
        g1_ev = ", ".join(sorted(set(g1_hits))[:4]) if g1 else "no CYP member designation found"

        # G2 source species
        species = ""
        m = re.search(r"\b([A-Z][a-z]{2,})\s+([a-z]{4,})\b", quote + " " + basis)
        if m:
            species = f"{m.group(1)} {m.group(2)}"
        g2 = bool(species)
        g2_ev = species if g2 else "source species not stated in the stored evidence"

        # G3 construct
        g3, g3_ev = score_criterion(corpus, G3_MARKERS)

        # G4 co-assay E-S-P
        g4, g4_ev = score_criterion(corpus, G4_MARKERS)

        # G5 product identification
        g5, g5_ev = score_criterion(corpus, G5_MARKERS)

        # G6 direction / controls
        g6, g6_ev = score_criterion(corpus, G6_MARKERS)

        checks = {"G1_enzyme_member": g1, "G2_source_species": g2, "G3_construct": g3,
                  "G4_co_assay_ESP": g4, "G5_product_identity": g5,
                  "G6_direction_controls": g6}
        passed = sum(1 for v in checks.values() if v)
        for k, v in checks.items():
            if v:
                pass_counts[k] += 1

        outcome = "G6_ALL_PASS_ELIGIBLE_FOR_VERIFIED_CORE" if passed == 6 else "PENDING_G6"
        outcome_counts[outcome] += 1

        rows.append({
            "source_row_id": sid,
            "event_id": event_of.get(sid, ""),
            "scientific_verdict": meta.get("verdict", ""),
            "document_key": meta.get("document_key", ""),
            "pdf_path": pdf_path, "pdf_page": meta.get("pdf_page", ""),
            "original_quote": quote,
            "quote_located_in_pdf": quote_located,
            "G1_enzyme_member": "PASS" if g1 else "FAIL",
            "G1_evidence": g1_ev,
            "G2_source_species": "PASS" if g2 else "FAIL",
            "G2_evidence": g2_ev,
            "G3_construct": "PASS" if g3 else "FAIL",
            "G3_evidence": g3_ev,
            "G4_co_assay_ESP": "PASS" if g4 else "FAIL",
            "G4_evidence": g4_ev,
            "G5_product_identity": "PASS" if g5 else "FAIL",
            "G5_evidence": g5_ev,
            "G6_direction_controls": "PASS" if g6 else "FAIL",
            "G6_evidence": g6_ev,
            "g6_checks_passed": passed,
            "g6_checks_total": 6,
            "g6_outcome": outcome,
            "verdict_core_eligible": "Y" if passed == 6 else "N",
            "note": ("all six G6 criteria carry supporting statements in the stored "
                     "original evidence; eligible for Verified Core subject to human "
                     "sign-off" if passed == 6 else
                     f"{6 - passed} criterion/criteria lack supporting statements; "
                     f"the record stays PENDING_G6 and is not admitted"),
        })

    for d in pdf_cache.values():
        d.close()

    cols = ["source_row_id", "event_id", "scientific_verdict", "document_key",
            "pdf_path", "pdf_page", "original_quote", "quote_located_in_pdf",
            "G1_enzyme_member", "G1_evidence", "G2_source_species", "G2_evidence",
            "G3_construct", "G3_evidence", "G4_co_assay_ESP", "G4_evidence",
            "G5_product_identity", "G5_evidence", "G6_direction_controls", "G6_evidence",
            "g6_checks_passed", "g6_checks_total", "g6_outcome", "verdict_core_eligible",
            "note"]
    def cell(v) -> str:
        s = str(v if v is not None else "")
        s = s.replace("\\", "\\\\")
        s = s.replace("\r\n", "\\n").replace("\r", "\\n").replace("\n", "\\n")
        s = s.replace("\t", "\\t")
        return s

    out_tsv = OUT / "L3_G6_AUDIT_RESULTS.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(cell(r.get(c, "")) for c in cols) + "\n")

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "L3_G6_DIRECT_CANDIDATE",
        "candidates": len(rows),
        "g6_outcome_counts": dict(outcome_counts),
        "g6_criterion_pass_counts": dict(pass_counts),
        "verdict_core_eligible": sum(1 for r in rows if r["verdict_core_eligible"] == "Y"),
        "sqlite_written": False,
        "gold_g6_training_written": False,
        "human_verdict_filled": 0,
        "results_tsv": str(out_tsv),
        "results_tsv_sha256": sha_file(out_tsv),
    }
    (OUT / "L3_G6_AUDIT_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
