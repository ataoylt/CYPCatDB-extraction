"""Record P1 report approval and source-grounded AI reviews outside formal tables.

The 152-row supplied TSV is copied byte-for-byte. The second-batch judgments below
are explicit scientific decisions for PMID 37186600, not a general admission rule.
"""

from __future__ import annotations

import csv
import hashlib
import json
import shutil
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MASTER = Path("/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_DUAL_SMILES_2124_EVIDENCE_01/CORE_2124/P1_1907_EVENT_QUOTE_DETAIL.tsv")
BATCH01 = Path("/Users/yangliantao/Downloads/PCYPCatDB_P1_BATCH01_152_AI独立复核.tsv")
PDF = ROOT / "output/pdfs/37186600.pdf"
OUT = ROOT / "work/P1_evidence_review_20261118"


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main() -> None:
    master = rows(MASTER)
    batch = rows(BATCH01)
    by_id = {r["event_id"]: r for r in master}
    assert len(master) == len(by_id) == 1907
    assert len(batch) == len({r["event_id"] for r in batch}) == 152
    expected = {"VERIFIED": 65, "PARTIAL": 35, "MISATTRIBUTED": 13,
                "SECONDARY": 2, "NEGATIVE": 35, "UNRESOLVED": 2}
    assert dict(Counter(r["p1_ai_review_verdict"] for r in batch)) == expected
    assert len({r["pmid_assigned"] for r in batch}) == 9
    for r in batch:
        m = by_id[r["event_id"]]
        for key in ("candidate_id", "enzyme", "substrate", "product", "pmid_assigned", "primary_quote", "primary_page"):
            assert r[key] == m[key], (r["event_id"], key)
        assert r["p1_human_verdict"] == ""
        assert r["quote_is_ai_written"] == "N"
        assert r["auto_admit"] == r["formal_db_written"] == "N"

    OUT.mkdir(parents=True, exist_ok=True)
    dest = OUT / "P1_BATCH01_152_AI独立复核_原样保存.tsv"
    if dest.exists():
        assert sha(dest) == sha(BATCH01)
    else:
        shutil.copyfile(BATCH01, dest)

    now = datetime.now(timezone.utc).isoformat()
    approval = {
        "record_type": "HUMAN_REPORT_LEVEL_APPROVAL_OF_AI_EVIDENCE_REVIEW",
        "batch": "P1_BATCH01", "event_count": 152, "pmid_count": 9,
        "reviewer_name_as_provided": "啊涛",
        "approval_source": "2026-11-18 conversation: user approved all 152 AI independent review results as Evidence Working Layer",
        "approval_scope": "Batch-level acceptance of AI review and six-way disposition for evidence working layer",
        "not_individual_row_human_signoff": True,
        "p1_human_verdict_left_blank": True,
        "not_formal_event_or_claim_admission": True,
        "formal_a_b_grades_unchanged": True,
        "verdict_counts": expected,
        "limitations": ["PMID 40435688 had no independently replayed PDF/SI binary in the supplied AI review; 10 current labels accepted only at work-layer scope"],
        "source_tsv_sha256": sha(BATCH01), "master_tsv_sha256": sha(MASTER),
        "recorded_utc": now,
    }
    approval_path = OUT / "P1_BATCH01_152_批次级认可.json"
    if approval_path.exists():
        old = json.loads(approval_path.read_text(encoding="utf-8"))
        assert old["source_tsv_sha256"] == approval["source_tsv_sha256"]
    else:
        approval_path.write_text(json.dumps(approval, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    batch2 = [r for r in master if r["pmid_assigned"] == "37186600"]
    assert len(batch2) == 50
    assert PDF.is_file()
    decisions = []
    for r in batch2:
        member = r["enzyme"] in {"GmC4H2", "GmC4H14", "GmC4H20"}
        chemically_identical = r["event_id"] == "PCYP_EVT_a3d0db3790ec53b2"
        if member:
            verdict = "VERIFIED"
            basis = "Original paper Results p.13 identifies this cloned soybean member in yeast microsomes, trans-cinnamic acid substrate, p-coumaric acid product, and empty-vector negative control; Fig.7 (PDF p.14) shows member-specific HPLC peak."
            action = "Keep as member-specific direct assay evidence; independently check duplicate Event/Claim and chemistry before any formal admission."
            locator = "PDF pp.5-6 methods; p.13 Functional characterization; p.14 Fig.7"
        elif chemically_identical:
            verdict = "MISATTRIBUTED"
            basis = "Candidate substrate and product have identical supplied SMILES (p-coumarate); original assay instead feeds trans-cinnamic acid and detects p-coumaric acid."
            action = "Correct the substrate identity in candidate layer; do not count this self-conversion as catalysis."
            locator = "PDF p.13 Results; p.14 Fig.7"
        else:
            verdict = "SECONDARY"
            basis = "Bound primary_quote is the introductory pathway summary on PDF p.2. It describes generic C4H and cites earlier literature; this paper's direct assay is specifically GmC4H2, GmC4H14 and GmC4H20."
            action = "Retain as background pathway quote; do not treat generic C4H row as an additional independently assayed member or duplicate formal reaction."
            locator = "PDF p.2 Introduction; p.13 Results; p.14 Fig.7"
        decisions.append({
            "event_id": r["event_id"], "candidate_id": r["candidate_id"],
            "pmid": "37186600", "enzyme": r["enzyme"],
            "substrate": r["substrate"], "product": r["product"],
            "primary_quote_sha256": hashlib.sha256(r["primary_quote"].encode()).hexdigest(),
            "primary_quote_preserved_in_master": True,
            "p1_ai_review_verdict": verdict, "p1_ai_review_basis": basis,
            "p1_ai_source_locator": locator, "p1_ai_recommended_action": action,
            "p1_ai_local_pdf_sha256": sha(PDF),
            "p1_human_verdict": "", "auto_admit": "N", "formal_db_written": "N",
            "reviewer_type": "AI_SOURCE_REVIEW", "review_status": "AI_INDEPENDENT_REVIEW_PENDING_HUMAN_BATCH_ACCEPTANCE",
        })
    assert dict(Counter(x["p1_ai_review_verdict"] for x in decisions)) == {"SECONDARY": 46, "VERIFIED": 3, "MISATTRIBUTED": 1}
    decision_path = OUT / "P1_BATCH02_PMID37186600_AI独立复核.jsonl"
    payload = "".join(json.dumps(x, ensure_ascii=False) + "\n" for x in decisions)
    decision_path.write_text(payload, encoding="utf-8")
    status = {
        "master_events": 1907, "batch01_approved_work_layer_events": 152,
        "batch02_ai_reviewed_events": 50, "batch02_pmid": "37186600",
        "batch02_verdict_counts": dict(Counter(x["p1_ai_review_verdict"] for x in decisions)),
        "not_human_signed_batch02": True,
        "remaining_without_ai_review_in_this_work_layer": 1907 - 152 - 50,
        "formal_event_claim_changes": 0,
        "source_master_sha256": sha(MASTER), "source_batch01_sha256": sha(BATCH01),
        "source_pdf_sha256": sha(PDF), "recorded_utc": now,
    }
    (OUT / "P1_CONTINUATION.json").write_text(json.dumps(status, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(status, ensure_ascii=False))


if __name__ == "__main__":
    main()
