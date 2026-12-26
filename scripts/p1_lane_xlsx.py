"""Build the consolidated Excel deliverable for the P1 / P450RDB lane execution.

One workbook, one sheet per lane, plus a dashboard sheet with the headline
numbers. Control characters that Excel cannot store are replaced with spaces;
soft hyphens and non-breaking spaces are preserved because they are part of the
verbatim excerpt.
"""

from __future__ import annotations

import csv
import json
from datetime import datetime, timezone
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
OUT = ROOT / "outputs/p1_lane_dispatch_20261122"

_ILLEGAL = dict.fromkeys(
    [c for c in range(0x00, 0x20) if c not in (0x09, 0x0A, 0x0D)] + [0x7F],
    " ",
)


def clean(value) -> str:
    if value is None:
        return ""
    return str(value).translate(_ILLEGAL)


def unescape(v: str) -> str:
    out = []
    i = 0
    s = v or ""
    while i < len(s):
        if s[i] == "\\" and i + 1 < len(s):
            nxt = s[i + 1]
            if nxt == "n":
                out.append("\n"); i += 2; continue
            if nxt == "t":
                out.append("\t"); i += 2; continue
            if nxt == "\\":
                out.append("\\"); i += 2; continue
        out.append(s[i]); i += 1
    return "".join(out)


def read_tsv(name: str) -> list[dict]:
    p = OUT / name
    if not p.exists():
        return []
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


HDR_FILL = PatternFill("solid", fgColor="1F3864")
HDR_FONT = Font(bold=True, color="FFFFFF", size=10)


def add_sheet(wb: Workbook, title: str, rows: list[dict], cols: list[str],
              wrap_cols: set[str] | None = None, max_width: int = 60) -> None:
    ws = wb.create_sheet(title[:31])
    wrap_cols = wrap_cols or set()
    ws.append(cols)
    for c in range(1, len(cols) + 1):
        cell = ws.cell(row=1, column=c)
        cell.fill = HDR_FILL
        cell.font = HDR_FONT
        cell.alignment = Alignment(vertical="center", horizontal="center",
                                   wrap_text=True)
    for r in rows:
        ws.append([clean(r.get(c, "")) for c in cols])
    # column widths
    for i, c in enumerate(cols, start=1):
        longest = max([len(str(c))] +
                      [len(clean(r.get(c, ""))) for r in rows[:400]] or [0])
        width = min(max_width, max(10, longest + 2))
        ws.column_dimensions[get_column_letter(i)].width = width
        if c in wrap_cols:
            for row in range(2, ws.max_row + 1):
                ws.cell(row=row, column=i).alignment = Alignment(
                    wrap_text=True, vertical="top")
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions


def main() -> None:
    wb = Workbook()
    wb.remove(wb.active)

    summary = json.loads((OUT / "P1_P450RDB_LANE_EXECUTION_SUMMARY.json").read_text())
    audit = json.loads((OUT / "P1_P450RDB_LANE_EXECUTION_AUDIT.json").read_text())
    l1sum = json.loads((OUT / "L1_REMEDIATION_SUMMARY.json").read_text())
    l2sum = json.loads((OUT / "L2_IDENTITY_ADMISSION_SUMMARY.json").read_text())
    l3sum = json.loads((OUT / "L3_G6_AUDIT_SUMMARY.json").read_text())
    l45sum = json.loads((OUT / "L4_L9_FREEZE_SUMMARY.json").read_text())

    # ---------------- dashboard ----------------
    ws = wb.create_sheet("00_Dashboard")

    def section(title: str) -> int:
        ws.append([title])
        c = ws.cell(row=ws.max_row, column=1)
        c.font = Font(bold=True, size=11, color="1F3864")
        return ws.max_row

    def kv(k: str, v) -> None:
        ws.append([k, v])

    section("PCYPCatDB P1 / P450RDB lane execution")
    kv("generated_utc", summary["generated_utc"])
    kv("dispatch rows", summary["dispatch_rows"])
    kv("consolidated ledger rows", summary["ledger_rows"])
    ws.append([])

    section("L1  original-quote remediation (574 records)")
    kv("records", l1sum["queue_rows"])
    kv("text closed, exact raw substring", summary["L1"]["text_closed_exact_substring"])
    kv("text closed, OCR sourced", summary["L1"]["text_closed_ocr_sourced"])
    kv("text closed, total", summary["L1"]["text_closed_total"])
    kv("gap records remaining", summary["L1"]["gap_records"])
    kv("independently replay verified", summary["L1"]["independently_replay_verified"])
    kv("replay failures", summary["L1"]["replay_failed"])
    kv("OCR-sourced records (corrupt text layer)", summary["L1"]["text_closed_ocr_sourced"])
    kv("scientific verdict drift", summary["L1"]["scientific_verdict_drift"])
    ws.append([])

    section("L2  identity and catalogue scope (33 records)")
    kv("records", l2sum["records"])
    for k, v in l2sum["scope_counts"].items():
        kv(f"  scope: {k}", v)
    kv("creates a positive Event", l2sum["creates_positive_event"])
    ws.append([])

    section("L3  G6 audit of the P450RDB direct candidates (42 records)")
    kv("candidates", l3sum["candidates"])
    kv("quotes verified in the local PDF", summary["L3"]["quotes_verified_in_pdf"])
    kv("all six G6 criteria pass", summary["L3"]["g6_all_six_pass"])
    kv("still PENDING_G6", l3sum["g6_outcome_counts"].get("PENDING_G6", 0))
    for k, v in summary["L3"]["g6_criterion_fail_counts"].items():
        kv(f"  fails on {k}", v)
    ws.append([])

    section("L4 / L9  non-positive freeze")
    kv("L4 frozen P1 misattributed / negative", l45sum["l4_records"])
    kv("L9 P450RDB conflict hold", l45sum["l9_records"])
    kv("total forward claims revoked", l45sum["total_frozen"])
    for k, v in l45sum["l4_freeze_class_counts"].items():
        kv(f"  L4 class: {k}", v)
    ws.append([])

    section("Guards")
    kv("SQLite written", summary["writes_performed"]["sqlite_written"])
    kv("Gold written", summary["writes_performed"]["gold_written"])
    kv("G6 written", summary["writes_performed"]["g6_written"])
    kv("training set written", summary["writes_performed"]["training_set_written"])
    kv("human_verdict filled", summary["writes_performed"]["human_verdict_filled"])
    kv("new positive events created", summary["writes_performed"]["new_positive_events_created"])
    kv("SQLite integrity", summary["database_integrity"]["integrity_check"])
    kv("foreign key violations", summary["database_integrity"]["foreign_key_violations"])
    kv("SQLite sha256", summary["database_integrity"]["sqlite_sha256"])
    ws.append([])

    section("Independent audit")
    kv("checks passed", f"{audit['checks_passed']}/{audit['checks_total']}")
    kv("all passed", audit["all_passed"])

    ws.column_dimensions["A"].width = 46
    ws.column_dimensions["B"].width = 66

    # ---------------- lane sheets ----------------
    l1 = read_tsv("L1_REMEDIATION_RESULTS.tsv")
    for r in l1:
        r["recovered_excerpt"] = unescape(r.get("recovered_excerpt", ""))
    add_sheet(wb, "01_L1_remediation", l1,
              ["event_id", "pmid", "enzyme", "substrate", "product",
               "scientific_verdict", "status", "recovered", "strategy",
               "replay_page", "replay_verified", "excerpt_sha256",
               "recovered_excerpt", "remediation_action",
               "external_support_status", "gap", "note"],
              wrap_cols={"recovered_excerpt", "note", "gap"})

    add_sheet(wb, "02_L2_identity_scope", read_tsv("L2_IDENTITY_ADMISSION_RESULTS.tsv"),
              ["event_id", "pmid", "enzyme", "substrate", "product",
               "scientific_verdict", "source_species", "source_kingdom",
               "is_plant_cyp", "non_p450_class", "non_p450_evidence",
               "catalogue_scope", "pdf_identity_mismatch", "enzyme_in_library",
               "external_support_status", "source_excerpt_status",
               "excerpt_recovered_in_L1", "excerpt_page", "admission_decision",
               "creates_positive_event", "reason", "next_action"],
              wrap_cols={"reason", "next_action", "non_p450_evidence",
                         "pdf_identity_mismatch"})

    l3 = read_tsv("L3_G6_AUDIT_RESULTS.tsv")
    for r in l3:
        r["original_quote"] = unescape(r.get("original_quote", ""))
    add_sheet(wb, "03_L3_G6_audit", l3,
              ["source_row_id", "event_id", "scientific_verdict", "document_key",
               "pdf_path", "pdf_page", "quote_located_in_pdf", "original_quote",
               "G1_enzyme_member", "G1_evidence", "G2_source_species", "G2_evidence",
               "G3_construct", "G3_evidence", "G4_co_assay_ESP", "G4_evidence",
               "G5_product_identity", "G5_evidence", "G6_direction_controls",
               "G6_evidence", "g6_checks_passed", "g6_checks_total",
               "g6_outcome", "verdict_core_eligible", "note"],
              wrap_cols={"original_quote", "note"})

    add_sheet(wb, "04_L4_nonpositive_freeze", read_tsv("L4_NON_POSITIVE_FREEZE.tsv"),
              ["record_id", "freeze_class", "scientific_verdict", "pmid", "enzyme",
               "substrate", "product", "existing_event_species", "freeze_evidence",
               "stored_basis", "stored_limitation", "original_quote",
               "forward_claim", "allowed_usage", "prohibited_usage"],
              wrap_cols={"freeze_evidence", "stored_basis", "stored_limitation",
                         "original_quote", "allowed_usage", "prohibited_usage"})

    add_sheet(wb, "05_L9_p450rdb_conflict", read_tsv("L9_P450RDB_CONFLICT_HOLD.tsv"),
              ["record_id", "freeze_class", "scientific_verdict", "event_id",
               "freeze_evidence", "stored_basis", "stored_limitation",
               "original_quote", "forward_claim", "allowed_usage", "prohibited_usage"],
              wrap_cols={"freeze_evidence", "stored_basis", "stored_limitation",
                         "original_quote"})

    ledger = read_tsv("P1_P450RDB_CONSOLIDATED_LEDGER.tsv")
    add_sheet(wb, "06_consolidated_ledger", ledger,
              ["lane", "lane_name", "record_id", "pmid", "enzyme", "substrate",
               "product", "scientific_verdict", "current_status", "text_closed",
               "excerpt_page", "excerpt_sha256", "g6_passed", "g6_checks",
               "freeze_class", "scope", "admission_decision", "forward_claim"])

    ocr = read_tsv("L1_REMEDIATION_OCR_RESULTS.tsv")
    for r in ocr:
        r["ocr_excerpt"] = unescape(r.get("ocr_excerpt", ""))
    add_sheet(wb, "07_L1_OCR_sourced", ocr,
              ["event_id", "pmid", "enzyme", "substrate", "product",
               "scientific_verdict", "ocr_page", "ocr_excerpt_sha256",
               "ocr_line_count", "source", "note", "ocr_excerpt"],
              wrap_cols={"ocr_excerpt", "note"})

    xlsx = OUT / "P1_P450RDB_LANE_EXECUTION.xlsx"
    wb.save(xlsx)
    print("wrote", xlsx)
    print("sheets:", wb.sheetnames)


if __name__ == "__main__":
    main()
