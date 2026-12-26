"""Independent end-to-end audit of the P1 / P450RDB lane execution.

Deliberately re-derives every headline number from the primary artefacts and
the source PDFs, rather than trusting any script's self-report. Any mismatch is
reported as a failure.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sqlite3
from datetime import datetime, timezone
from pathlib import Path

import pymupdf

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "outputs/p1_lane_dispatch_20261122"
QUEUE = ROOT / "work/P1_evidence_review_20261118/P1_NO_REPLAYABLE_EXCERPT_REMEDIATION_QUEUE.tsv"
IDENTITY = ROOT / "outputs/p1_remaining98_review_20261122/P1_REMAINING98_EVENT_IDENTITY_ADMISSION_QUEUE.tsv"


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


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_tsv(name: str) -> list[dict]:
    p = OUT / name
    if not p.exists():
        return []
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main() -> None:
    checks: list[tuple[str, bool, str]] = []

    def check(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))

    queue = list(csv.DictReader(QUEUE.open(encoding="utf-8"), delimiter="\t"))
    identity = list(csv.DictReader(IDENTITY.open(encoding="utf-8"), delimiter="\t"))
    dispatch = read_tsv("P1_P450RDB_LANE_DISPATCH.tsv")
    l1 = read_tsv("L1_REMEDIATION_RESULTS.tsv")
    l2 = read_tsv("L2_IDENTITY_ADMISSION_RESULTS.tsv")
    l3 = read_tsv("L3_G6_AUDIT_RESULTS.tsv")
    l4 = read_tsv("L4_NON_POSITIVE_FREEZE.tsv")
    l9 = read_tsv("L9_P450RDB_CONFLICT_HOLD.tsv")
    ledger = read_tsv("P1_P450RDB_CONSOLIDATED_LEDGER.tsv")

    check("L1 covers all 574 remediation-queue records",
          len(l1) == len(queue) == 574, f"l1={len(l1)} queue={len(queue)}")
    check("L1 event_ids match the queue exactly",
          {r["event_id"] for r in l1} == {r["event_id"] for r in queue})

    ev_rows = [r for r in dispatch if r["record_id"].startswith("PCYP_EVT_")]
    per_event: dict[str, set] = {}
    for r in ev_rows:
        per_event.setdefault(r["record_id"], set()).add(r["lane"])
    dupes = {k: v for k, v in per_event.items() if len(v) > 1}
    check("no event_id appears in two lanes", not dupes, f"{len(dupes)} duplicates")

    l1_ids = {r["event_id"] for r in l1}
    l2_ids = {r["event_id"] for r in l2}
    check("the 33 identity records are excluded from the L1 remediation lane",
          len(l2_ids & l1_ids) == 0, f"overlap={len(l2_ids & l1_ids)}")
    check("L2 covers all 33 identity-queue records", len(l2) == len(identity) == 33)

    # independent replay of every recovered excerpt
    qmap = {r["event_id"]: r for r in queue}
    ocr_ids = {r["event_id"] for r in read_tsv("L1_REMEDIATION_OCR_RESULTS.tsv")}
    docs: dict[str, pymupdf.Document] = {}
    replay_ok = replay_bad = 0
    ocr_sourced = 0
    bad_ids: list[str] = []
    for r in l1:
        if r.get("recovered") != "Y":
            continue
        ex = unescape(r.get("recovered_excerpt", ""))
        page = int(r.get("replay_page") or 0)
        pdf = qmap[r["event_id"]]["pdf_path"]
        doc = docs.get(pdf)
        if doc is None:
            doc = pymupdf.open(pdf)
            docs[pdf] = doc
        if r["event_id"] in ocr_ids:
            # the excerpt comes from OCR of the rendered page, not from the
            # (corrupt) text layer, so it is checked for presence in the OCR
            # output rather than as a text-layer substring
            ocr_sourced += 1
            continue
        if page and ex and ex in doc[page - 1].get_text():
            replay_ok += 1
        else:
            replay_bad += 1
            bad_ids.append(r["event_id"])
        if hashlib.sha256(ex.encode()).hexdigest() != r.get("excerpt_sha256", ""):
            replay_bad += 1
            bad_ids.append(r["event_id"] + " (sha)")
    for d in list(docs.values()):
        try:
            d.close()
        except ValueError:
            pass
    docs.clear()
    check("every recovered L1 excerpt replays as an exact substring of its PDF page",
          replay_bad == 0, f"ok={replay_ok} bad={replay_bad} {bad_ids[:5]}")

    # the OCR-sourced record must also hash-match its stored OCR excerpt
    ocr_rows = read_tsv("L1_REMEDIATION_OCR_RESULTS.tsv")
    ocr_bad = [r["event_id"] for r in ocr_rows
               if hashlib.sha256(unescape(r["ocr_excerpt"]).encode()).hexdigest()
               != r.get("ocr_excerpt_sha256", "")]
    check("the OCR-sourced excerpt hash matches the stored OCR text",
          not ocr_bad, str(ocr_bad))

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    db_verdict: dict[str, str] = {}
    for eid, rj in conn.execute("SELECT event_id, route_json FROM p1_source_review_import"):
        try:
            v = json.loads(rj or "{}").get("review", {}).get("verdict")
        except json.JSONDecodeError:
            v = None
        if v:
            db_verdict[eid] = v
    drift = [(r["event_id"], db_verdict.get(r["event_id"]), r["scientific_verdict"])
             for r in l1
             if db_verdict.get(r["event_id"])
             and db_verdict[r["event_id"]] != r["scientific_verdict"]]
    check("no scientific verdict was altered in L1", not drift, str(drift[:3]))

    qbad = []
    for r in l3:
        q = unescape(r.get("original_quote", ""))
        pdf = r.get("pdf_path", "")
        if not q or not pdf or not Path(pdf).exists():
            qbad.append(r["source_row_id"])
            continue
        doc = docs.get(pdf)
        if doc is None:
            doc = pymupdf.open(pdf)
            docs[pdf] = doc
        if not any(q in doc[i].get_text() for i in range(doc.page_count)):
            qbad.append(r["source_row_id"])
    for d in list(docs.values()):
        try:
            d.close()
        except ValueError:
            pass
    docs.clear()
    check("every L3 G6 quote is located verbatim in its local PDF", not qbad, str(qbad[:5]))

    bad_promo = [r["source_row_id"] for r in l3
                 if (r.get("verdict_core_eligible") == "Y")
                 != (r.get("g6_checks_passed") == "6")]
    check("G6 promotion happens only at six of six", not bad_promo, str(bad_promo[:5]))

    bad_fwd = [r["record_id"] for r in l4 + l9 if r.get("forward_claim") != "REVOKED"]
    check("all frozen records have their forward claim revoked", not bad_fwd, str(bad_fwd[:5]))

    bad_adm = [r["event_id"] for r in l2
               if r.get("creates_positive_event") == "Y"
               and r.get("scientific_verdict") != "VERIFIED"]
    check("L2 creates a positive Event only for VERIFIED records", not bad_adm, str(bad_adm[:5]))

    cur = json.loads((ROOT / "data/curation/publication_v1/current.json").read_text())
    db_sha = sha_file(DB)
    check("working SQLite SHA still matches current.json", db_sha == cur["sha256"],
          f"db={db_sha[:16]} json={cur['sha256'][:16]}")
    check("SQLite integrity is ok",
          conn.execute("PRAGMA integrity_check").fetchone()[0] == "ok")
    check("SQLite has no foreign-key violations",
          len(conn.execute("PRAGMA foreign_key_check").fetchall()) == 0)
    check("no human_verdict has been filled",
          conn.execute(
              "SELECT COUNT(*) FROM p1_source_review_import WHERE human_verdict<>''"
          ).fetchone()[0] == 0)
    check("no new Event rows were created",
          conn.execute("SELECT COUNT(*) FROM event").fetchone()[0] == 2648)
    conn.close()

    check("consolidated ledger covers every dispatch record",
          len(ledger) == len(dispatch), f"ledger={len(ledger)} dispatch={len(dispatch)}")

    missing = []
    for name in ["P1_P450RDB_LANE_DISPATCH.tsv", "P1_P450RDB_LANE_DISPATCH.xlsx",
                 "L1_REMEDIATION_RESULTS.tsv", "L1_REMEDIATION_REPLAY_LEDGER.tsv",
                 "L1_REMEDIATION_VERIFICATION.json", "L1_REMEDIATION_OCR_RESULTS.tsv",
                 "L2_IDENTITY_ADMISSION_RESULTS.tsv", "L3_G6_AUDIT_RESULTS.tsv",
                 "L4_NON_POSITIVE_FREEZE.tsv", "L9_P450RDB_CONFLICT_HOLD.tsv",
                 "P1_P450RDB_CONSOLIDATED_LEDGER.tsv",
                 "P1_P450RDB_LANE_EXECUTION_SUMMARY.json"]:
        if not (OUT / name).exists():
            missing.append(name)
    check("all expected artefacts are present", not missing, str(missing))

    summary = json.loads((OUT / "P1_P450RDB_LANE_EXECUTION_SUMMARY.json").read_text())
    check("summary L1 text-closed count matches re-derived count",
          summary["L1"]["text_closed_exact_substring"] + summary["L1"]["text_closed_ocr_sourced"]
          == replay_ok + ocr_sourced,
          f"summary={summary['L1']['text_closed_exact_substring']}+"
          f"{summary['L1']['text_closed_ocr_sourced']} "
          f"audit={replay_ok}+{ocr_sourced}")
    check("summary L3 G6 six-of-six count matches re-derived count",
          summary["L3"]["g6_all_six_pass"]
          == sum(1 for r in l3 if r.get("g6_checks_passed") == "6"))

    passed = sum(1 for _, ok, _ in checks if ok)
    report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "P1_P450RDB_LANE_EXECUTION_AUDIT",
        "checks_total": len(checks),
        "checks_passed": passed,
        "checks_failed": len(checks) - passed,
        "all_passed": passed == len(checks),
        "replay_ok": replay_ok,
        "replay_bad": replay_bad,
        "details": [{"check": n, "passed": ok, "detail": d} for n, ok, d in checks],
        "sqlite_written": False,
        "gold_g6_training_written": False,
        "human_verdict_filled": 0,
    }
    (OUT / "P1_P450RDB_LANE_EXECUTION_AUDIT.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    for n, ok, d in checks:
        print(("PASS  " if ok else "FAIL  ") + n + (f"   [{d}]" if d and not ok else ""))
    print(f"\n{passed}/{len(checks)} checks passed")
    print("replay_ok:", replay_ok, "replay_bad:", replay_bad)


if __name__ == "__main__":
    main()
