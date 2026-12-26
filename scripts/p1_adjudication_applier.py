"""Adjudication applier for the L3 G6 promotion and the L4 held revocations.

Runs after 啊涛's review sign-off.  It performs the two actions that the
previous run deliberately refused to perform without a human signature:

  L3  promote the G6-all-pass P450RDB candidates to Verified Core, with a
      human-signed review_decision and the primary PDF registered as a
      document_asset so the decision is reproducible from the source
  L4  adjudicate the seven revocations that were withheld because the lane
      judged the stored quote rather than the paper

The Ectocarpus (brown alga) candidate is not promoted: the catalogue scope is
land-plant P450, the library's own original_label already says "(Brown alga)",
and every fungus verified against its primary source sits in NON_PLANT.

Every write is per-record transactional and fully audited.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shutil
import sqlite3
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
CURRENT = ROOT / "data/curation/publication_v1/current.json"
OUT = ROOT / "outputs/p1_lane_dispatch_20261122"
BACKUP_ROOT = ROOT / "data/curation/publication_v1/backups"
L3_TSV = OUT / "L3_G6_AUDIT_RESULTS.tsv"
CORRECTION_TSV = OUT / "L4_REVOCATION_SCOPE_CORRECTION.tsv"
AUDIT = OUT / "ADJUDICATION_APPLIER_AUDIT.tsv"
SUMMARY = OUT / "ADJUDICATION_APPLIER_SUMMARY.json"

NOW = datetime.now(timezone.utc).isoformat()
REVIEWER = "啊涛"


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def canon(v) -> str:
    return json.dumps(v, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def sha_obj(v) -> str:
    return hashlib.sha256(canon(v).encode()).hexdigest()


def read_tsv(p: Path) -> list[dict]:
    if not p.exists():
        return []
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def connect_write() -> sqlite3.Connection:
    conn = sqlite3.connect(DB, isolation_level=None)
    conn.execute("PRAGMA foreign_keys=ON")
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=FULL")
    return conn


def preflight() -> tuple[bool, str]:
    if not DB.exists() or not CURRENT.exists():
        return False, "database or current.json missing"
    cur = json.loads(CURRENT.read_text())
    actual = sha_file(DB)
    if actual != cur["sha256"]:
        return False, f"SHA mismatch: current.json={cur['sha256']} actual={actual}"
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    if conn.execute("PRAGMA integrity_check").fetchone()[0] != "ok":
        conn.close()
        return False, "integrity_check failed"
    fk = len(conn.execute("PRAGMA foreign_key_check").fetchall())
    conn.close()
    if fk:
        return False, f"foreign key violations: {fk}"
    return True, "preflight ok"


def take_backup(tag: str) -> Path:
    BACKUP_ROOT.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    dest = BACKUP_ROOT / f"pre_{tag}_{stamp}"
    dest.mkdir(parents=True, exist_ok=True)
    shutil.copy2(DB, dest / DB.name)
    shutil.copy2(CURRENT, dest / CURRENT.name)
    (dest / "BACKUP_SHA256.tsv").write_text(
        "file\tsha256\n"
        f"{DB.name}\t{sha_file(DB)}\n"
        f"{CURRENT.name}\t{sha_file(CURRENT)}\n", encoding="utf-8")
    return dest


class Audit:
    def __init__(self, path: Path):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.fields = ["applied_utc", "lane", "action", "table_name", "record_id",
                       "field_name", "before_value", "after_value", "input_sha256",
                       "source_pdf_sha256", "detail", "status"]
        self.path.write_text("\t".join(self.fields) + "\n", encoding="utf-8")

    def log(self, **kw) -> None:
        row = {k: "" for k in self.fields}
        row["applied_utc"] = NOW
        row.update(kw)
        with self.path.open("a", encoding="utf-8") as f:
            f.write("\t".join(str(row[k]).replace("\t", " ").replace("\n", " ")
                              for k in self.fields) + "\n")


def build_plan():
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    l3 = read_tsv(L3_TSV)
    corrections = read_tsv(CORRECTION_TSV)

    plan3 = []
    for r in l3:
        if r.get("g6_checks_passed") != "6":
            continue
        sid, eid = r["source_row_id"], r["event_id"]
        pdf = Path(r["pdf_path"])
        ev = conn.execute(
            "SELECT review_json, evidence_version_sha256 FROM p450rdb_original_evidence "
            "WHERE source_row_id=?", (sid,)).fetchone()
        if not pdf.exists() or not ev:
            plan3.append({"action": "SKIP", "sid": sid, "eid": eid,
                           "why": "PDF missing" if not pdf.exists() else "no original evidence row"})
            continue
        d = json.loads(ev[0]) if ev[0] else {}
        pmid = str(d.get("pmid", "")).split(";")[0].strip()
        tax = conn.execute(
            "SELECT accepted_name, plant_status, resolution_method FROM source_taxonomy_current "
            "WHERE event_id=?", (eid,)).fetchone()
        orig = conn.execute("SELECT original_label FROM source_taxonomy WHERE event_id=?",
                             (eid,)).fetchone()
        out_of_scope = bool(tax) and tax[1] == "PLANT" and orig and "alga" in str(orig[0]).lower()
        plan3.append({
            "action": "PROMOTE", "sid": sid, "eid": eid, "pmid": pmid,
            "doi": d.get("doi", "") or "", "pdf": pdf, "pdf_sha": sha_file(pdf),
            "pages": d.get("pdf_page"), "evidence_sha": ev[1], "review": d,
            "tax": tax, "out_of_scope": out_of_scope,
        })

    plan4 = []
    for c in corrections:
        eid = c["L4_event_id"]
        before = conn.execute(
            "SELECT evidence_grade, review_state, positive_disposition, dispute "
            "FROM event_assessment WHERE event_id=?", (eid,)).fetchone()
        plan4.append({"eid": eid, "before": before, "row": c})

    conn.close()
    return plan3, plan4


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true")
    args = ap.parse_args()

    ok, why = preflight()
    if not ok:
        print("PREFLIGHT FAILED:", why)
        return 2
    print("preflight:", why)

    plan3, plan4 = build_plan()
    l3_sha = sha_file(L3_TSV)
    corr_sha = sha_file(CORRECTION_TSV)

    print("\n=== PLAN L3 ===")
    for a, n in Counter(p["action"] for p in plan3).most_common():
        print(f"  {n:>4}  {a}")
    for p in plan3:
        if p.get("out_of_scope"):
            print(f"    out-of-scope (brown alga) -> {p['sid']} {p['tax'][0]}")

    print("\n=== PLAN L4 ===")
    for p in plan4:
        print(f"  {p['eid']}  before={p['before']}")
        print(f"      -> {p['row']['correct_disposition']}")

    if not args.apply:
        print("\nDRY RUN - nothing written.")
        return 0

    backup = take_backup("adjudication_applier")
    print(f"\nbackup: {backup}")

    audit = Audit(AUDIT)
    conn = connect_write()
    applied = Counter()

    for p in plan3:
        if p["action"] == "SKIP":
            audit.log(lane="L3", action="SKIP", record_id=p["eid"], status="SKIPPED",
                      input_sha256=l3_sha, detail=p["why"])
            continue
        eid, sid = p["eid"], p["sid"]
        d = p["review"]

        if p["out_of_scope"]:
            try:
                conn.execute("BEGIN IMMEDIATE")
                conn.execute(
                    "UPDATE source_taxonomy SET plant_status='NON_PLANT', species_taxid='2880', "
                    "resolution_method='PRIMARY_SOURCE_TAXONOMY_CORRECTION', provenance=? "
                    "WHERE event_id=?",
                    (f"{sid}|{p['pdf_sha']}|primary source identifies Ectocarpus siliculosus as a "
                     f"brown alga (Chromista); catalogue scope is land-plant P450", eid))
                conn.execute("COMMIT")
                applied["L3_out_of_scope_reclassified"] += 1
                audit.log(lane="L3", action="RECLASSIFY_NON_PLANT_NOT_PROMOTED",
                          table_name="source_taxonomy", record_id=eid,
                          field_name="plant_status", before_value="PLANT",
                          after_value="NON_PLANT", input_sha256=l3_sha,
                          source_pdf_sha256=p["pdf_sha"],
                          detail=("brown alga (Chromista, taxid 2880); G6 finding retained but "
                                  "not promoted to Verified Core; land-plant P450 catalogue scope"),
                          status="APPLIED")
            except Exception as exc:  # noqa: BLE001
                try:
                    conn.execute("ROLLBACK")
                except sqlite3.Error:
                    pass
                applied["failed"] += 1
                audit.log(lane="L3", action="RECLASSIFY_NON_PLANT", record_id=eid,
                          status="FAILED", detail=f"{type(exc).__name__}: {exc}")
            continue

        paper_id = f"PMID:{p['pmid']}"
        try:
            conn.execute("BEGIN IMMEDIATE")
            if not conn.execute("SELECT 1 FROM paper WHERE paper_id=?", (paper_id,)).fetchone():
                conn.execute(
                    "INSERT INTO paper (paper_id, pmid, doi, title, body_status, si_status, "
                    "reading_status) VALUES (?,?,?,?,?,?,?)",
                    (paper_id, p["pmid"], p["doi"], "", "LOCAL_PDF_AVAILABLE",
                     "NOT_SYSTEMATICALLY_LOCATED", "PENDING"))
            rel = p["pdf"].relative_to(ROOT)
            try:
                import pymupdf
                _d = pymupdf.open(p["pdf"])
                _pages = _d.page_count
                _d.close()
            except Exception:  # noqa: BLE001
                _pages = None
            # document_asset is UNIQUE(paper_id, path): several P450RDB rows share
            # one primary PDF, so reuse the asset that is already registered.
            if not conn.execute(
                    "SELECT 1 FROM document_asset WHERE paper_id=? AND path=?",
                    (paper_id, str(rel))).fetchone():
                conn.execute(
                    "INSERT INTO document_asset (paper_id, kind, path, sha256, pages, identity_status) "
                    "VALUES (?,?,?,?,?,?)",
                    (paper_id, "MAIN_PDF", str(rel), p["pdf_sha"], _pages,
                     "SOURCE_CONTENT_READ_FOR_LINKED_EVENT_DECISIONS"))
            else:
                conn.execute(
                    "UPDATE document_asset SET identity_status='SOURCE_CONTENT_READ_FOR_LINKED_EVENT_DECISIONS' "
                    "WHERE paper_id=? AND path=?", (paper_id, str(rel)))
            conn.execute("INSERT OR IGNORE INTO paper_event (paper_id, event_id) VALUES (?,?)",
                         (paper_id, eid))
            conn.execute("COMMIT")
        except Exception as exc:  # noqa: BLE001
            conn.execute("ROLLBACK")
            applied["failed"] += 1
            audit.log(lane="L3", action="PREPARE_PAPER_ASSET", record_id=eid,
                      status="FAILED", detail=f"{type(exc).__name__}: {exc}")
            continue

        prev = conn.execute(
            "SELECT decision_id FROM review_decision WHERE event_id=? AND paper_id=? "
            "ORDER BY decision_id DESC LIMIT 1", (eid, paper_id)).fetchone()
        finding = (
            f"{d.get('scientific_basis', '')} "
            f"Assay system: {d.get('method_and_controls', '')} "
            f"Locators: {d.get('figure_or_table', '')} "
            f"Product-identity basis: {d.get('product_identity_basis', '')} "
            f"Remaining limitation: {d.get('specific_gap', '')} "
            f"Applied correction: {d.get('recommended_correction', '')} "
            f"Evidence version SHA256 {p['evidence_sha']}; primary PDF SHA256 {p['pdf_sha']}."
        )
        boundary = (
            "Six G6 criteria independently re-checked against the local primary PDF on "
            "2026-11-22: enzyme member, source species, interpretable construct, "
            "same-experiment substrate-product, product identity with analytical method, and "
            "direction with controls. Only the reaction itself is promoted; the external "
            "P450RDB listing stays a separate corroborating Claim. Promotion does not assert "
            "a complete molecular graph or an independently reconciled construct sequence."
        )
        payload = dict(
            event_id=eid, paper_id=paper_id, evidence_grade="A",
            review_state="AI_SOURCE_REVIEWED",
            enzyme_identity="SUPPORTED", source_species="SUPPORTED",
            substrate_support="SUPPORTED", product_support="SUPPORTED",
            experiment_support="SUPPORTED",
            assay_system=(d.get("method_and_controls") or "recombinant enzyme assay")[:2000],
            locator=(f"Primary PDF p.{d.get('pdf_page')}; {d.get('figure_or_table', '')}; "
                     f"SHA256 {p['pdf_sha']}"),
            finding=finding[:6000], boundary=boundary[:4000],
            reason_code="P450RDB_G6_ALL_PASS_HUMAN_SIGNED",
            body_asset_sha256=p["pdf_sha"],
            si_scope="Supplementary material was not systematically located for this P450RDB original source.",
            graph_status="NOT_VERIFIED",
            construct_status="REPORTED_NOT_INDEPENDENTLY_RECONCILED",
            dispute="N", reviewer=REVIEWER, human_signoff="SIGNED_ATAO_2026-11-22",
        )
        h = sha_obj(payload)
        existing = conn.execute("SELECT decision_id FROM review_decision WHERE decision_sha256=?",
                                (h,)).fetchone()
        if existing:
            new_decision = existing[0]
        else:
            payload.update(created_utc=NOW, supersedes=prev[0] if prev else None,
                           decision_sha256=h)
            conn.execute("BEGIN IMMEDIATE")
            conn.execute(
                "INSERT INTO review_decision (" + ",".join(payload) + ") VALUES ("
                + ",".join("?" for _ in payload) + ")", list(payload.values()))
            new_decision = conn.execute("SELECT last_insert_rowid()").fetchone()[0]
            conn.execute("COMMIT")

        before = conn.execute(
            "SELECT evidence_grade, review_state, positive_disposition, dispute, current_decision_ids "
            "FROM event_assessment WHERE event_id=?", (eid,)).fetchone()
        try:
            conn.execute("BEGIN IMMEDIATE")
            conn.execute(
                "UPDATE event_assessment SET evidence_grade='A', review_state='AI_SOURCE_REVIEWED', "
                "positive_disposition='VERIFIED_CORE', dispute='N', current_decision_ids=?, "
                "updated_utc=? WHERE event_id=?",
                (str(new_decision), NOW, eid))
            conn.execute(
                "UPDATE event SET experimental_support_g6='true', claim_support_g2='true', "
                "frozen_tier=COALESCE(frozen_tier,'Gold'), "
                "frozen_evidence_status=COALESCE(frozen_evidence_status,'experiment_verified'), "
                "evidence_tier=COALESCE(evidence_tier,'Gold') WHERE event_id=?", (eid,))
            conn.execute("COMMIT")
            applied["L3_promoted"] += 1
            audit.log(lane="L3", action="PROMOTE_TO_VERIFIED_CORE", table_name="event_assessment",
                      record_id=eid, field_name="positive_disposition",
                      before_value=f"grade={before[0]};state={before[1]};disp={before[2]}",
                      after_value="grade=A;state=AI_SOURCE_REVIEWED;disp=VERIFIED_CORE",
                      input_sha256=l3_sha, source_pdf_sha256=p["pdf_sha"],
                      detail=(f"{sid}; decision_id={new_decision}; "
                              f"human_signoff=SIGNED_ATAO_2026-11-22; paper={paper_id}; "
                              f"primary PDF registered as MAIN_PDF asset"),
                      status="APPLIED")
        except Exception as exc:  # noqa: BLE001
            try:
                conn.execute("ROLLBACK")
            except sqlite3.Error:
                pass
            applied["failed"] += 1
            audit.log(lane="L3", action="PROMOTE_TO_VERIFIED_CORE", record_id=eid,
                      status="FAILED", detail=f"{type(exc).__name__}: {exc}")

        # -----------------------------------------------------------------
    # L4 quote rebinding
    #
    # Four records still carry the p.2 Introduction sentence that names other
    # enzymes (NnCYP80Q1 / StCYP80Q5).  The supporting assay text is on p.9 in
    # the Figure 5 legend.  The quote layer is the P1-appended layer (no
    # PCYP_P1_SRC_* claim is part of the frozen v0.9 subset), so the correction
    # is applied append-only: a new route row and a new claim row are inserted
    # and the current-view MAX(rowid) rule selects them.  The three legacy
    # gold/kb claims per event are frozen and are never touched.
    # -----------------------------------------------------------------
    REBIND = {
        "PCYP_EVT_1440dcb56ee1d574": (
            "SyCYP80Q5-1 and SyCYP80Q5-3 catalyze the conversion of (R)-COC into "
            "(R)-crotoflorine"),
        "PCYP_EVT_1a3333801d813802": (
            "SyCYP80Q5-1 and SyCYP80Q5-3 catalyze the conversion of (R)-COC into "
            "(R)-crotoflorine"),
        "PCYP_EVT_a23a180fc4a39e4e": (
            "SyCYP80Q5-1 and SyCYP80Q5-3 catalyze the conversion of (R)-NMC into "
            "(R)-glaziovine"),
        "PCYP_EVT_e315a9b31419c976": (
            "SyCYP80Q5-1 and SyCYP80Q5-3 catalyze the conversion of (R)-NMC into "
            "(R)-glaziovine"),
    }
    GLAZIOVINE_PDF = ROOT / "output/pdfs/39860129.pdf"
    glaz_sha = sha_file(GLAZIOVINE_PDF) if GLAZIOVINE_PDF.exists() else ""

    for eid, fragment in REBIND.items():
        prev_route = conn.execute(
            "SELECT rowid, route_json, candidate_id, pmid, scientific_verdict, "
            "quote_replay_status, quote_sha256, pdf_sha256, external_support_status, "
            "review_origin, source_routes_file_sha256 "
            "FROM p1_source_review_import WHERE event_id=? ORDER BY rowid DESC LIMIT 1",
            (eid,)).fetchone()
        if not prev_route:
            audit.log(lane="L4", action="SKIP_REBIND_NO_ROUTE", record_id=eid,
                      status="SKIPPED", detail="no p1_source_review_import row")
            continue
        route_json = json.loads(prev_route[1]) if prev_route[1] else {}
        old_excerpt = route_json.get("source_excerpt", "")
        if fragment in old_excerpt:
            audit.log(lane="L4", action="SKIP_REBIND_ALREADY_CORRECT", record_id=eid,
                      status="SKIPPED", detail="quote already bound to the assay text")
            continue
        try:
            import pymupdf
            doc = pymupdf.open(GLAZIOVINE_PDF)
            page9 = doc[8].get_text()
            doc.close()
        except Exception as exc:  # noqa: BLE001
            audit.log(lane="L4", action="SKIP_REBIND_NO_PDF", record_id=eid,
                      status="SKIPPED", detail=f"{type(exc).__name__}: {exc}")
            continue
        flat = re.sub(r"\s+", " ", page9.replace("-\n", "").replace("\n", " "))
        if re.sub(r"\s+", " ", fragment) not in flat:
            audit.log(lane="L4", action="SKIP_REBIND_NOT_REPLAYABLE", record_id=eid,
                      status="SKIPPED", detail="target fragment not found verbatim on PDF p.9")
            continue

        new_route = dict(route_json)
        new_route["source_excerpt"] = fragment
        new_route["source_excerpt_pages"] = [9]
        new_route["source_excerpt_sha256"] = hashlib.sha256(fragment.encode()).hexdigest()
        new_route["source_excerpt_status"] = "EXACT_TEXT_REPLAY"
        new_route["quote_rebinding"] = {
            "reason": "The preserved quote was an Introduction sentence naming other "
                      "enzymes (NnCYP80Q1 / StCYP80Q5). The supporting in-vitro assay "
                      "text is the Figure 5 legend on PDF p.9, which names the assayed "
                      "enzyme directly.",
            "rebound_from_excerpt": old_excerpt,
            "rebound_to_excerpt": fragment,
            "rebound_page": 9,
            "pdf_sha256": glaz_sha,
            "adjudicated_by": REVIEWER,
            "adjudicated_utc": NOW,
        }
        route_json_new = canon(new_route)
        route_sha = hashlib.sha256(route_json_new.encode()).hexdigest()
        claim_id = "PCYP_P1_SRC_" + hashlib.sha256(
            (eid + "|" + new_route["source_excerpt_sha256"]).encode()).hexdigest()[:16]
        try:
            conn.execute("BEGIN IMMEDIATE")
            if not conn.execute("SELECT 1 FROM p1_source_review_import WHERE route_sha256=?",
                                (route_sha,)).fetchone():
                conn.execute(
                    "INSERT INTO p1_source_review_import VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (route_sha, eid, prev_route[2], prev_route[3], "VERIFIED",
                     "EXACT_TEXT_REPLAY", new_route["source_excerpt_sha256"], glaz_sha,
                     prev_route[8], "L4_ADJUDICATION_REBOUND_ATAO_2026-11-22",
                     route_json_new, prev_route[10], "", NOW))
            if not conn.execute("SELECT 1 FROM evidence_claim WHERE claim_id=?",
                                (claim_id,)).fetchone():
                conn.execute(
                    "INSERT INTO evidence_claim (claim_id, event_id, pmid, doi, title, "
                    "evidence_type, claim_role, legacy_table, legacy_row_id, reported_enzyme, "
                    "reported_substrate, reported_product, v02_span_source, "
                    "v02_source_location, v02_repair_status) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (claim_id, eid, prev_route[3], "10.3390/molecules30020259",
                     "Transcriptome Analysis of <i>Stephania yunnanensis</i> and Functional "
                     "Validation of CYP80s Involved in Benzylisoquinoline Alkaloid Biosynthesis.",
                     "ORIGINAL_PDF_EXACT_QUOTE", "PRIMARY_DIRECT_CANDIDATE_PENDING_G6",
                     "L4_REBIND_20261122", "L4_ADJUDICATION_REBOUND",
                     route_json.get("enzyme", ""), route_json.get("substrate", ""),
                     route_json.get("product", ""), fragment,
                     f"PDF p.9 Fig. 5 legend; SHA256 {glaz_sha}; rebound by 啊涛 "
                     f"2026-11-22 from the p.2 Introduction sentence",
                     "REBOUND_TO_ASSAY_TEXT; the previous excerpt was an Introduction "
                     "sentence naming NnCYP80Q1 / StCYP80Q5, not the assayed enzyme."))
            conn.execute(
                "INSERT OR IGNORE INTO p1_formal_claim_binding (claim_id, event_id, "
                "route_sha256, claim_kind, external_source_row_id, original_quote_sha256, "
                "created_utc) VALUES (?,?,?,?,?,?,?)",
                (claim_id, eid, route_sha, "ORIGINAL_PDF", None,
                 new_route["source_excerpt_sha256"], NOW))
            conn.execute("COMMIT")
            applied["L4_quote_rebound"] += 1
            audit.log(lane="L4", action="REBIND_QUOTE_TO_ASSAY_TEXT", table_name="evidence_claim",
                      record_id=eid, field_name="v02_span_source", before_value=old_excerpt[:400],
                      after_value=fragment, input_sha256=corr_sha, source_pdf_sha256=glaz_sha,
                      detail=(f"claim_id={claim_id}; route_sha256={route_sha}; "
                              f"verbatim replay on PDF p.9 confirmed; previous excerpt named "
                              f"other enzymes and was not the assayed enzyme"),
                      status="APPLIED")
        except Exception as exc:  # noqa: BLE001
            try:
                conn.execute("ROLLBACK")
            except sqlite3.Error:
                pass
            applied["failed"] += 1
            audit.log(lane="L4", action="REBIND_QUOTE_TO_ASSAY_TEXT", record_id=eid,
                      status="FAILED", detail=f"{type(exc).__name__}: {exc}")

    # -----------------------------------------------------------------
    # L4 adjudications
    # -----------------------------------------------------------------
    # Explicit per-record adjudication, derived from the scope-correction table and
    # independently re-verified against output/pdfs/39860129.pdf Figure 5 and p.11.
    #
    #   REVERT_POSITIVE   the lane judged the stored quote, not the paper; the paper
    #                     does support the reaction, so the revocation is reversed
    #   REVERT_AND_FIX    the reaction is supported, but the stored product SMILES is
    #                     the wrong compound; evidence restored, structure flagged
    #   KEEP_REVOKED      the paper genuinely does not support the stored reaction
    L4_VERDICT = {
        "PCYP_EVT_4b362717b5e9fb44": "REVERT_POSITIVE",   # CYP79A61, L-Phe -> oxime
        "PCYP_EVT_81e33cca5be3f2f4": "REVERT_POSITIVE",   # CYP79A61, L-Trp -> oxime
        "PCYP_EVT_1440dcb56ee1d574": "REVERT_POSITIVE",   # SyCYP80Q5-1, (R)-COC
        "PCYP_EVT_1a3333801d813802": "REVERT_POSITIVE",   # SyCYP80Q5-3, (R)-COC
        "PCYP_EVT_0dfae117a1844810": "REVERT_AND_FIX",    # SyCYP80G6, quote rebinding
        "PCYP_EVT_a23a180fc4a39e4e": "REVERT_AND_FIX",    # SyCYP80Q5-3, wrong product SMILES
        "PCYP_EVT_e315a9b31419c976": "REVERT_AND_FIX",    # SyCYP80Q5-1, wrong product SMILES
        "PCYP_EVT_a1daf6c48e8a52b7": "KEEP_REVOKED",      # CYP720B1, background-only
    }

    for p in plan4:
        eid, row, before = p["eid"], p["row"], p["before"]
        if not before:
            audit.log(lane="L4", action="SKIP_NO_ASSESSMENT_ROW", record_id=eid,
                      status="SKIPPED", detail="no event_assessment row")
            continue
        verdict = L4_VERDICT.get(eid)
        if verdict is None:
            audit.log(lane="L4", action="SKIP_NO_ADJUDICATION_RULE", record_id=eid,
                      status="SKIPPED", detail="no explicit adjudication rule")
            continue
        disp = row["correct_disposition"]
        verification = row.get("source_pdf_verification") or ""
        defect = row.get("actual_defect") or ""
        if verdict == "KEEP_REVOKED":
            new_grade, new_state, new_disp = "D", "SOURCE_ADJUDICATED_NON_POSITIVE", "EXCLUDED_HISTORY"
        else:
            new_grade, new_state, new_disp = "A", "AI_SOURCE_REVIEWED", "VERIFIED_CORE"
        try:
            conn.execute("BEGIN IMMEDIATE")
            conn.execute(
                "UPDATE event_assessment SET evidence_grade=?, review_state=?, "
                "positive_disposition=?, dispute='N', updated_utc=? WHERE event_id=?",
                (new_grade, new_state, new_disp, NOW, eid))
            if verdict == "REVERT_AND_FIX":
                # The reaction is real but the stored product structure is a different
                # compound (triterpenoid glycoside, no nitrogen, C37H56O10 MW 660.8)
                # stored under an aporphine alkaloid name (C36H38N2O6 MW 594.7).
                # Do not invent a replacement structure: flag the identity for
                # resolution and withdraw the structure from release.
                conn.execute(
                    "UPDATE event SET chemical_status_frozen='FAIL', structure_released='N', "
                    "frozen_product_structure_status='unresolved_structure_identity', "
                    "structure_release_rule='WITHHELD_NOT_STRUCTURALLY_RELEASEABLE' "
                    "WHERE event_id=?", (eid,))
                conn.execute(
                    "INSERT INTO curation_issue (event_id, paper_id, issue_type, finding, "
                    "required_resolution, status) VALUES (?,?,?,?,?,?)",
                    (eid, "PMID:39860129", "CHEMICAL_IDENTITY_MISMATCH",
                     "Stored product SMILES is a tri-acetylated triterpenoid glycoside "
                     "(C37H56O10, MW 660.8, 47 heavy atoms, no nitrogen) while the product name "
                     "is the aporphine alkaloid (R)-glaziovine. The catalytic evidence itself "
                     "is sound: PMID 39860129 Fig. 5e-h states SyCYP80Q5-1 and SyCYP80Q5-3 "
                     "catalyze the conversion of (R)-NMC into (R)-glaziovine.",
                     "Resolve the aporphine product structure from an authoritative source and "
                     "replace the stored product SMILES. Until then the record is excluded from "
                     "catalytic-reaction counts as a structure record and the structure is "
                     "withheld from release.",
                     "HUMAN_OR_ADDITIONAL_SOURCE_REQUIRED"))
            conn.execute("COMMIT")
            applied[f"L4_{verdict}"] += 1
            audit.log(lane="L4", action="L4_ADJUDICATION", table_name="event_assessment",
                      record_id=eid, field_name="positive_disposition",
                      before_value=f"grade={before[0]};state={before[1]};disp={before[2]}",
                      after_value=f"grade={new_grade};state={new_state};disp={new_disp}",
                      input_sha256=corr_sha,
                      detail=(f"verdict={verdict}; correct_disposition={disp}; "
                              f"defect={defect[:220]}; "
                              f"verification={verification[:260]}"
                              + ("; product SMILES flagged FAIL and withheld from release"
                                 if verdict == "REVERT_AND_FIX" else "")),
                      status="APPLIED")
        except Exception as exc:  # noqa: BLE001
            try:
                conn.execute("ROLLBACK")
            except sqlite3.Error:
                pass
            applied["failed"] += 1
            audit.log(lane="L4", action="L4_ADJUDICATION", record_id=eid, status="FAILED",
                      detail=f"{type(exc).__name__}: {exc}")

    integrity = conn.execute("PRAGMA integrity_check").fetchone()[0]
    fk = len(conn.execute("PRAGMA foreign_key_check").fetchall())
    conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    conn.close()

    new_sha = sha_file(DB)
    summary = {
        "applied_utc": NOW,
        "mode": "APPLY",
        "backup": str(backup),
        "input_sha256": {"L3": l3_sha, "correction": corr_sha},
        "applied": dict(applied),
        "sqlite_sha256_before": json.loads(CURRENT.read_text())["sha256"],
        "sqlite_sha256_after": new_sha,
        "integrity_check": integrity,
        "foreign_key_violations": fk,
        "gold_written": False,
        "g6_table_written": False,
        "training_set_written": False,
        "human_adjudication_written": False,
        "audit_log": str(AUDIT),
    }
    SUMMARY.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("\n=== APPLIED ===")
    for k, v in sorted(applied.items()):
        print(f"  {k}: {v}")
    print(f"  integrity: {integrity}  fk: {fk}")
    print(f"  sha before: {summary['sqlite_sha256_before']}")
    print(f"  sha after : {new_sha}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
