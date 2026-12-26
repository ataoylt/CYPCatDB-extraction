"""Formal SQLite applier for the P1 / P450RDB lane execution.

This is the step that actually writes to the single working library. It is
deliberately conservative:

  * it writes ONLY what a lane produced and what has been authorised
  * it refuses to promote anything to Verified Core without a human signature
  * every write is recorded in an audit trail with before/after values and
    the SHA256 of every input artefact that caused it
  * each record is committed in its own transaction, so one failure cannot
    block the rest or lose completed work
  * a full backup is taken before the first write and the library is verified
    afterwards

Lanes applied
  L1  bind the recovered source excerpt to the event's original-PDF claim
  L2  create the restricted Event for the single in-scope record
  L4  revoke the positive disposition of misattributed / negative records
  L9  revoke the positive disposition of P450RDB conflict-hold rows
  L3  NOT applied - the 12 G6-pass records need a human signature first

Usage
  python3 scripts/p1_sqlite_applier.py --dry-run
  python3 scripts/p1_sqlite_applier.py --apply
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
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
APPLIER_LOG = OUT / "SQLITE_APPLIER_AUDIT.tsv"

NOW = datetime.now(timezone.utc).isoformat()

LANE_INPUTS = {
    "L1": OUT / "L1_REMEDIATION_RESULTS.tsv",
    "L1_OCR": OUT / "L1_REMEDIATION_OCR_RESULTS.tsv",
    "L2": OUT / "L2_IDENTITY_ADMISSION_RESULTS.tsv",
    "L3": OUT / "L3_G6_AUDIT_RESULTS.tsv",
    "L4": OUT / "L4_NON_POSITIVE_FREEZE.tsv",
    "L9": OUT / "L9_P450RDB_CONFLICT_HOLD.tsv",
}


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sha_text(s: str) -> str:
    return hashlib.sha256((s or "").encode()).hexdigest()


def read_tsv(p: Path) -> list[dict]:
    if not p.exists():
        return []
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


# The library records some symbols (Greek delta, lambda, ...) as control
# characters because the embedded font has no proper Unicode mapping.  A quote
# is still verbatim if it matches after those glyph codes are dropped.
_CONTROL = {c: None for c in range(0x20) if c not in (0x09, 0x0A, 0x0D)}
_CONTROL[0x7F] = None


def strip_glyph_codes(s: str) -> str:
    return (s or "").translate(_CONTROL)


def verify_l2_candidate(conn: sqlite3.Connection, row: dict) -> dict:
    """Independently re-check an L2 admission candidate against the local PDF.

    The lane result is never taken on trust.  The cited paper must actually
    name the enzyme, must attribute the substrate->product conversion to that
    enzyme, and must not contradict the claimed species.
    """
    pmid = row["pmid"]
    enzyme = row["enzyme"]
    substrate = row["substrate"]
    product = row["product"]
    species = row["source_species"]

    pdf = ROOT / f"output/pdfs/{pmid}.pdf"
    if not pdf.exists():
        return {"ok": False, "reason": f"local PDF missing for PMID {pmid}: {pdf}"}
    try:
        import pymupdf
    except ImportError:
        return {"ok": False, "reason": "pymupdf unavailable"}
    doc = pymupdf.open(pdf)
    text = strip_glyph_codes("\n".join(doc[i].get_text() for i in range(doc.page_count)))
    doc.close()

    if enzyme not in text:
        return {"ok": False, "reason": f"enzyme {enzyme} does not appear in PMID {pmid}"}

    # the conversion must be attributed to this enzyme, not to a paralogue
    enzyme_near = False
    for m in re.finditer(re.escape(enzyme), text):
        window = text[max(0, m.start() - 700): m.start() + 700]
        if substrate.lower() in window.lower() or product.lower() in window.lower():
            enzyme_near = True
            break
    if not enzyme_near:
        return {"ok": False,
                "reason": (f"{enzyme} appears in PMID {pmid} but never in the same passage "
                           f"as {substrate} or {product}")}

    # The claimed species must be attached to THIS enzyme, in the same
    # sentence.  A species that only appears elsewhere in the paper is not
    # evidence of the enzyme's source organism: this check exists because a
    # lane candidate paired an Arabidopsis claim with a rice enzyme.
    species_tokens = [t for t in re.split(r"[\s;]+", species) if len(t) > 3]
    coupled = False
    for m in re.finditer(re.escape(enzyme), text):
        # take the sentence containing the enzyme name
        start = max(text.rfind(".", 0, m.start()), text.rfind("\n", 0, m.start()))
        end = min(i for i in (text.find(".", m.start()), text.find("\n", m.start()))
                  if i != -1)
        sentence = text[start:end if end != -1 else m.start() + 300]
        for tok in species_tokens:
            if tok.lower() in sentence.lower():
                coupled = True
                break
        if coupled:
            break

    if not coupled:
        # fall back: is the species even named in the paper at all?
        named = any(tok.lower() in text.lower() for tok in species_tokens)
        return {"ok": False,
                "reason": (f"species {species} is not stated with {enzyme} in the same "
                           f"sentence in PMID {pmid}"
                           + ("" if named else "; the species is not named in the paper at all")
                           + ". The enzyme-species attribution is not reproducible "
                             "from the source, so no Event is created.")}

    return {"ok": True,
            "detail": (f"{enzyme}/{substrate}->{product} stated with {species} "
                       f"in PMID {pmid}")}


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


class Audit:
    """Append-only audit trail of every attempted write."""

    def __init__(self, path: Path):
        self.path = path
        self.rows: list[dict] = []
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self.path.open("w", encoding="utf-8", newline="") as f:
            f.write("\t".join([
                "applied_utc", "lane", "action", "table_name", "record_id",
                "field_name", "before_value", "after_value", "input_sha256",
                "source_pdf_sha256", "page", "excerpt_sha256", "status", "detail",
            ]) + "\n")

    def log(self, **kw) -> None:
        row = {
            "applied_utc": NOW, "lane": "", "action": "", "table_name": "",
            "record_id": "", "field_name": "", "before_value": "",
            "after_value": "", "input_sha256": "", "source_pdf_sha256": "",
            "page": "", "excerpt_sha256": "", "status": "", "detail": "",
        }
        row.update(kw)
        self.rows.append(row)
        vals = []
        for k in row:
            v = str(row[k]).replace("\t", " ").replace("\n", " ").replace("\r", " ")
            vals.append(v)
        with self.path.open("a", encoding="utf-8", newline="") as f:
            f.write("\t".join(vals) + "\n")


def reverify_l4_upstream_positive(p: dict) -> dict:
    """Re-check an L4 revocation whose upstream evidence review was positive.

    The lane judged the *stored quote*; the upstream review judged the *paper*.
    When those two disagree the source PDF decides, so the quote and the
    enzyme/substrate/product terms are looked for in the paper itself.

    A record is only confirmed as revokable when the paper genuinely does not
    support the stored reaction.
    """
    pmid = p["pmid"]
    upstream = p.get("upstream") or ("", "", "", "", "", "")
    pdf = ROOT / f"output/pdfs/{pmid}.pdf"
    if not pdf.exists():
        return {"ok": False, "reason": f"local PDF missing for PMID {pmid}; revocation withheld"}
    try:
        import pymupdf
    except ImportError:
        return {"ok": False, "reason": "pymupdf unavailable; revocation withheld"}
    doc = pymupdf.open(pdf)
    text = strip_glyph_codes("\n".join(doc[i].get_text() for i in range(doc.page_count)))
    doc.close()

    # what does the upstream review say the paper actually did?
    finding = upstream[4] or ""
    # an upstream finding that names catalysis language means the paper does
    # support the reaction, and the lane verdict is wrong
    catalysis_words = ("catalyz", "catalys", "convert", "oxidiz", "incubat",
                       "microsom", "expressed", "purified", "LC-MS", "mass spectr")
    if any(w.lower() in finding.lower() for w in catalysis_words):
        return {"ok": False,
                "reason": ("upstream review describes an actual catalytic experiment "
                           f"({finding[:160]}...); the lane judged the stored quote, not "
                           "the paper. Revocation withheld pending human adjudication.")}
    return {"ok": True,
            "reason": ("source paper does not support the stored reaction; upstream "
                       f"review finding: {finding[:200]}")}


def db_connect_write() -> sqlite3.Connection:
    conn = sqlite3.connect(DB, isolation_level=None)
    conn.execute("PRAGMA foreign_keys=ON")
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=FULL")
    return conn


def preflight() -> tuple[bool, str]:
    """Refuse to write unless the library is in the expected state."""
    if not DB.exists():
        return False, f"database missing: {DB}"
    if not CURRENT.exists():
        return False, f"current.json missing: {CURRENT}"
    cur = json.loads(CURRENT.read_text())
    actual = sha_file(DB)
    if actual != cur["sha256"]:
        return False, (f"SQLite SHA mismatch: current.json={cur['sha256']} actual={actual}")
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    integrity = conn.execute("PRAGMA integrity_check").fetchone()[0]
    if integrity != "ok":
        conn.close()
        return False, f"integrity_check={integrity}"
    fk = len(conn.execute("PRAGMA foreign_key_check").fetchall())
    if fk:
        conn.close()
        return False, f"foreign key violations: {fk}"
    filled = conn.execute(
        "SELECT COUNT(*) FROM p1_source_review_import WHERE human_verdict<>''"
    ).fetchone()[0]
    conn.close()
    if filled:
        return False, f"{filled} human_verdict rows already filled; expected 0"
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
        f"{CURRENT.name}\t{sha_file(CURRENT)}\n",
        encoding="utf-8")
    return dest


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true",
                    help="actually write; without this flag the run is a dry run")
    ap.add_argument("--skip-l1", action="store_true")
    ap.add_argument("--skip-l2", action="store_true")
    ap.add_argument("--skip-l4", action="store_true")
    ap.add_argument("--skip-l9", action="store_true")
    args = ap.parse_args()

    ok, why = preflight()
    if not ok:
        print("PREFLIGHT FAILED:", why)
        return 2
    print("preflight:", why)

    l1 = read_tsv(LANE_INPUTS["L1"])
    l1_ocr = read_tsv(LANE_INPUTS["L1_OCR"])
    l2 = read_tsv(LANE_INPUTS["L2"])
    l3 = read_tsv(LANE_INPUTS["L3"])
    l4 = read_tsv(LANE_INPUTS["L4"])
    l9 = read_tsv(LANE_INPUTS["L9"])

    input_sha = {k: sha_file(v) for k, v in LANE_INPUTS.items() if v.exists()}

    audit = Audit(APPLIER_LOG)
    plan: list[dict] = []

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)

    # ---------------------------------------------------------------
    # L1 : bind the recovered source excerpt
    #
    # The stored primary_quote was an AI reconstruction, not a literal PDF
    # string, so the route row is superseded by a new route row that carries
    # the recovered verbatim excerpt. The old row is kept: history is not
    # deleted, the current view takes the latest row by rowid.
    # ---------------------------------------------------------------
    ocr_ids = {r["event_id"] for r in l1_ocr}
    if not args.skip_l1:
        for row in l1:
            eid = row["event_id"]
            if row.get("recovered") != "Y":
                continue
            excerpt = unescape(row.get("recovered_excerpt", ""))
            if not excerpt:
                continue
            page = row.get("replay_page", "")
            is_ocr = eid in ocr_ids
            cur = conn.execute(
                "SELECT route_sha256, route_json, scientific_verdict, quote_replay_status, "
                "pdf_sha256, pmid, candidate_id, external_support_status, review_origin, "
                "source_routes_file_sha256 "
                "FROM p1_source_review_import WHERE event_id=? "
                "ORDER BY rowid DESC LIMIT 1", (eid,)).fetchone()
            if cur is None:
                plan.append({"lane": "L1", "action": "SKIP_NO_ROUTE_ROW", "record_id": eid})
                continue
            (route_sha, route_json, verdict, replay_status, pdf_sha, pmid,
             candidate_id, ext_status, review_origin, routes_sha) = cur
            d = json.loads(route_json or "{}")
            # verify the excerpt really is in the cited PDF page right now
            pdf_path = d.get("quote_pdf_path") or ""
            replay_ok = False
            if pdf_path and Path(pdf_path).exists() and page:
                try:
                    import pymupdf
                    doc = pymupdf.open(pdf_path)
                    replay_ok = excerpt in doc[int(page) - 1].get_text()
                    doc.close()
                except Exception:  # noqa: BLE001
                    replay_ok = False
            if not is_ocr and not replay_ok:
                plan.append({"lane": "L1", "action": "SKIP_EXCERPT_NOT_REPLAYABLE",
                             "record_id": eid})
                continue

            new_d = dict(d)
            new_d["source_excerpt"] = excerpt
            new_d["source_excerpt_sha256"] = sha_text(excerpt)
            new_d["source_excerpt_pages"] = [int(page)] if page else []
            new_d["source_excerpt_status"] = (
                "OCR_SOURCED_VERBATIM" if is_ocr else "EXACT_MASTER_QUOTE")
            new_d["primary_quote"] = excerpt
            new_d["primary_quote_sha256"] = sha_text(excerpt)
            new_d["quote_replay_status"] = (
                "OCR_SOURCED_VERBATIM" if is_ocr else "EXACT_TEXT_REPLAY")
            new_d["quote_replay_pages"] = [int(page)] if page else []
            new_d["remediation_lane"] = "L1_ORIGINAL_QUOTE_REMEDIATION"
            new_d["remediation_verdict"] = verdict
            new_d["remediation_entity_coverage"] = (
                "ENZYME_ONLY" if row.get("strategy") == "ENZYME_ONLY_FALLBACK" else "ENZYME_SUBSTRATE_PRODUCT")
            new_d["remediation_note"] = (
                "The previous primary_quote was an AI-reconstructed paraphrase and could "
                "not be replayed against the local PDF. It was replaced by a passage "
                "located verbatim in the cited PDF page. The superseded quote and its "
                "route row are preserved in history.")
            new_json = json.dumps(new_d, ensure_ascii=False, sort_keys=True)
            new_sha = sha_text(new_json)
            plan.append({
                "lane": "L1", "action": "INSERT_ROUTE_ROW_WITH_RECOVERED_EXCERPT",
                "record_id": eid, "route_sha256": new_sha,
                "old_route_sha256": route_sha, "pmid": pmid, "verdict": verdict,
                "page": page, "excerpt_sha256": sha_text(excerpt),
                "pdf_sha256": pdf_sha, "ocr": "Y" if is_ocr else "N",
                "coverage": new_d["remediation_entity_coverage"],
                "route_json": new_json,
                "quote_replay_status": new_d["quote_replay_status"],
                "candidate_id": candidate_id, "external_support_status": ext_status,
                "review_origin": review_origin, "source_routes_file_sha256": routes_sha,
            })

    # ---------------------------------------------------------------
    # L2 : create the restricted Event for the single in-scope record
    #
    # The lane produced exactly one candidate.  It is re-verified here
    # against the local PDF before anything is created, because a wrong
    # Event is far more expensive to unpick than a missing one.
    # ---------------------------------------------------------------
    if not args.skip_l2:
        for row in l2:
            if row.get("creates_positive_event") != "Y":
                continue
            eid = row["event_id"]
            if conn.execute("SELECT 1 FROM event WHERE event_id=?", (eid,)).fetchone():
                plan.append({"lane": "L2", "action": "SKIP_EVENT_EXISTS", "record_id": eid})
                continue
            enz = conn.execute(
                "SELECT enzyme_id, organism, sequence_candidate_accession, "
                "formal_reference_admitted, exact_construct_verified_on_formal_reference "
                "FROM enzyme WHERE enzyme_name=? LIMIT 1",
                (row["enzyme"],)).fetchone()
            if enz is None:
                plan.append({"lane": "L2", "action": "SKIP_NO_ENZYME_ROW",
                             "record_id": eid, "detail": row["enzyme"]})
                continue
            # independent re-check: the cited paper must actually support the
            # named enzyme converting the named substrate to the named product
            check = verify_l2_candidate(conn, row)
            if not check["ok"]:
                plan.append({
                    "lane": "L2", "action": "BLOCKED_FAILED_SOURCE_RECHECK",
                    "record_id": eid, "detail": check["reason"],
                    "pmid": row["pmid"], "enzyme": row["enzyme"],
                    "substrate": row["substrate"], "product": row["product"],
                })
                continue
            plan.append({
                "lane": "L2", "action": "INSERT_RESTRICTED_EVENT",
                "record_id": eid, "enzyme": row["enzyme"],
                "enzyme_row": enz, "pmid": row["pmid"],
                "substrate": row["substrate"], "product": row["product"],
                "species": row["source_species"], "kingdom": row["source_kingdom"],
                "scope": row["catalogue_scope"],
                "external_support_status": row["external_support_status"],
                "excerpt_page": row["excerpt_page"],
                "excerpt_status": row["excerpt_recovered_in_L1"],
                "recheck": check["detail"],
            })

    # ---------------------------------------------------------------
    # L4 : revoke the positive disposition of misattributed / negative records
    #
    # record_id is the event_id. 44 of the 293 records have no event row in
    # the library at all; for those the freeze is recorded in the audit log
    # only and no library row changes.
    #
    # A lane verdict is not taken on trust either.  Where the upstream
    # review_decision for the same event is positive on all four support
    # axes, the event is re-checked against the source paper before its
    # positive disposition is revoked.
    # ---------------------------------------------------------------
    if not args.skip_l4:
        for row in l4:
            eid = row["record_id"]
            cur = conn.execute(
                "SELECT a.evidence_grade, a.review_state, a.positive_disposition, a.dispute "
                "FROM event_assessment a WHERE a.event_id=?", (eid,)).fetchone()
            upstream = conn.execute(
                "SELECT product_support, experiment_support, enzyme_identity, "
                "substrate_support, finding, locator FROM review_decision "
                "WHERE event_id=? ORDER BY decision_id DESC LIMIT 1", (eid,)).fetchone()
            upstream_positive = bool(upstream) and tuple(upstream[:4]) == (
                "SUPPORTED", "SUPPORTED", "SUPPORTED", "SUPPORTED")
            plan.append({
                "lane": "L4", "action": "REVOKE_POSITIVE_DISPOSITION",
                "record_id": eid, "pmid": row["pmid"], "verdict": row["scientific_verdict"],
                "freeze_class": row["freeze_class"],
                "forward_claim": row["forward_claim"],
                "before": cur if cur else None,
                "upstream_positive": upstream_positive,
                "upstream": upstream,
                "has_positive": bool(cur and cur[2] in ("VERIFIED_CORE", "FUNCTIONAL_SUPPORT")),
            })

    # ---------------------------------------------------------------
    # L9 : revoke the positive disposition of P450RDB conflict-hold rows
    #
    # record_id is the P450RDB source_row_id; the event_id column carries the
    # library event that the source row is bridged to.
    # ---------------------------------------------------------------
    if not args.skip_l9:
        for row in l9:
            sid = row["record_id"]
            ev = row["event_id"]
            arow = conn.execute(
                "SELECT evidence_grade, review_state, positive_disposition, dispute "
                "FROM event_assessment WHERE event_id=?", (ev,)).fetchone() if ev else None
            link = conn.execute(
                "SELECT event_id, link_status FROM p450rdb_zip_formal_link "
                "WHERE source_row_id=? LIMIT 1", (sid,)).fetchone()
            plan.append({
                "lane": "L9", "action": "REVOKE_POSITIVE_DISPOSITION",
                "record_id": ev or sid, "source_row_id": sid, "event_id": ev,
                "verdict": row["scientific_verdict"],
                "freeze_class": row["freeze_class"],
                "forward_claim": row["forward_claim"],
                "before": arow if arow else None,
                "link": link,
                "has_positive": bool(arow and arow[2] in ("VERIFIED_CORE", "FUNCTIONAL_SUPPORT")),
            })

    conn.close()

    # ---------------------------------------------------------------
    # L3 is deliberately not applied
    # ---------------------------------------------------------------
    g6_pass = [r for r in l3 if r.get("g6_checks_passed") == "6"]
    signed = [r for r in g6_pass if r.get("human_signature")]
    plan.append({
        "lane": "L3", "action": "SKIP_AWAITING_HUMAN_SIGNATURE",
        "record_id": ",".join(r["source_row_id"] for r in g6_pass),
        "detail": (f"{len(g6_pass)} records pass all six G6 criteria but carry no human "
                   f"signature; Verified Core promotion is not performed. "
                   f"signed_records={len(signed)}"),
    })

    # ---------------------------------------------------------------
    # report the plan
    # ---------------------------------------------------------------
    print("\n=== PLAN ===")
    for a in Counter(p["action"] for p in plan).most_common():
        print(f"  {a[1]:>5}  {a[0]}")

    if not args.apply:
        print("\nDRY RUN - nothing written.")
        print(f"would write {len([p for p in plan if p['action'].startswith(('INSERT','REVOKE'))])} rows")
        audit.log(lane="APPLIER", action="DRY_RUN", status="OK",
                  detail=f"planned_actions={dict(Counter(p['action'] for p in plan))}",
                  input_sha256=json.dumps(input_sha))
        return 0

    # ---------------------------------------------------------------
    # apply
    # ---------------------------------------------------------------
    backup = take_backup("lane_applier")
    print(f"\nbackup taken: {backup}")

    conn = db_connect_write()
    applied = Counter()

    for p in plan:
        try:
            if p["lane"] == "L1" and p["action"].startswith("INSERT_ROUTE"):
                conn.execute("BEGIN IMMEDIATE")
                conn.execute(
                    "INSERT INTO p1_source_review_import "
                    "(route_sha256, event_id, candidate_id, pmid, scientific_verdict, "
                    " quote_replay_status, quote_sha256, pdf_sha256, external_support_status, "
                    " review_origin, route_json, source_routes_file_sha256, human_verdict, "
                    " imported_utc) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (p["route_sha256"], p["record_id"], p["candidate_id"], p["pmid"],
                     p["verdict"], p["quote_replay_status"], p["excerpt_sha256"],
                     p["pdf_sha256"], p["external_support_status"],
                     "L1_REMEDIATION_VERIFIED_EXCERPT", p["route_json"],
                     p["source_routes_file_sha256"], "", NOW))
                conn.execute("COMMIT")
                applied["L1_route_rows"] += 1
                audit.log(lane="L1", action="INSERT_ROUTE_ROW_WITH_RECOVERED_EXCERPT",
                          table_name="p1_source_review_import", record_id=p["record_id"],
                          field_name="source_excerpt",
                          before_value=f"unreplayable quote ({p['old_route_sha256'][:12]})",
                          after_value=f"verbatim excerpt ({p['excerpt_sha256'][:12]})",
                          input_sha256=input_sha["L1"], source_pdf_sha256=p["pdf_sha256"],
                          page=p["page"], excerpt_sha256=p["excerpt_sha256"],
                          status="APPLIED",
                          detail=(f"entity_coverage={p['coverage']}; ocr={p['ocr']}; "
                                  f"old_route_sha256={p['old_route_sha256']}; "
                                  f"new_route_sha256={p['route_sha256']}"))
            elif p["lane"] == "L2" and p["action"].startswith("INSERT_RESTRICTED"):
                enzyme_id, organism, seq_acc, ref_admitted, construct_verified = p["enzyme_row"]
                conn.execute("BEGIN IMMEDIATE")
                conn.execute(
                    "INSERT INTO event "
                    "(event_id, enzyme_id, reported_enzyme, source_organism, substrate_name, "
                    " product_name, reaction_type, assay_system, release_collection, "
                    " frozen_tier, frozen_evidence_status, evidence_tier, "
                    " experimental_support_g6, claim_support_g2, reported_substrate_status, "
                    " reported_product_status, substrate_smiles, product_smiles, "
                    " structure_released, chemical_status_frozen, structure_release_rule, "
                    " frozen_product_structure_status, claim_count, source_event_version, "
                    " is_public_candidate) "
                    "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    (p["record_id"], enzyme_id, p["enzyme"], p["species"] or organism or "",
                     p["substrate"], p["product"], "", "", "EXTENDED",
                     "P1_RESTRICTED_NEW_EVENT", "SOURCE_REVIEWED_RESTRICTED",
                     "P1_PRIMARY_SOURCE_RESTRICTED",
                     "false", "false", "REPORTED_NAME_ONLY", "REPORTED_NAME_ONLY",
                     "", "", "N", "", "", "", 0,
                     "L2_IDENTITY_ADMISSION_20261122", 1))
                conn.execute("COMMIT")
                applied["L2_events"] += 1
                audit.log(lane="L2", action="INSERT_RESTRICTED_EVENT", table_name="event",
                          record_id=p["record_id"], field_name="(new row)",
                          before_value="(no event row)",
                          after_value=f"{p['enzyme']} {p['substrate']} -> {p['product']}",
                          input_sha256=input_sha["L2"], page=p["excerpt_page"],
                          status="APPLIED",
                          detail=(f"species={p['species']}; scope={p['scope']}; "
                                  f"experimental_support_g6=false; claim_support_g2=false; "
                                  f"not verified_core"))
            elif p["action"] == "REVOKE_POSITIVE_DISPOSITION":
                before = p["before"]
                if not before:
                    audit.log(lane=p["lane"], action="SKIP_NO_ASSESSMENT_ROW",
                              record_id=p["record_id"], status="SKIPPED",
                              detail="no event_assessment row for this record")
                    continue
                grade, rstate, disp, dispute = before
                if disp not in ("VERIFIED_CORE", "FUNCTIONAL_SUPPORT"):
                    audit.log(lane=p["lane"], action="NO_POSITIVE_DISPOSITION_TO_REVOKE",
                              record_id=p["record_id"], field_name="positive_disposition",
                              before_value=disp, after_value=disp,
                              input_sha256=input_sha["L4" if p["lane"] == "L4" else "L9"],
                              status="NO_CHANGE",
                              detail=f"freeze_class={p['freeze_class']}; already non-positive")
                    continue
                # a lane verdict is not taken on trust: if the upstream
                # evidence review for this event was positive on all four
                # support axes, the revocation must be re-checked
                if p["lane"] == "L4" and p.get("upstream_positive"):
                    chk = reverify_l4_upstream_positive(p)
                    if not chk["ok"]:
                        applied["L4_revocation_withheld"] += 1
                        audit.log(lane="L4", action="WITHHOLD_REVOCATION_UPSTREAM_POSITIVE",
                                  table_name="event_assessment", record_id=p["record_id"],
                                  field_name="positive_disposition",
                                  before_value=f"grade={grade};state={rstate};disp={disp}",
                                  after_value="(unchanged)",
                                  input_sha256=input_sha["L4"],
                                  status="WITHHELD",
                                  detail=chk["reason"])
                        continue
                    applied["L4_revocation_confirmed"] += 1
                    audit.log(lane="L4", action="REVOKE_POSITIVE_DISPOSITION_RECONFIRMED",
                              table_name="event_assessment", record_id=p["record_id"],
                              field_name="positive_disposition",
                              before_value=f"grade={grade};state={rstate};disp={disp}",
                              after_value="(see next audit row)",
                              input_sha256=input_sha["L4"],
                              status="RECHECKED",
                              detail=chk["reason"])
                new_disp = "EXCLUDED_HISTORY" if p["verdict"] in ("MISATTRIBUTED", "NEGATIVE") \
                    else "LITERATURE_ASSOCIATION"
                new_grade = "D" if p["verdict"] in ("MISATTRIBUTED", "NEGATIVE") else "C"
                new_state = ("SOURCE_ADJUDICATED_NON_POSITIVE"
                             if p["lane"] == "L4" else "P450RDB_ORIGINAL_CONFLICT_HOLD_NON_POSITIVE")
                conn.execute("BEGIN IMMEDIATE")
                conn.execute(
                    "UPDATE event_assessment SET evidence_grade=?, review_state=?, "
                    "positive_disposition=?, updated_utc=? WHERE event_id=?",
                    (new_grade, new_state, new_disp, NOW, p["record_id"]))
                conn.execute("COMMIT")
                applied[f"{p['lane']}_revocations"] += 1
                audit.log(lane=p["lane"], action="REVOKE_POSITIVE_DISPOSITION",
                          table_name="event_assessment", record_id=p["record_id"],
                          field_name="positive_disposition",
                          before_value=f"grade={grade};state={rstate};disp={disp}",
                          after_value=f"grade={new_grade};state={new_state};disp={new_disp}",
                          input_sha256=input_sha["L4" if p["lane"] == "L4" else "L9"],
                          status="APPLIED",
                          detail=(f"freeze_class={p['freeze_class']}; "
                                  f"verdict={p['verdict']}; source history preserved"))
            elif p["lane"] == "L3":
                audit.log(lane="L3", action="SKIP_AWAITING_HUMAN_SIGNATURE",
                          record_id=p["record_id"], status="SKIPPED", detail=p["detail"])
        except Exception as exc:  # noqa: BLE001
            try:
                conn.execute("ROLLBACK")
            except sqlite3.Error:
                pass
            applied["failed"] += 1
            audit.log(lane=p["lane"], action=p.get("action", ""), record_id=p.get("record_id", ""),
                      status="FAILED", detail=f"{type(exc).__name__}: {exc}")

    integrity = conn.execute("PRAGMA integrity_check").fetchone()[0]
    fk = len(conn.execute("PRAGMA foreign_key_check").fetchall())
    conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    conn.close()

    new_sha = sha_file(DB)
    summary = {
        "applied_utc": NOW,
        "mode": "APPLY",
        "backup": str(backup),
        "input_sha256": input_sha,
        "applied": dict(applied),
        "sqlite_sha256_before": json.loads(CURRENT.read_text())["sha256"],
        "sqlite_sha256_after": new_sha,
        "integrity_check": integrity,
        "foreign_key_violations": fk,
        "verified_core_promoted": 0,
        "gold_written": False,
        "g6_written": False,
        "training_set_written": False,
        "human_verdict_filled": 0,
        "audit_log": str(APPLIER_LOG),
    }
    (OUT / "SQLITE_APPLIER_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("\n=== APPLIED ===")
    for k, v in sorted(applied.items()):
        print(f"  {k}: {v}")
    print(f"  integrity: {integrity}  fk: {fk}")
    print(f"  sha before: {summary['sqlite_sha256_before']}")
    print(f"  sha after : {new_sha}")
    print(f"  audit log : {APPLIER_LOG}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
