"""L4 / L9 lane: freeze the non-positive records.

L4  P1 misattributed + negative events (293 after the L1/L2 lanes took their
    share) are frozen as correction / provenance records with no forward
    positive claim.
L9  P450RDB conflict-hold rows (13) keep their original evidence and the
    conflict rationale, with their positive use revoked.

For every record the freeze reason is stated concretely - which of enzyme
member, substrate, product, species or paper was wrong - so that a future
re-ingestion can be caught.

Read-only. Nothing is written to SQLite, Gold, G6 or the training set.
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

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "outputs/p1_lane_dispatch_20261122"
L1_RESULTS = OUT / "L1_REMEDIATION_RESULTS.tsv"
L2_RESULTS = OUT / "L2_IDENTITY_ADMISSION_RESULTS.tsv"
L3_RESULTS = OUT / "L3_G6_AUDIT_RESULTS.tsv"


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def classify_mismatch(basis: str, limitation: str, enzyme: str,
                       substrate: str, product: str) -> tuple[str, str]:
    """Return (mismatch_class, evidence) describing what is wrong.

    The classes follow the a-tao lane table: enzyme member, substrate, product,
    species or paper may be wrong.
    """
    b = (basis + " " + limitation).lower()
    raw = basis + " " + limitation

    # --- the quoted text does not come from the assigned paper -----------
    for phrase, why in [
        ("absent from", "the quoted text is absent from the assigned paper"),
        ("occurs in pmid", "the quoted text actually comes from a different paper"),
        ("is from this paper's figure", "the quoted text is a figure caption, not a result statement"),
        ("is from this paper (pdf p.", "the quoted text is present but does not state the reaction"),
        ("preserved quote is from this paper and describes", "the quoted text describes a different experiment"),
        ("local pdf for this pmid is", "the local PDF is not the paper the reaction was attributed to"),
        ("is from pdf p. 10 and establishes expression only", "the quoted text establishes expression only, not catalysis"),
    ]:
        if phrase in b:
            return "PAPER_MISMATCH", why

    # --- the enzyme is not the catalyst ---------------------------------
    for phrase, why in [
        ("not a cytochrome p450", "the original paper identifies the catalyst as a non-P450 enzyme"),
        ("not a p450", "the original paper identifies the catalyst as a non-P450 enzyme"),
        ("non-p450", "the original paper identifies the catalyst as a non-P450 enzyme"),
        ("side chain reductase", "the original paper identifies the catalyst as a sterol side-chain reductase"),
        ("isoflavone reductase", "the original paper identifies the catalyst as an isoflavone reductase-like enzyme"),
        ("terpene synthase", "the original paper identifies the catalyst as a terpene synthase"),
        ("transcription factor", "the original paper identifies the factor as a transcription factor, not an enzyme"),
        ("not the enzyme", "the assigned enzyme did not perform the reported step"),
        ("at subfamily level", "the paper assigns the reaction at subfamily level, not to this member"),
    ]:
        if phrase in b:
            return "ENZYME_MEMBER_WRONG", why

    # --- the product is wrong --------------------------------------------
    for phrase, why in [
        ("no activity on", "the paper reports no activity for this enzyme and substrate"),
        ("not detected", "the product was not detected in the assay"),
        ("no detectable product", "no product was detected in the assay"),
        ("未检出", "the paper reports that the product was not detected"),
        ("encodes", "the stored product structure does not correspond to the reported compound"),
        ("self-pair", "substrate and product are the same compound"),
        ("does not match", "the recorded product does not match the compound the paper reports"),
        ("misassign", "the product assignment in this record is wrong"),
    ]:
        if phrase in b:
            return "PRODUCT_MISMATCH", why

    # --- the substrate is wrong ------------------------------------------
    for phrase, why in [
        ("true substrate", "the recorded substrate is not the substrate the paper assayed"),
        ("actual substrate", "the recorded substrate is not the substrate the paper assayed"),
        ("not the substrate", "the recorded substrate is not the substrate the paper assayed"),
    ]:
        if phrase in b:
            return "SUBSTRATE_MISMATCH", why

    # --- the reaction was never observed forward ------------------------
    for phrase, why in [
        ("forward formation", "forward product formation was not observed"),
        ("was not observed", "the reaction was not observed in the forward direction"),
        ("no activity", "the paper reports no catalytic activity"),
        ("failed to catalyse", "the paper explicitly reports the enzyme failed to catalyse the reaction"),
        ("dead-end shunt", "the paper identifies the compound as a dead-end shunt metabolite"),
        ("negative control", "the paper reports the negative control"),
    ]:
        if phrase in b:
            return "NEGATIVE_RESULT", why

    # --- reaction definition problems ------------------------------------
    for phrase, why in [
        ("cascade", "a multi-step cascade was compressed onto a single enzyme"),
        ("multi-step", "a multi-step cascade was compressed onto a single enzyme"),
        ("sequentially", "the paper reports a sequential multi-step oxidation"),
    ]:
        if phrase in b:
            return "REACTION_DEFINITION", why

    # --- species ----------------------------------------------------------
    for phrase, why in [
        ("source organism", "the recorded source species does not match the paper"),
        ("species mismatch", "the recorded source species does not match the paper"),
    ]:
        if phrase in b:
            return "SPECIES_MISMATCH", why

    # --- background only --------------------------------------------------
    for phrase, why in [
        ("discussion", "the reaction is mentioned only as background"),
        ("background", "the reaction is mentioned only as background"),
        ("literature statement", "the reaction is quoted from another paper, not demonstrated here"),
        ("cites prior work", "the paper cites prior work rather than demonstrating the reaction"),
        ("review", "the reaction appears in a review, not in primary data"),
    ]:
        if phrase in b:
            return "BACKGROUND_ONLY", why

    return "UNSPECIFIED_MISMATCH", ("the original review documents a specific discrepancy for "
                                    "this record but does not use any of the standard "
                                    "mismatch keywords; the frozen evidence is the stored "
                                    "basis and limitation text, which is preserved verbatim "
                                    "in this row and must be read before any re-ingestion")


def main() -> None:
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)

    # P1 review records, deduplicated by event_id, keeping the richer route_json
    p1: dict[str, dict] = {}
    for eid, rj, _hv in conn.execute(
        "SELECT event_id, route_json, human_verdict FROM p1_source_review_import"
    ):
        try:
            d = json.loads(rj or "{}")
        except json.JSONDecodeError:
            continue
        prev = p1.get(eid)
        if prev is None or len(rj or "") > len(prev.get("_raw") or ""):
            d["_raw"] = rj
            p1[eid] = d
    for eid, d in p1.items():
        d.setdefault("_human", "")

    # events already taken by L1 / L2 must not appear again
    l1 = {r["event_id"] for r in csv.DictReader(L1_RESULTS.open(encoding="utf-8"), delimiter="\t")}
    l2 = {r["event_id"] for r in csv.DictReader(L2_RESULTS.open(encoding="utf-8"), delimiter="\t")}
    claimed = l1 | l2

    # P450RDB routing state for L9
    p450_state: dict[str, dict] = {}
    p450_event: dict[str, str] = {}
    for sid, aj, eid in conn.execute(
        "SELECT source_row_id, after_json, event_id FROM p450rdb_route_reconciliation_history "
        "ORDER BY id"
    ):
        p450_state[sid] = json.loads(aj)
        p450_event[sid] = eid
    ev_meta = {
        r[0]: {"verdict": r[1], "quote": r[2], "basis": r[3], "pdf": r[4], "page": r[5]}
        for r in conn.execute(
            "SELECT source_row_id, scientific_verdict, verbatim_quote, scientific_basis, "
            "pdf_path, pdf_page FROM p450rdb_original_evidence"
        )
    }
    conn.close()

    l4_rows = []
    mismatch_counts: Counter[str] = Counter()

    for eid, d in sorted(p1.items()):
        rv = d.get("review", {}) or {}
        verdict = rv.get("verdict", "")
        if verdict not in ("MISATTRIBUTED", "NEGATIVE"):
            continue
        if eid in claimed:
            continue
        basis = rv.get("basis") or ""
        limitation = rv.get("limitation") or ""
        enzyme = d.get("enzyme", "") or ""
        substrate = d.get("substrate", "") or ""
        product = d.get("product", "") or ""
        cls, ev = classify_mismatch(basis, limitation, enzyme, substrate, product)
        mismatch_counts[cls] += 1
        l4_rows.append({
            "record_id": eid,
            "lane": "L4_NON_POSITIVE_FREEZE",
            "freeze_class": cls,
            "scientific_verdict": verdict,
            "pmid": d.get("pmid", ""),
            "enzyme": enzyme, "substrate": substrate, "product": product,
            "existing_event_species": d.get("existing_event_species", ""),
            "freeze_evidence": ev,
            "stored_basis": basis[:1200],
            "stored_limitation": limitation[:800],
            "original_quote": d.get("primary_quote", "") or d.get("source_excerpt", ""),
            "forward_claim": "REVOKED",
            "allowed_usage": ("correction / provenance record only; may be cited as evidence "
                              "that a misattribution was found and corrected"),
            "prohibited_usage": ("must not be counted as a catalytic reaction, must not appear "
                                 "in positive reaction statistics, must not be promoted to "
                                 "Verified Core, and must not be re-admitted without a new "
                                 "original experiment"),
            "human_verdict_filled": "N",
        })

    l9_rows = []
    for sid, st in sorted(p450_state.items()):
        if st.get("review_state") != "P450RDB_ORIGINAL_CONFLICT_HOLD":
            continue
        meta = ev_meta.get(sid, {})
        basis = meta.get("basis") or ""
        cls, ev = classify_mismatch(basis, "", "", "", "")
        l9_rows.append({
            "record_id": sid,
            "lane": "L9_P450RDB_CONFLICT_HOLD",
            "freeze_class": cls,
            "scientific_verdict": meta.get("verdict", ""),
            "pmid": "",
            "event_id": p450_event.get(sid, ""),
            "enzyme": "", "substrate": "", "product": "",
            "existing_event_species": "",
            "freeze_evidence": ev,
            "stored_basis": basis[:1200],
            "stored_limitation": f"dispute={st.get('dispute')}; "
                                 f"disposition={st.get('positive_disposition')}; "
                                 f"grade={st.get('evidence_grade')}",
            "original_quote": meta.get("quote", ""),
            "forward_claim": "REVOKED",
            "allowed_usage": ("conflict record retaining the original evidence and the reason "
                              "for the conflict"),
            "prohibited_usage": ("positive use revoked; must not be counted as a catalytic "
                                 "reaction and must not be upgraded; history is preserved, "
                                 "not deleted"),
            "human_verdict_filled": "N",
        })

    cols = ["record_id", "lane", "freeze_class", "scientific_verdict", "pmid", "event_id",
            "enzyme", "substrate", "product", "existing_event_species",
            "freeze_evidence", "stored_basis", "stored_limitation", "original_quote",
            "forward_claim", "allowed_usage", "prohibited_usage", "human_verdict_filled"]

    def write(path: Path, rows: list[dict]) -> None:
        with path.open("w", encoding="utf-8", newline="") as f:
            f.write("\t".join(cols) + "\n")
            for r in rows:
                f.write("\t".join(str(r.get(c, "")).replace("\t", " ")
                                   .replace("\n", " ").replace("\r", " ") for c in cols) + "\n")

    l4_tsv = OUT / "L4_NON_POSITIVE_FREEZE.tsv"
    l9_tsv = OUT / "L9_P450RDB_CONFLICT_HOLD.tsv"
    write(l4_tsv, l4_rows)
    write(l9_tsv, l9_rows)

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "L4_NON_POSITIVE_FREEZE + L9_P450RDB_CONFLICT_HOLD",
        "l4_records": len(l4_rows),
        "l4_by_verdict": dict(Counter(r["scientific_verdict"] for r in l4_rows)),
        "l4_freeze_class_counts": dict(mismatch_counts),
        "l9_records": len(l9_rows),
        "l9_freeze_class_counts": dict(Counter(r["freeze_class"] for r in l9_rows)),
        "total_frozen": len(l4_rows) + len(l9_rows),
        "forward_claims_revoked": len(l4_rows) + len(l9_rows),
        "sqlite_written": False,
        "gold_g6_training_written": False,
        "human_verdict_filled": 0,
        "l4_tsv": str(l4_tsv),
        "l4_tsv_sha256": sha_file(l4_tsv),
        "l9_tsv": str(l9_tsv),
        "l9_tsv_sha256": sha_file(l9_tsv),
    }
    (OUT / "L4_L9_FREEZE_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
