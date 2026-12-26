#!/usr/bin/env python3
"""Build a submission freeze: Event table + Claim table from immutable legacy CSVs.

Does not rewrite cyp_biosynthesis_reactions.csv or cyp_knowledge_base.csv.
Event identity = E + S + P + T + O (not PMID, not Q).
Gold requires all six manuscript gates; chem_consistency must be PASS
or an explicit human_override. No new chem rules.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from chem_validation_router import validate_reaction_pair  # noqa: E402

GOLD_LEGACY = REPO / "output" / "cyp_biosynthesis_reactions.csv"
KB_LEGACY = REPO / "output" / "cyp_knowledge_base.csv"
OUT = REPO / "output" / "submission_freeze_v0.1"
VERSION = "PCYPCatDB-SUB-v0.1"
SEED_NOTE = "legacy files immutable; this freeze only"

_WS = re.compile(r"\s+")
INCOMPATIBLE = re.compile(
    r"glycosyl|glucosyl|galactosyl|hydrolys|糖基|水解", re.I
)
MANOYL = re.compile(r"manoyl", re.I)
COMPRESSED_PROD = re.compile(r"deacetylforskolin|\bforskolin\b", re.I)
EXPERIMENTAL = frozenset({"in vitro", "in vivo"})


def norm(s: str) -> str:
    s = (s or "").strip().lower().replace("−", "-").replace("–", "-").replace("—", "-")
    return _WS.sub(" ", s)


def load_rows(path: Path, table: str) -> list[dict[str, str]]:
    out = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        for i, row in enumerate(csv.DictReader(f), start=1):
            rec = {k.lstrip("\ufeff"): (v or "").strip() for k, v in row.items()}
            rec["_legacy_table"] = table
            rec["_legacy_row_id"] = f"{table}:{i}"
            out.append(rec)
    return out


def struct_code(status: str, smiles: str) -> str:
    st = (status or "").strip().lower()
    smi = (smiles or "").strip()
    if st in {"junk", "junk_name"} or (st == "empty" and not smi):
        return "parsing_failure" if (st.startswith("junk") or smi) else "not_reported"
    if st in {"pending", "pending_chemdraw"}:
        return "parsing_failure"
    if st in {"resolved", "both_resolved"} and smi:
        return "reported"
    if not smi and not st:
        return "not_reported"
    if smi:
        return "reported"
    return "parsing_failure"


def is_incompatible(rt: str) -> bool:
    return bool(INCOMPATIBLE.search(rt or ""))


def is_compressed(sub: str, prod: str) -> bool:
    return bool(COMPRESSED_PROD.search(prod or "") and MANOYL.search(sub or ""))


def event_key(enzyme: str, sub: str, prod: str, rtype: str, organism: str) -> str:
    raw = "|".join(
        [norm(enzyme), norm(sub), norm(prod), norm(rtype), norm(organism)]
    )
    return hashlib.sha1(raw.encode("utf-8")).hexdigest()[:16]


def smiles_ok(smi: str) -> bool:
    if not (smi or "").strip():
        return False
    try:
        from rdkit import Chem

        return Chem.MolFromSmiles(smi) is not None
    except Exception:
        return False


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    legacy = load_rows(GOLD_LEGACY, "gold") + load_rows(KB_LEGACY, "kb")
    n_legacy = len(legacy)

    chem_cache: dict[tuple[str, str, str], tuple[str, str]] = {}

    def chem_of(row: dict[str, str]) -> tuple[str, str]:
        sub, prod = row.get("substrate_smiles") or "", row.get("product_smiles") or ""
        rt = row.get("reaction_type") or ""
        key = (sub, prod, norm(rt))
        if key in chem_cache:
            return chem_cache[key]
        existing = (row.get("chem_verdict") or "").strip().upper()
        if existing in {"PASS", "FAIL", "REVIEW", "SKIP"} and row.get("_legacy_table") == "kb":
            chem_cache[key] = (existing, row.get("chem_verdict_note") or "legacy_kb")
            return chem_cache[key]
        if not sub or not prod:
            chem_cache[key] = ("SKIP", "missing_smiles")
            return chem_cache[key]
        result = validate_reaction_pair(sub, prod, rt, timeout=2, mode="full")
        status = result.status
        if status == "RULE_PENDING":
            status = "REVIEW"
        chem_cache[key] = (status, result.note or "")
        return chem_cache[key]

    groups: dict[str, list[dict[str, str]]] = defaultdict(list)
    compressed_rows: list[dict[str, str]] = []
    skipped_empty: list[dict[str, str]] = []

    for row in legacy:
        e, s, p = row.get("酶") or "", row.get("底物") or "", row.get("产物") or ""
        t, o = row.get("reaction_type") or "", row.get("source_organism") or ""
        if is_compressed(s, p):
            compressed_rows.append(row)
            continue
        if not e and not s and not p:
            skipped_empty.append(row)
            continue
        eid = "PCYP_EVT_" + event_key(e, s, p, t, o)
        groups[eid].append(row)

    events = []
    claims = []
    claim_n = 0

    def add_claim(row: dict, event_id: str, role: str, extra: dict | None = None) -> None:
        nonlocal claim_n
        claim_n += 1
        rec = {
            "claim_id": f"PCYP_CLM_{claim_n:05d}",
            "event_id": event_id,
            "pmid": row.get("pmid") or "",
            "doi": row.get("doi") or "",
            "title": row.get("文献标题") or "",
            "claim_text": row.get("索赔段原文") or row.get("claim段原文") or "",
            "evidence_type": row.get("evidence_type") or "",
            "claim_role": role,
            "legacy_table": row.get("_legacy_table") or "",
            "legacy_row_id": row.get("_legacy_row_id") or "",
            "reported_enzyme": row.get("酶") or "",
            "reported_substrate": row.get("底物") or "",
            "reported_product": row.get("产物") or "",
            "experimental_context": "",
        }
        if extra:
            rec.update(extra)
        claims.append(rec)

    for eid, rows in groups.items():
        rows_s = sorted(rows, key=lambda r: r["_legacy_row_id"])
        head = rows_s[0]
        # prefer a both_resolved SMILES donor
        donor = next(
            (r for r in rows_s if (r.get("pair_structure_status") or "") == "both_resolved"),
            head,
        )
        ss, ps = donor.get("substrate_smiles") or "", donor.get("product_smiles") or ""
        s_code = struct_code(donor.get("substrate_structure_status") or "", ss)
        p_code = struct_code(donor.get("product_structure_status") or "", ps)
        if s_code == "reported" and not smiles_ok(ss):
            s_code = "parsing_failure"
        if p_code == "reported" and not smiles_ok(ps):
            p_code = "parsing_failure"

        chem_status, chem_note = chem_of(donor)
        rt = head.get("reaction_type") or ""
        incompatible = is_incompatible(rt)
        human_override = ""  # freeze: none yet

        supporting = []
        for r in rows_s:
            text = (r.get("索赔段原文") or r.get("claim段原文") or "").strip()
            et = (r.get("evidence_type") or "").strip()
            role = "supports_event"
            add_claim(r, eid, role)
            if text and norm(et) not in {"pathway_inference", "unknown", ""}:
                supporting.append(r)

        e = head.get("酶") or ""
        s = head.get("底物") or ""
        p = head.get("产物") or ""
        o = head.get("source_organism") or ""
        etypes = {norm(r.get("evidence_type") or "") for r in rows_s}
        has_claim_text = any(
            (r.get("索赔段原文") or r.get("claim段原文") or "").strip() for r in rows_s
        )
        experimental = bool(etypes & EXPERIMENTAL)

        g1 = bool(e and s and p)
        g2 = bool(supporting)
        g3 = bool(o)
        g4 = s_code == "reported" and p_code == "reported"
        g5 = chem_status == "PASS" or bool(human_override)
        g6 = experimental and has_claim_text

        reasons = []
        if not g1:
            reasons.append("incomplete_ESP")
        if not g2:
            reasons.append("no_supporting_claim")
        if not g3:
            reasons.append("organism_missing")
        if not g4:
            reasons.append(f"structure:{s_code}/{p_code}")
        if not g5:
            reasons.append(f"chem:{chem_status}")
        if not g6:
            reasons.append("evidence_type_not_experimental")
        if incompatible:
            reasons.append("mechanistically_incompatible")

        if incompatible or chem_status == "FAIL" or "parsing_failure" in (s_code, p_code):
            q = "Review"
        elif all((g1, g2, g3, g4, g5, g6)) and not incompatible:
            q = "Gold"
        elif e and (s or p) and has_claim_text:
            q = "Silver"
        else:
            q = "Review"

        events.append(
            {
                "event_id": eid,
                "enzyme": e,
                "substrate": s,
                "product": p,
                "reaction_type": rt,
                "source_organism": o,
                "assay_system": "",
                "release_tier": q,
                "substrate_status": s_code,
                "product_status": p_code,
                "substrate_smiles": ss,
                "product_smiles": ps,
                "chem_status": chem_status,
                "chem_note": chem_note[:240],
                "human_override": human_override,
                "gold_g1_esp": str(g1).lower(),
                "gold_g2_claim": str(g2).lower(),
                "gold_g3_organism": str(g3).lower(),
                "gold_g4_structure": str(g4).lower(),
                "gold_g5_chem_pass": str(g5).lower(),
                "gold_g6_experimental": str(g6).lower(),
                "gate_fail_reasons": ";".join(reasons),
                "n_legacy_rows": str(len(rows_s)),
                "n_claims": str(len(rows_s)),
                "legacy_row_ids": "|".join(r["_legacy_row_id"] for r in rows_s),
                "legacy_tables": "|".join(sorted({r["_legacy_table"] for r in rows_s})),
            }
        )

    for row in compressed_rows:
        add_claim(
            row,
            "",
            "coexpression_observation",
            {
                "experimental_context": (
                    "Withdrawn as single-CYP Event.P; keep as literature "
                    "observation (often multi-enzyme / pathway-compressed)."
                )
            },
        )

    events.sort(key=lambda r: (r["release_tier"], r["enzyme"], r["event_id"]))
    n_events = len(events)
    n_gold = sum(1 for r in events if r["release_tier"] == "Gold")
    n_silver = sum(1 for r in events if r["release_tier"] == "Silver")
    n_review = sum(1 for r in events if r["release_tier"] == "Review")
    n_claims = len(claims)
    pmids = {c["pmid"] for c in claims if c["pmid"]}
    n_orphan_claims = sum(1 for c in claims if not c["event_id"])

    def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
        if not rows:
            path.write_text("", encoding="utf-8")
            return
        fields = list(rows[0].keys())
        with path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write_tsv(OUT / "events_submission.tsv", events)
    write_tsv(OUT / "claims_submission.tsv", claims)

    pmid_esp = set()
    for row in legacy:
        pmid_esp.add(
            (
                row.get("pmid") or "",
                norm(row.get("酶") or ""),
                norm(row.get("底物") or ""),
                norm(row.get("产物") or ""),
            )
        )

    manifest = {
        "release_version": VERSION,
        "freeze_date": date.today().isoformat(),
        "legacy_gold_file": str(GOLD_LEGACY),
        "legacy_kb_file": str(KB_LEGACY),
        "legacy_files_immutable": True,
        "n_candidate_extractions": 9110,
        "n_legacy_table_rows": n_legacy,
        "n_legacy_gold_rows": 1466,
        "n_legacy_kb_rows": 5907,
        "n_pmid_esp_keys": len(pmid_esp),
        "n_events": n_events,
        "n_gold_events": n_gold,
        "n_silver_events": n_silver,
        "n_review_events": n_review,
        "n_claims": n_claims,
        "n_orphan_coexpression_claims": n_orphan_claims,
        "n_unique_pmids_in_claims": len(pmids),
        "n_compressed_legacy_rows_withdrawn_as_events": len(compressed_rows),
        "event_identity": "E+S+P+T+O",
        "pmid_in_event_identity": False,
        "Q_in_event_identity": False,
        "gold_g5": "chem_status==PASS or explicit human_override",
        "benchmark_A_version": "PUB-v2.1 dual-expert n=200 (G100/S50/B50); field+evidence only",
        "benchmark_B_version": "chem_locked n=588 seed=20260915",
        "benchmark_C_version": "Set C protocol frozen; n_cand TBD",
        "note": (
            "7373 is legacy table-row inventory, not n_events. "
            "PMID–E–S–P keys are not CatalyticEvents."
        ),
        "tier_counts": dict(Counter(r["release_tier"] for r in events)),
        "gold_fail_reason_top": Counter(
            r["gate_fail_reasons"] for r in events if r["release_tier"] != "Gold"
        ).most_common(12),
    }
    (OUT / "release_manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    # also copy to manuscript audit folder
    dest = Path("/Users/yangliantao/Desktop/程序设计报告/audit/release_manifest.json")
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({k: manifest[k] for k in (
        "release_version", "n_legacy_table_rows", "n_pmid_esp_keys", "n_events",
        "n_gold_events", "n_silver_events", "n_review_events", "n_claims",
        "n_orphan_coexpression_claims", "n_compressed_legacy_rows_withdrawn_as_events",
    )}, indent=2))


if __name__ == "__main__":
    main()
