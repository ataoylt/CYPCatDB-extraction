#!/usr/bin/env python3
"""Run family-routed chem assertions on the NP gold table.

MCS threshold and ring flags depend on reaction_type (cyclization is privileged).
Does not drop rows. RULE_PENDING maps to REVIEW in chem_verdict.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from reaction_center_assert import assert_reaction_pair  # noqa: E402
from reaction_mass_validate import validate_row_relaxed  # noqa: E402

GOLD = REPO / "output" / "cyp_biosynthesis_reactions.csv"
PUBCHEM = REPO / "output" / "cache" / "pubchem_smiles.json"
CHEM_SEQ = REPO / "output" / "reactions_from_downloaded_pdfs_with_chem_seq.csv"
OUT = REPO / "output" / "np_biosynth" / "gold_rc_validation.csv"
SUMMARY = REPO / "output" / "np_biosynth" / "gold_rc_validation_summary.json"

_WS = re.compile(r"\s+")


def _norm(s: str) -> str:
    s = (s or "").strip().lower().replace("−", "-").replace("–", "-")
    return _WS.sub(" ", s)


def _load_name_smiles() -> dict[str, str]:
    out: dict[str, str] = {}
    if PUBCHEM.is_file():
        cache = json.loads(PUBCHEM.read_text(encoding="utf-8"))
        for k, rec in cache.items():
            if not isinstance(rec, dict):
                continue
            smi = (rec.get("smiles_used") or rec.get("isomeric_smiles") or rec.get("canonical_smiles") or "").strip()
            if smi:
                out[_norm(k)] = smi
                q = (rec.get("query") or "").strip()
                if q:
                    out[_norm(q)] = smi
    if CHEM_SEQ.is_file():
        with CHEM_SEQ.open(encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                ss = (r.get("substrate_smiles") or "").strip()
                ps = (r.get("product_smiles") or "").strip()
                if ss:
                    out[_norm(r.get("底物") or "")] = ss
                if ps:
                    out[_norm(r.get("产物") or "")] = ps
    out.pop("", None)
    return out


def main() -> None:
    names = _load_name_smiles()
    with GOLD.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))

    out_rows: list[dict[str, str]] = []
    stats: Counter[str] = Counter()
    subtype: Counter[str] = Counter()
    dual = 0
    for r in rows:
        sub_n = (r.get("底物") or "").strip()
        prod_n = (r.get("产物") or "").strip()
        sub = (r.get("substrate_smiles") or "").strip() or names.get(_norm(sub_n), "")
        prod = (r.get("product_smiles") or "").strip() or names.get(_norm(prod_n), "")
        rt = (r.get("reaction_type") or "").strip()
        if sub and prod:
            dual += 1
        asserted = assert_reaction_pair(sub, prod, rt)
        mass = validate_row_relaxed(sub, prod, rt, enzyme=r.get("酶") or "", gene=r.get("基因") or "")
        rec = {
            "pmid": r.get("pmid") or "",
            "酶": r.get("酶") or "",
            "底物": sub_n,
            "产物": prod_n,
            "reaction_type": rt,
            "substrate_smiles": sub,
            "product_smiles": prod,
            **asserted.as_dict(),
            "mass_check": mass.get("mass_check") or "",
            "mass_delta_da": mass.get("mass_delta_da") or "",
            "mass_rule": mass.get("mass_rule") or "",
        }
        rec["chem_verdict"] = (
            "PASS"
            if asserted.status == "PASS"
            else "REVIEW"
            if asserted.status in {"REVIEW", "RULE_PENDING"}
            else asserted.status
            if asserted.status in {"FAIL", "SKIP"}
            else "REVIEW"
        )
        if asserted.status == "PASS" and mass.get("mass_check") == "mismatch":
            rec["chem_verdict_note"] = "rc_pass_mass_mismatch_kept"
            stats["rescued_from_mass"] += 1
        else:
            rec["chem_verdict_note"] = asserted.note
        out_rows.append(rec)
        stats[asserted.status] += 1
        stats[f"family:{asserted.validation_family}"] += 1
        if asserted.subtype:
            subtype[asserted.subtype] += 1

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fields = list(out_rows[0].keys()) if out_rows else []
    with OUT.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(out_rows)
    summary = {
        "gold_rows": len(rows),
        "both_smiles": dual,
        "assert_status": dict(stats),
        "subtype": dict(subtype),
        "output": str(OUT),
    }
    SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
