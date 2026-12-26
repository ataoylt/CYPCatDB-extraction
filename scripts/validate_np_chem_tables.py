#!/usr/bin/env python3
"""Run the same chem-validation router on gold and/or the NP knowledge base.

Incomplete ESP rows are SKIP (not a chem FAIL). Does not drop rows.
Writes a sidecar CSV and, for the knowledge base, copies verdict columns
back onto cyp_knowledge_base.csv / cyp_evidence_database.csv.
"""

from __future__ import annotations

import argparse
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
KB = REPO / "output" / "cyp_knowledge_base.csv"
KB_ALIAS = REPO / "output" / "cyp_evidence_database.csv"
PUBCHEM = REPO / "output" / "cache" / "pubchem_smiles.json"
CHEM_SEQ = REPO / "output" / "reactions_from_downloaded_pdfs_with_chem_seq.csv"

KB_CHEM_COLS = (
    "validation_family",
    "rc_assert_status",
    "rc_assert_subtype",
    "rc_assert_mcs",
    "dispatch_reason",
    "mass_delta_da",
    "chem_verdict",
    "chem_verdict_note",
)

_WS = re.compile(r"\s+")


def _norm(s: str) -> str:
    s = (s or "").strip().lower().replace("−", "-").replace("–", "-")
    return _WS.sub(" ", s)


def _complete_esp(row: dict[str, str]) -> bool:
    return bool((row.get("底物") or "").strip() and (row.get("产物") or "").strip())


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


def _verdict(status: str) -> str:
    if status == "PASS":
        return "PASS"
    if status in {"REVIEW", "RULE_PENDING"}:
        return "REVIEW"
    if status in {"FAIL", "SKIP"}:
        return status
    return "REVIEW"


def validate_rows(rows: list[dict[str, str]], names: dict[str, str], *, label: str) -> tuple[list[dict[str, str]], dict]:
    out_rows: list[dict[str, str]] = []
    stats: Counter[str] = Counter()
    subtype: Counter[str] = Counter()
    dual = 0
    n = len(rows)
    for i, r in enumerate(rows, start=1):
        if i == 1 or i % 200 == 0 or i == n:
            print(f"[{label} {i}/{n}]", flush=True)
        sub_n = (r.get("底物") or "").strip()
        prod_n = (r.get("产物") or "").strip()
        rec = {
            "pmid": r.get("pmid") or "",
            "酶": r.get("酶") or "",
            "底物": sub_n,
            "产物": prod_n,
            "reaction_type": (r.get("reaction_type") or "").strip(),
            "completeness": r.get("completeness") or "",
            "evidence_level": r.get("evidence_level") or "",
        }
        if not _complete_esp(r):
            rec.update(
                {
                    "substrate_smiles": "",
                    "product_smiles": "",
                    "rc_assert_type": "",
                    "validation_family": "",
                    "rc_assert_status": "SKIP",
                    "rc_assert_subtype": "incomplete_esp",
                    "rc_assert_note": "incomplete ESP; chem rules not applied",
                    "rc_assert_mcs": "",
                    "mcs_threshold": "",
                    "mcs_veto": "",
                    "dispatch_reason": "",
                    "rc_sub_atoms": "",
                    "rc_prod_atoms": "",
                    "som_atom_idx": "",
                    "mass_check": "",
                    "mass_delta_da": "",
                    "mass_rule": "",
                    "chem_verdict": "SKIP",
                    "chem_verdict_note": "incomplete_esp",
                }
            )
            stats["SKIP"] += 1
            stats["skip_incomplete_esp"] += 1
            out_rows.append(rec)
            continue

        sub = (r.get("substrate_smiles") or "").strip() or names.get(_norm(sub_n), "")
        prod = (r.get("product_smiles") or "").strip() or names.get(_norm(prod_n), "")
        rt = rec["reaction_type"]
        if sub and prod:
            dual += 1
        asserted = assert_reaction_pair(sub, prod, rt)
        mass = validate_row_relaxed(sub, prod, rt, enzyme=r.get("酶") or "", gene=r.get("基因") or "")
        rec["substrate_smiles"] = sub
        rec["product_smiles"] = prod
        rec.update(asserted.as_dict())
        rec["mass_check"] = mass.get("mass_check") or ""
        rec["mass_delta_da"] = mass.get("mass_delta_da") or ""
        rec["mass_rule"] = mass.get("mass_rule") or ""
        rec["chem_verdict"] = _verdict(asserted.status)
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

    summary = {
        "table": label,
        "n": len(rows),
        "complete_esp_both_smiles": dual,
        "assert_status": dict(stats),
        "subtype": dict(subtype),
    }
    return out_rows, summary


def _write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0].keys()) if rows else []
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _write_back_kb(kb_rows: list[dict[str, str]], chem_rows: list[dict[str, str]]) -> None:
    if len(kb_rows) != len(chem_rows):
        raise RuntimeError("KB and chem row counts differ; refuse to write back")
    fields = list(kb_rows[0].keys())
    for col in KB_CHEM_COLS:
        if col not in fields:
            fields.append(col)
    for row, chem in zip(kb_rows, chem_rows):
        for col in KB_CHEM_COLS:
            row[col] = chem.get(col) or ""
    for path in (KB, KB_ALIAS):
        with path.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(kb_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Chem-validate gold and/or knowledge base")
    parser.add_argument("--table", choices=("gold", "kb", "both"), default="kb")
    args = parser.parse_args()

    names = _load_name_smiles()
    report: dict = {}
    if args.table in {"gold", "both"}:
        with GOLD.open(encoding="utf-8-sig", newline="") as f:
            gold = list(csv.DictReader(f))
        rows, summary = validate_rows(gold, names, label="gold")
        out = REPO / "output" / "np_biosynth" / "gold_rc_validation.csv"
        _write_csv(out, rows)
        summary["output"] = str(out)
        report["gold"] = summary
        (REPO / "output" / "np_biosynth" / "gold_rc_validation_summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        print(json.dumps(summary, indent=2, ensure_ascii=False), flush=True)

    if args.table in {"kb", "both"}:
        with KB.open(encoding="utf-8-sig", newline="") as f:
            kb = list(csv.DictReader(f))
        rows, summary = validate_rows(kb, names, label="kb")
        out = REPO / "output" / "np_biosynth" / "kb_rc_validation.csv"
        _write_csv(out, rows)
        _write_back_kb(kb, rows)
        summary["output"] = str(out)
        summary["written_back"] = str(KB)
        report["kb"] = summary
        (REPO / "output" / "np_biosynth" / "kb_rc_validation_summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
        )
        print(json.dumps(summary, indent=2, ensure_ascii=False), flush=True)

    (REPO / "output" / "np_biosynth" / "chem_validation_run.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8"
    )


if __name__ == "__main__":
    main()
