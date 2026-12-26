#!/usr/bin/env python3
"""
Backfill reaction-center atom indices (sub_atom_idx / prod_atom_idx) into provenance SSOT.

Engine B requires substrate-side RC labels. SSOT rows with mass_check=pass but empty
sub_atom_idx are mapped via RDKit MCS (+ substrate backfill). Use --dual for
RXNMapper+RDKit_MCS when rxnmapper is available (e.g. on hadoop01).
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path
from typing import Any


RC_COLS = (
    "sub_atom_idx",
    "prod_atom_idx",
    "rc_changed_bonds",
    "rc_mapping_method",
    "rc_is_conflict",
    "rc_label_complete",
)


def _int_list_json(raw: str) -> list[int]:
    if not raw:
        return []
    try:
        val = json.loads(raw)
        return [int(x) for x in val] if isinstance(val, list) else []
    except (json.JSONDecodeError, TypeError, ValueError):
        return []


def _has_rc(row: dict[str, str]) -> bool:
    return bool(_int_list_json(row.get("sub_atom_idx") or ""))


def _map_row(row: dict[str, str], method: str) -> tuple[bool, str, dict[str, Any]]:
    from reaction_atom_mapping import (
        backfill_substrate_rc_from_product,
        map_reaction_atoms,
        map_rdkit_mcs_only,
    )

    sub = (row.get("substrate_smiles") or "").strip()
    prod = (row.get("product_smiles") or "").strip()
    if not sub or not prod:
        return False, "missing_smiles", {}
    if (row.get("mass_check") or "").strip().lower() != "pass":
        return False, "mass_not_pass", {}

    if method == "dual":
        res = map_reaction_atoms(sub, prod)
    else:
        res = map_rdkit_mcs_only(sub, prod)
        if res.ok and not res.sub_atom_idx and res.prod_atom_idx:
            backfilled = backfill_substrate_rc_from_product(
                sub,
                prod,
                res.prod_atom_idx,
                sub_to_prod_mcs=res.sub_to_prod_mcs,
            )
            if backfilled:
                res.sub_atom_idx = backfilled
                suffix = "+sub_backfill"
                res.mapping_method = (
                    f"{res.mapping_method}{suffix}" if res.mapping_method else "sub_backfill"
                )

    if not res.sub_atom_idx:
        return False, res.conflict_reason or "no_sub_atom_idx", {}

    payload = {
        "sub_atom_idx": json.dumps(res.sub_atom_idx, ensure_ascii=False),
        "prod_atom_idx": json.dumps(res.prod_atom_idx or [], ensure_ascii=False),
        "rc_changed_bonds": json.dumps(res.changed_bonds or [], ensure_ascii=False)
        if res.changed_bonds
        else "",
        "rc_mapping_method": (res.mapping_method or method)[:64],
        "rc_is_conflict": "Y" if res.is_conflict else "N",
        "rc_label_complete": "Y"
        if res.sub_atom_idx and res.prod_atom_idx and not res.is_conflict
        else "N",
    }
    return True, "ok", payload


def _load_cohort_ids(repo: Path, cohort_id: str) -> set[str]:
    from publication_cohort import cohort_csv_path

    path = cohort_csv_path(repo, cohort_id)
    if not path.is_file():
        return set()
    with path.open(encoding="utf-8-sig", newline="") as f:
        return {(r.get("记录ID") or "").strip() for r in csv.DictReader(f) if r.get("记录ID")}


def main() -> None:
    parser = argparse.ArgumentParser(description="Backfill RC atom mapping into SSOT")
    parser.add_argument("--csv", type=Path, default=None)
    parser.add_argument("--repo-root", type=Path, default=None)
    parser.add_argument("--cohort-id", default="PCYPCatDB-PUB-v2", help="Limit to frozen cohort (empty=all)")
    parser.add_argument("--method", choices=("mcs", "dual"), default="mcs")
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--force", action="store_true", help="Overwrite existing sub_atom_idx")
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--gold-only", action="store_true", default=True)
    args = parser.parse_args()

    repo = args.repo_root or Path(__file__).resolve().parents[1]
    if str(repo) not in sys.path:
        sys.path.insert(0, str(repo))

    from provenance_ssot import republish_ssot, resolve_production_csv

    ssot_path = resolve_production_csv(repo, args.csv)
    with ssot_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
        fieldnames = list(rows[0].keys()) if rows else []
    for col in RC_COLS:
        if col not in fieldnames:
            fieldnames.append(col)

    cohort_ids: set[str] | None = None
    if args.cohort_id:
        cohort_ids = _load_cohort_ids(repo, args.cohort_id)
        if not cohort_ids:
            raise SystemExit(f"Cohort not found or empty: {args.cohort_id}")

    targets: list[dict[str, str]] = []
    for row in rows:
        rid = (row.get("记录ID") or "").strip()
        if cohort_ids is not None and rid not in cohort_ids:
            continue
        if args.gold_only and (row.get("gold_tier") or row.get("data_tier") or "").lower() != "gold":
            continue
        if not args.force and _has_rc(row):
            continue
        if (row.get("mass_check") or "").strip().lower() != "pass":
            continue
        targets.append(row)

    if args.limit > 0:
        targets = targets[: args.limit]

    changed: set[str] = set()
    stats: dict[str, int] = {}
    t0 = time.time()

    for i, row in enumerate(targets, start=1):
        rid = row.get("记录ID") or ""
        ok, reason, payload = _map_row(row, args.method)
        stats[reason if not ok else "mapped"] = stats.get(reason if not ok else "mapped", 0) + 1
        if not ok:
            continue
        row.update(payload)
        changed.add(rid)
        if i % 100 == 0:
            print(f"  [{i}/{len(targets)}] mapped={len(changed)}", flush=True)

    elapsed = time.time() - t0
    report = {
        "mode": "apply" if args.apply else "dry_run",
        "method": args.method,
        "cohort_id": args.cohort_id or None,
        "targets": len(targets),
        "mapped": len(changed),
        "stats": stats,
        "elapsed_sec": round(elapsed, 1),
    }
    out = repo / "output" / "provenance" / "backfill_rc_atom_mapping.report.json"
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    print(f"Report → {out}")

    if args.apply and changed:
        dest, manifest, validation = republish_ssot(
            repo,
            rows,
            fieldnames,
            csv_path=ssot_path,
            changed_ids=changed,
            validate=True,
            refresh_spans=False,
        )
        print(f"SSOT → {dest}")
        print(f"Manifest → {manifest}")
        print(f"Validation errors: {validation.get('error_count', 0)}")


if __name__ == "__main__":
    main()
