#!/usr/bin/env python3
"""Sandbox test: RXNMapper + RDKit MCS on Gold hydroxylation/epoxidation samples."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from reaction_atom_mapping import map_reaction_atoms  # noqa: E402


def pick_samples(csv_path: Path, n: int = 10) -> list[dict]:
    rows: list[dict] = []
    with csv_path.open(encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            if row.get("mass_check") != "pass":
                continue
            rt = row.get("reaction_type") or ""
            if rt not in ("Hydroxylation", "Epoxidation", "Oxidation"):
                continue
            sub = (row.get("substrate_smiles") or "").strip()
            prod = (row.get("product_smiles") or "").strip()
            if not sub or not prod or sub.lower() == "nan":
                continue
            rows.append(row)
            if len(rows) >= n:
                break
    return rows


def main() -> int:
    csv_path = ROOT / "output" / "reactions_gold_standard.csv"
    if not csv_path.is_file():
        print(f"Missing {csv_path}", file=sys.stderr)
        return 1

    samples = pick_samples(csv_path, n=10)
    print(f"Testing {len(samples)} Gold reactions from {csv_path.name}\n")

    ok = conflict = fail = 0
    for i, row in enumerate(samples, 1):
        sub = row["substrate_smiles"].strip()
        prod = row["product_smiles"].strip()
        label = f"{row.get('底物','')[:30]} -> {row.get('产物','')[:30]}"
        result = map_reaction_atoms(sub, prod)
        status = "OK"
        if result.is_conflict:
            status = "CONFLICT"
            conflict += 1
        elif not result.ok:
            status = "FAIL"
            fail += 1
        else:
            ok += 1

        print(f"[{i}] {status} | {row.get('reaction_type')} | conf={result.rxnmapper_confidence}")
        print(f"     {label}")
        print(f"     method={result.mapping_method} sub_rc={result.sub_atom_idx} prod_rc={result.prod_atom_idx}")
        if result.changed_bonds:
            print(f"     bonds={json.dumps(result.changed_bonds[:2], ensure_ascii=False)}")
        if result.conflict_reason:
            print(f"     reason={result.conflict_reason}")
        print()

    print(f"Summary: ok={ok} conflict={conflict} fail={fail}")
    return 0 if fail == 0 else 2


if __name__ == "__main__":
    raise SystemExit(main())
