#!/usr/bin/env python3
"""
Enrich PCYPCatDB modular release ML layer:
  - benchmark.tsv: pubv21 scaffold/family splits + cold substrate/enzyme (794 cohort)
  - substrate_event_group.tsv: Oracle-ready same-substrate groups
"""

from __future__ import annotations

import argparse
import ast
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

PUBV21 = ROOT / "ylt/outputs/pubv21/engine_b_v2.1"
RC_SPLITS = ROOT / "ylt/outputs/rc_benchmark_v1/splits"


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _load_pubv21_splits(split_dir: Path) -> dict[str, str]:
    """Map event_id -> train|val|test from pubv21 train/val/test_ids.txt."""
    out: dict[str, str] = {}
    for part in ("train", "val", "test"):
        p = split_dir / f"{part}_ids.txt"
        if not p.is_file():
            continue
        for line in p.read_text(encoding="utf-8").splitlines():
            eid = line.strip()
            if eid:
                out[eid] = part
    return out


def _load_json_split(path: Path) -> dict[str, str]:
    if not path.is_file():
        return {}
    data = json.loads(path.read_text(encoding="utf-8"))
    out: dict[str, str] = {}
    for part in ("train", "val", "test"):
        for eid in data.get(part, []):
            out[str(eid)] = part
    return out


def _parse_atom_idx(raw: str) -> frozenset[int]:
    if not (raw or "").strip():
        return frozenset()
    try:
        val = ast.literal_eval(raw.strip())
        if isinstance(val, list):
            return frozenset(int(x) for x in val)
    except Exception:
        pass
    return frozenset()


def _cold_group_split(
    event_ids: list[str],
    groups: dict[str, list[str]],
    *,
    seed: int = 42,
    holdout_ratio: float = 0.15,
) -> dict[str, str]:
    """Leave ~15% of groups in test; rest train."""
    import random

    keys = sorted(groups.keys())
    rng = random.Random(seed)
    rng.shuffle(keys)
    n_hold = max(1, int(len(keys) * holdout_ratio))
    test_keys = set(keys[:n_hold])
    out: dict[str, str] = {}
    for k, eids in groups.items():
        part = "test" if k in test_keys else "train"
        for eid in eids:
            out[eid] = part
    for eid in event_ids:
        if eid not in out:
            out[eid] = ""
    return out


def build_substrate_event_groups(
    reaction_rows: list[dict],
    mapping_rows: list[dict],
    compound_rows: list[dict],
) -> list[dict]:
    map_by_event = {r["event_id"]: r for r in mapping_rows}
    cmp_murcko = {r["compound_id"]: r.get("murcko_scaffold", "") for r in compound_rows}

    by_sub: dict[str, list[str]] = defaultdict(list)
    for r in reaction_rows:
        sid = (r.get("substrate_id") or "").strip()
        if sid:
            by_sub[sid].append(r["event_id"])

    group_rows: list[dict] = []
    for gi, (substrate_id, event_ids) in enumerate(sorted(by_sub.items()), start=1):
        group_id = f"SUBGRP_{gi:05d}"
        rc_sets: list[frozenset[int]] = []
        enzymes: set[str] = set()
        murcko = cmp_murcko.get(substrate_id, "")

        for eid in event_ids:
            rx = next((x for x in reaction_rows if x["event_id"] == eid), {})
            enzymes.add((rx.get("enzyme_id") or "").strip())
            mp = map_by_event.get(eid, {})
            rc = _parse_atom_idx(mp.get("sub_atom_idx", ""))
            if rc:
                rc_sets.append(rc)

        n_unique_rc = len(set(rc_sets))
        rc_union: set[int] = set()
        rc_inter: set[int] | None = None
        for s in rc_sets:
            rc_union |= s
            rc_inter = s if rc_inter is None else (rc_inter & s)
        rc_inter = rc_inter or set()

        conflict = 0.0
        if len(rc_sets) >= 2:
            conflict = 1.0 - (len(rc_inter) / len(rc_union) if rc_union else 0.0)

        group_rows.append(
            {
                "substrate_event_group": group_id,
                "substrate_id": substrate_id,
                "substrate_graph_key": murcko or substrate_id,
                "n_events_per_substrate": str(len(event_ids)),
                "n_unique_cyp": str(len({e for e in enzymes if e})),
                "n_unique_rc": str(n_unique_rc),
                "rc_union_size": str(len(rc_union)),
                "rc_intersection_size": str(len(rc_inter)),
                "rc_conflict_score": f"{conflict:.3f}" if rc_sets else "",
                "oracle_relevant": "Y" if len(event_ids) >= 2 and n_unique_rc >= 2 else "N",
                "event_ids": ";".join(sorted(event_ids)),
            }
        )

    return group_rows


def enrich_benchmark(
    modular_dir: Path,
) -> dict:
    reaction = _read_tsv(modular_dir / "reaction_event.tsv")
    mapping = _read_tsv(modular_dir / "reaction_mapping.tsv")
    benchmark = _read_tsv(modular_dir / "benchmark.tsv")
    compound = _read_tsv(modular_dir / "compound.tsv")

    # pubv21 Gold-E 794 splits
    scaffold_map = _load_pubv21_splits(PUBV21 / "scaffold")
    family_map = _load_pubv21_splits(PUBV21 / "family")
    random_map = _load_json_split(RC_SPLITS / "hydroxylation_oxidation_random.json")

    ml_events = [r["event_id"] for r in benchmark if (r.get("ml_benchmark_eligible") or "").upper() == "Y"]
    rx_by_id = {r["event_id"]: r for r in reaction}
    enzyme_rows = _read_tsv(modular_dir / "enzyme.tsv")
    enz_fam = {r["enzyme_id"]: (r.get("cyp_family") or "Unknown") for r in enzyme_rows}

    sub_groups: dict[str, list[str]] = defaultdict(list)
    enz_groups: dict[str, list[str]] = defaultdict(list)
    for eid in ml_events:
        rx = rx_by_id.get(eid, {})
        sub = (rx.get("substrate_id") or eid).strip()
        enz = (rx.get("enzyme_id") or eid).strip()
        sub_groups[sub].append(eid)
        enz_groups[enz].append(eid)

    cold_sub = _cold_group_split(ml_events, sub_groups, seed=42)
    cold_enz = _cold_group_split(ml_events, enz_groups, seed=43)

    for row in benchmark:
        eid = row["event_id"]
        row["split_scaffold"] = scaffold_map.get(eid, "")
        row["split_cold_family"] = family_map.get(eid, "")
        row["split_random"] = random_map.get(eid, "")
        row["split_cold_substrate"] = cold_sub.get(eid, "")
        row["split_cold_enzyme"] = cold_enz.get(eid, "")

    bench_fields = list(benchmark[0].keys()) if benchmark else []
    _write_tsv(modular_dir / "benchmark.tsv", bench_fields, benchmark)

    # Per-event group membership
    groups = build_substrate_event_groups(reaction, mapping, compound)
    group_fields = [
        "substrate_event_group", "substrate_id", "substrate_graph_key",
        "n_events_per_substrate", "n_unique_cyp", "n_unique_rc",
        "rc_union_size", "rc_intersection_size", "rc_conflict_score",
        "oracle_relevant", "event_ids",
    ]
    _write_tsv(modular_dir / "substrate_event_group.tsv", group_fields, groups)

    # event -> group lookup on benchmark
    eid_to_group = {}
    for g in groups:
        for eid in (g.get("event_ids") or "").split(";"):
            if eid:
                eid_to_group[eid] = g["substrate_event_group"]
    for row in benchmark:
        row["substrate_event_group"] = eid_to_group.get(row["event_id"], "")

    if "substrate_event_group" not in bench_fields:
        bench_fields.append("substrate_event_group")
    _write_tsv(modular_dir / "benchmark.tsv", bench_fields, benchmark)

    oracle_groups = sum(1 for g in groups if g.get("oracle_relevant") == "Y")
    stats = {
        "ml_benchmark_events": len(ml_events),
        "scaffold_labeled": sum(1 for r in benchmark if r.get("split_scaffold")),
        "family_labeled": sum(1 for r in benchmark if r.get("split_cold_family")),
        "substrate_event_groups": len(groups),
        "oracle_relevant_groups": oracle_groups,
    }
    (modular_dir / "ml_layer_stats.json").write_text(
        json.dumps(stats, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    return stats


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--modular-dir", type=Path, default=ROOT / "output/releases/PCYPCatDB_modular")
    args = ap.parse_args()
    stats = enrich_benchmark(args.modular_dir)
    print(json.dumps(stats, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
