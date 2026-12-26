#!/usr/bin/env python3
"""
PCIE dry-run.

Modes:
  --mode trust  fusion aligned_span_trust ∩ chem SMILES join (default)
  --mode chem   all chem_candidates rows with dual SMILES (~7k)

- Additive fields only; never overwrites reaction_type
- Does not write SSOT

Usage:
  venv/bin/python scripts/run_pcie_dryrun.py
  venv/bin/python scripts/run_pcie_dryrun.py --mode chem \\
      --out-dir output/post_extract_dryrun/pcie/chem_dual
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pcie_engine import assert_no_overwrite, run_pcie_on_pair  # noqa: E402
from pcie_schema import PCIE_COLUMNS, SCHEMA_VERSION  # noqa: E402

_RE_SPACE = re.compile(r"\s+")
_RE_PMID = re.compile(r"(?:PMID[:\s]*)?(\d{5,9})", re.I)

BASE_COLS = [
    "trust_idx",
    "pdf",
    "pmid",
    "基因",
    "酶",
    "底物",
    "产物",
    "reaction_type",
    "evidence_type",
    "pool",
    "chem_candidate_id",
    "substrate_smiles",
    "product_smiles",
    "chem_consistency_status",
]


def _norm(s: str) -> str:
    return _RE_SPACE.sub(" ", (s or "").strip().lower())


def _pmid_from_trust(row: dict[str, str]) -> str:
    lit = row.get("文献ID") or ""
    m = _RE_PMID.search(lit)
    if m:
        return m.group(1)
    sf = row.get("source_file") or row.get("pdf") or ""
    m = re.search(r"(\d{5,9})", Path(sf).stem)
    return m.group(1) if m else ""


def _load_chem_index(path: Path) -> tuple[dict, dict, dict]:
    """Indexes for dual-SMILES chem rows."""
    by_pmid_sp: dict[tuple, list] = defaultdict(list)
    by_sp: dict[tuple, list] = defaultdict(list)
    by_cand: dict[str, dict] = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ss = (row.get("substrate_smiles") or "").strip()
            ps = (row.get("product_smiles") or "").strip()
            if not ss or not ps:
                continue
            k = (_norm(row.get("substrate_name")), _norm(row.get("product_name")))
            by_sp[k].append(row)
            p = (row.get("pmid") or "").strip()
            if p:
                by_pmid_sp[(p,) + k].append(row)
            cid = (row.get("candidate_id") or "").strip()
            if cid:
                by_cand[cid] = row
    return by_pmid_sp, by_sp, by_cand


def _load_chem_dual_rows(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            ss = (row.get("substrate_smiles") or "").strip()
            ps = (row.get("product_smiles") or "").strip()
            if ss and ps:
                rows.append(row)
    return rows


def _pick_chem(row: dict[str, str], by_pmid_sp, by_sp) -> dict[str, str] | None:
    k = (_norm(row.get("底物")), _norm(row.get("产物")))
    p = _pmid_from_trust(row)
    cands = by_pmid_sp.get((p,) + k) if p else None
    if not cands:
        cands = by_sp.get(k)
    if not cands:
        return None

    def rank(r: dict) -> tuple:
        st = (r.get("chem_consistency_status") or "").upper()
        order = {"PASS": 0, "REVIEW": 1, "CONFLICT": 2, "FAIL": 3}.get(st, 4)
        return (order, -(float(r.get("mcs_coverage_prod") or 0) or 0))

    return sorted(cands, key=rank)[0]


def _parse_mass(raw: str) -> float | None:
    try:
        s = (raw or "").strip()
        return float(s) if s else None
    except ValueError:
        return None


def _run_pair_from_chem(reported: str, chem: dict[str, str], mcs_timeout: int) -> dict[str, str]:
    return run_pcie_on_pair(
        reported_type=reported,
        sub_smiles=chem.get("substrate_smiles") or "",
        prod_smiles=chem.get("product_smiles") or "",
        chem_status=chem.get("chem_consistency_status") or "",
        formula_delta=chem.get("formula_delta") or "",
        delta_mass=_parse_mass(chem.get("delta_exact_mass") or ""),
        mcs_timeout=mcs_timeout,
    )


def _write_csv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def _finalize(
    *,
    args: argparse.Namespace,
    rows_out: list[dict[str, str]],
    stats: Counter,
    join_stats: Counter,
    source_n: int,
    mode: str,
    t0: float,
) -> None:
    all_path = args.out_dir / "pcie_trust_dryrun.csv"
    mismatch_path = args.out_dir / "pcie_type_mismatch_queue.csv"
    pass_path = args.out_dir / "pcie_pass_pool.csv"
    report_path = args.out_dir / "pcie_dryrun_report.json"
    summary_path = args.out_dir / "pcie_dryrun_summary.md"
    fields = BASE_COLS + list(PCIE_COLUMNS)

    _write_csv(all_path, rows_out, fields)
    mismatch = [r for r in rows_out if r.get("consistency") == "TYPE_MISMATCH"]
    passes = [r for r in rows_out if r.get("consistency") == "PASS"]
    _write_csv(mismatch_path, mismatch, fields)
    _write_csv(pass_path, passes, fields)

    drift = sum(
        1 for r in rows_out if (r.get("reaction_type") or "") != (r.get("reported_type") or "")
    )
    with_struct = sum(
        1
        for r in rows_out
        if (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
    )
    pass_rate = (len(passes) / with_struct) if with_struct else 0.0

    report = {
        "schema_version": SCHEMA_VERSION,
        "mode": mode,
        "source_rows": source_n,
        "with_structures": with_struct,
        "join": dict(join_stats),
        "consistency": dict(stats),
        "type_mismatch_n": len(mismatch),
        "pass_n": len(passes),
        "pass_rate_among_structured": round(pass_rate, 4),
        "reported_type_equals_reaction_type": drift == 0,
        "seconds": round(time.time() - t0, 1),
        "outputs": {
            "all": str(all_path.relative_to(ROOT)),
            "mismatch_queue": str(mismatch_path.relative_to(ROOT)),
            "pass_pool": str(pass_path.relative_to(ROOT)),
        },
        "policy": {
            "overwrite_reaction_type": False,
            "rc_method": "mcs_local_diff",
            "rxnmapper": False,
        },
    }
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    pair_c = Counter(
        (r.get("reaction_type") or "", r.get("predicted_type") or "") for r in mismatch
    )
    top_pairs = pair_c.most_common(15)
    summary = f"""# PCIE dry-run summary ({mode})

Schema: `{SCHEMA_VERSION}`  
Hard rule: **never overwrite** `reaction_type` (reported_type mirror intact: {drift == 0})

## Scope
| Metric | N |
|--------|---|
| source rows | {source_n} |
| with dual SMILES | {with_struct} |
| SMILES joined / direct | {join_stats.get('smiles_joined', join_stats.get('chem_dual_direct', 0))} |
| no SMILES | {join_stats.get('no_smiles_join', 0)} |

## Consistency
| Status | N |
|--------|---|
{chr(10).join(f'| {k} | {stats[k]} |' for k in ['PASS','REVIEW','TYPE_MISMATCH','CONFLICT','FAIL'] if k in stats)}

PASS rate among structured: **{pass_rate:.1%}** ({len(passes)}/{with_struct})

## TYPE_MISMATCH top reported → predicted
| reported | predicted | n |
|----------|-----------|---|
{chr(10).join(f'| {a or "(empty)"} | {b or "(empty)"} | {n} |' for (a,b), n in top_pairs)}

## Outputs
- `{all_path.relative_to(ROOT)}`
- `{mismatch_path.relative_to(ROOT)}` ({len(mismatch)} rows)
- `{pass_path.relative_to(ROOT)}` ({len(passes)} rows)

Elapsed: {report['seconds']}s
"""
    summary_path.write_text(summary, encoding="utf-8")
    print(summary, flush=True)
    print(json.dumps(report["consistency"], ensure_ascii=False), flush=True)


def run_trust_mode(args: argparse.Namespace) -> None:
    by_pmid_sp, by_sp, _ = _load_chem_index(args.chem)
    print(f"  chem dual-smiles keys: pmid+sp={len(by_pmid_sp)} sp={len(by_sp)}", flush=True)

    with args.trust.open(encoding="utf-8-sig", newline="") as f:
        trust_rows = list(csv.DictReader(f))
    if args.limit and args.limit > 0:
        trust_rows = trust_rows[: args.limit]

    rows_out: list[dict[str, str]] = []
    stats: Counter = Counter()
    join_stats: Counter = Counter()
    t0 = time.time()

    for i, row in enumerate(trust_rows, 1):
        chem = _pick_chem(row, by_pmid_sp, by_sp)
        reported = (row.get("reaction_type") or "").strip()
        if chem is None:
            join_stats["no_smiles_join"] += 1
            pcie = run_pcie_on_pair(reported_type=reported, sub_smiles="", prod_smiles="")
        else:
            join_stats["smiles_joined"] += 1
            pcie = _run_pair_from_chem(reported, chem, args.mcs_timeout)

        out = {
            "trust_idx": str(i),
            "pdf": row.get("pdf") or row.get("source_file") or "",
            "pmid": _pmid_from_trust(row),
            "基因": row.get("基因") or "",
            "酶": row.get("酶") or "",
            "底物": row.get("底物") or "",
            "产物": row.get("产物") or "",
            "reaction_type": reported,
            "evidence_type": row.get("evidence_type") or "",
            "pool": row.get("pool") or "aligned_span_trust",
            "chem_candidate_id": (chem or {}).get("candidate_id") or "",
            "substrate_smiles": (chem or {}).get("substrate_smiles") or "",
            "product_smiles": (chem or {}).get("product_smiles") or "",
            "chem_consistency_status": (chem or {}).get("chem_consistency_status") or "",
            **pcie,
        }
        assert_no_overwrite({"reaction_type": reported}, out)
        rows_out.append(out)
        stats[out.get("consistency") or "?"] += 1
        if i % 200 == 0:
            print(f"  {i}/{len(trust_rows)} ({time.time()-t0:.0f}s) {dict(stats)}", flush=True)

    _finalize(
        args=args,
        rows_out=rows_out,
        stats=stats,
        join_stats=join_stats,
        source_n=len(trust_rows),
        mode="trust",
        t0=t0,
    )


def run_chem_mode(args: argparse.Namespace) -> None:
    chem_rows = _load_chem_dual_rows(args.chem)
    if args.limit and args.limit > 0:
        chem_rows = chem_rows[: args.limit]
    print(f"  chem dual-SMILES rows: {len(chem_rows)}", flush=True)

    rows_out: list[dict[str, str]] = []
    stats: Counter = Counter()
    join_stats: Counter = Counter({"chem_dual_direct": len(chem_rows)})
    t0 = time.time()

    for i, chem in enumerate(chem_rows, 1):
        reported = (chem.get("reaction_type") or "").strip()
        pcie = _run_pair_from_chem(reported, chem, args.mcs_timeout)
        out = {
            "trust_idx": str(i),
            "pdf": "",
            "pmid": (chem.get("pmid") or "").strip(),
            "基因": "",
            "酶": chem.get("enzyme_canonical") or chem.get("enzyme_raw") or "",
            "底物": chem.get("substrate_name") or "",
            "产物": chem.get("product_name") or "",
            "reaction_type": reported,
            "evidence_type": chem.get("evidence_type") or "",
            "pool": "chem_dual",
            "chem_candidate_id": chem.get("candidate_id") or "",
            "substrate_smiles": chem.get("substrate_smiles") or "",
            "product_smiles": chem.get("product_smiles") or "",
            "chem_consistency_status": chem.get("chem_consistency_status") or "",
            **pcie,
        }
        assert_no_overwrite({"reaction_type": reported}, out)
        rows_out.append(out)
        stats[out.get("consistency") or "?"] += 1
        if i % 500 == 0:
            print(f"  {i}/{len(chem_rows)} ({time.time()-t0:.0f}s) {dict(stats)}", flush=True)

    _finalize(
        args=args,
        rows_out=rows_out,
        stats=stats,
        join_stats=join_stats,
        source_n=len(chem_rows),
        mode="chem",
        t0=t0,
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("trust", "chem"), default="trust")
    ap.add_argument(
        "--trust",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/fusion/aligned_span_trust_pool.csv",
    )
    ap.add_argument(
        "--chem",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/chem/chem_candidates.tsv",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="Default: pcie/ for trust, pcie/chem_dual/ for chem",
    )
    ap.add_argument("--limit", type=int, default=0, help="Optional cap for smoke tests")
    ap.add_argument("--mcs-timeout", type=int, default=5)
    args = ap.parse_args()
    if args.out_dir is None:
        args.out_dir = (
            ROOT / "output/post_extract_dryrun/pcie/chem_dual"
            if args.mode == "chem"
            else ROOT / "output/post_extract_dryrun/pcie"
        )
    args.out_dir.mkdir(parents=True, exist_ok=True)

    print(f"PCIE dry-run schema={SCHEMA_VERSION} mode={args.mode}", flush=True)
    print(f"  chem={args.chem}", flush=True)
    print(f"  out={args.out_dir}", flush=True)

    if args.mode == "chem":
        run_chem_mode(args)
    else:
        print(f"  trust={args.trust}", flush=True)
        run_trust_mode(args)


if __name__ == "__main__":
    main()
