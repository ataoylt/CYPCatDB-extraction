#!/usr/bin/env python3
"""
全量补全 SSOT：SMILES + 酶序列 + 原文 evidence_span。

覆盖所有 data_tier（不仅 Gold / non-gold），优先处理：
  1. data_tier=Gold 缺序列 / 缺证据
  2. Silver 实验直接性记录
  3. 其余 Bronze / Quarantine / Special

步骤：SMILES → 序列恢复（tiered + API）→ 序列标注 → ΔMass/data_tier → 证据 → 写 SSOT → 刷新 cohort → 导出 xlsx
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
DESKTOP_XLSX = Path.home() / "Desktop/PCYPCatDB-PUB-v2_release_table.xlsx"
REPORT_DIR = REPO / "output/provenance/releases"
MIN_SEQ_AA = 50


def _load_cont() -> Any:
    spec = importlib.util.spec_from_file_location(
        "continue_pipeline",
        REPO / "scripts/continue_smiles_evidence_gold_xlsx.py",
    )
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _blank(x: Any) -> bool:
    return not (str(x or "").strip())


def _seq_len(row: dict[str, str]) -> int:
    from sequence_provenance import fasta_sequence

    return len(fasta_sequence(row.get("enzyme_fasta") or ""))


def _needs_sequence(row: dict[str, str], *, min_aa: int = MIN_SEQ_AA) -> bool:
    return _seq_len(row) < min_aa


def _priority_key(row: dict[str, str]) -> tuple[int, int, str]:
    tier = (row.get("data_tier") or "").strip()
    tier_rank = {"Gold": 0, "Silver": 1, "Bronze": 2, "Quarantine": 3, "Special": 4}.get(tier, 5)
    in_cohort = 0 if (row.get("cohort_id") or "").strip() == "PCYPCatDB-PUB-v2" else 1
    rid = (row.get("记录ID") or "").strip()
    return (tier_rank, in_cohort, rid)


def step_smiles_all(rows: list[dict[str, str]], *, workers: int = 8) -> dict[str, Any]:
    mod_path = REPO / "scripts/enrich_smiles_multi_method.py"
    spec = importlib.util.spec_from_file_location("enrich_smiles_multi_method", mod_path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    miss_names: list[str] = []
    for r in rows:
        for role, name_key, smi_key in (
            ("sub", "底物", "substrate_smiles"),
            ("prod", "产物", "product_smiles"),
        ):
            if _blank(r.get(smi_key)) and not _blank(r.get(name_key)):
                miss_names.append(r.get(name_key) or "")

    dropped = 0
    cont = _load_cont()
    dropped = cont._clear_negative_cache_for(miss_names)

    stats = mod.enrich_cohort(
        rows,
        force=False,
        limit=0,
        try_decimer=False,
        non_gold_only=False,
        missing_only=True,
        workers=workers,
        delay_sec=0.08,
    )
    stats["negative_cache_dropped"] = dropped
    stats["scope"] = "all_rows_missing_only"
    return stats


def step_sequences(
    rows: list[dict[str, str]],
    *,
    limit: int = 0,
    enable_tier3: bool = True,
    api_fallback: bool = True,
) -> dict[str, Any]:
    spec = importlib.util.spec_from_file_location(
        "recover_sequences_tiered",
        REPO / "scripts/recover_sequences_tiered.py",
    )
    assert spec and spec.loader
    tier_mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tier_mod)
    recover_row = tier_mod.recover_row
    from sequence_provenance import annotate_sequence_provenance

    spec = importlib.util.spec_from_file_location(
        "backfill_api", REPO / "scripts/backfill_pubv2_release_via_api.py"
    )
    assert spec and spec.loader
    api_mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(api_mod)

    # Drop non-viable placeholder sequences so recovery can proceed.
    cleared = 0
    for r in rows:
        ln = _seq_len(r)
        if 0 < ln < MIN_SEQ_AA:
            r["enzyme_fasta"] = ""
            cleared += 1

    targets = [r for r in rows if _needs_sequence(r)]
    targets.sort(key=_priority_key)
    if limit > 0:
        targets = targets[:limit]

    cache_path = REPO / "output/cache/sequence_recovery_tiers.json"
    cache: dict[str, Any] = {}
    if cache_path.is_file():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    stats: dict[str, Any] = {
        "cleared_short_placeholders": cleared,
        "targets": len(targets),
        "tiered_filled": 0,
        "api_filled": 0,
        "still_missing": 0,
        "by_tier": {},
        "api_sources": {},
    }
    print(f"==> Sequence recovery targets: {len(targets)} (tier3={'on' if enable_tier3 else 'off'})", flush=True)

    tier_miss: list[dict[str, str]] = []
    for i, row in enumerate(targets, 1):
        rec = recover_row(REPO, row, cache=cache, enable_tier3=enable_tier3)
        if rec.get("ok"):
            stats["tiered_filled"] += 1
            t = str(rec.get("tier") or "?")
            stats["by_tier"][t] = stats["by_tier"].get(t, 0) + 1
        else:
            tier_miss.append(row)
        if i % 20 == 0 or i == len(targets):
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")
            print(
                f"  tiered [{i}/{len(targets)}] filled={stats['tiered_filled']}",
                flush=True,
            )

    cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")

    if api_fallback and tier_miss:
        # API fallback only for rows still missing after tiered pass.
        still = [r for r in tier_miss if _needs_sequence(r)]
        api_stats = api_mod.backfill_sequences(still, only_missing=True, limit=0)
        stats["api_targets"] = api_stats.get("targets", len(still))
        stats["api_filled"] = api_stats.get("filled", 0)
        stats["api_sources"] = api_stats.get("sources", {})
        stats["api_miss"] = api_stats.get("miss", 0)

    annotated = 0
    for r in rows:
        ann = annotate_sequence_provenance(r, min_aa=MIN_SEQ_AA)
        for k, v in ann.items():
            r[k] = v
        if ann.get("sequence_available") == "YES":
            annotated += 1
    stats["sequence_available_after"] = annotated
    stats["still_missing"] = sum(1 for r in rows if _needs_sequence(r))
    return stats


def step_evidence_all(rows: list[dict[str, str]], *, limit: int = 0) -> dict[str, Any]:
    from span_resolver import attach_evidence_span, gold_span_gate, is_span_resolved

    targets: list[dict[str, str]] = []
    for r in rows:
        if is_span_resolved(r) and (r.get("evidence_span") or "").strip():
            continue
        targets.append(r)
    targets.sort(key=_priority_key)
    if limit > 0:
        targets = targets[:limit]

    before_resolved = sum(1 for r in rows if is_span_resolved(r))
    before_gold_gate = sum(
        1 for r in rows if (r.get("data_tier") or "") == "Gold" and gold_span_gate(r)[0]
    )
    updated = 0
    methods: Counter[str] = Counter()
    print(f"==> Evidence backfill targets: {len(targets)}", flush=True)
    for i, r in enumerate(targets, 1):
        old_span = (r.get("evidence_span") or "").strip()
        attach_evidence_span(r, repo_root=REPO)
        methods[(r.get("span_match_method") or "unresolved").strip()] += 1
        new_span = (r.get("evidence_span") or "").strip()
        if new_span and new_span != old_span:
            updated += 1
        if i % 50 == 0 or i == len(targets):
            print(f"  evidence [{i}/{len(targets)}] updated={updated}", flush=True)

    after_resolved = sum(1 for r in rows if is_span_resolved(r))
    after_gold_gate = sum(
        1 for r in rows if (r.get("data_tier") or "") == "Gold" and gold_span_gate(r)[0]
    )
    by_tier: Counter[str] = Counter()
    for r in targets:
        by_tier[(r.get("data_tier") or "∅")] += 1
    return {
        "targets": len(targets),
        "targets_by_tier": dict(by_tier),
        "span_updated": updated,
        "methods": dict(methods),
        "resolved_before": before_resolved,
        "resolved_after": after_resolved,
        "gold_span_gate_before": before_gold_gate,
        "gold_span_gate_after": after_gold_gate,
    }


def _gap_snapshot(rows: list[dict[str, str]]) -> dict[str, Any]:
    from span_resolver import gold_span_gate, is_span_resolved

    def tier_slice(tier: str) -> list[dict[str, str]]:
        return [r for r in rows if (r.get("data_tier") or "") == tier]

    snap: dict[str, Any] = {"total": len(rows)}
    for tier in ("Gold", "Silver", "Bronze", "Quarantine", "Special"):
        sub = tier_slice(tier)
        snap[tier] = {
            "n": len(sub),
            "miss_smiles": sum(
                1
                for r in sub
                if (_blank(r.get("substrate_smiles")) and not _blank(r.get("底物")))
                or (_blank(r.get("product_smiles")) and not _blank(r.get("产物")))
            ),
            "miss_evidence": sum(1 for r in sub if _blank(r.get("evidence_span"))),
            "miss_sequence": sum(1 for r in sub if _needs_sequence(r)),
            "gold_seq_eligible": sum(
                1 for r in sub if (r.get("gold_sequence_eligible") or "").upper() == "Y"
            ),
            "span_resolved": sum(1 for r in sub if is_span_resolved(r)),
            "gold_span_gate": sum(1 for r in sub if gold_span_gate(r)[0]),
        }
    return snap


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--skip-smiles", action="store_true")
    ap.add_argument("--skip-sequences", action="store_true")
    ap.add_argument("--skip-evidence", action="store_true")
    ap.add_argument("--skip-mass", action="store_true")
    ap.add_argument("--skip-chem", action="store_true", help="Skip chemical consistency backfill")
    ap.add_argument("--skip-modular", action="store_true", help="Skip modular TSV export")
    ap.add_argument("--skip-xlsx", action="store_true")
    ap.add_argument("--no-tier3", action="store_true", help="Disable family-level sequence inference")
    ap.add_argument("--no-api-seq", action="store_true", help="Skip UniProt/NCBI API sequence fallback")
    ap.add_argument("--seq-limit", type=int, default=0, help="Limit sequence recovery targets (0=all)")
    ap.add_argument("--evidence-limit", type=int, default=0)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--xlsx", type=Path, default=DESKTOP_XLSX)
    args = ap.parse_args()

    if not (os.environ.get("P450_ENTREZ_EMAIL") or os.environ.get("ENTREZ_EMAIL")):
        os.environ["P450_ENTREZ_EMAIL"] = "plantcypdb.seq.recovery@example.com"

    cont = _load_cont()
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    rows = cont._load_csv(SSOT)
    report: dict[str, Any] = {
        "started_at": datetime.now().isoformat(timespec="seconds"),
        "ssot": str(SSOT),
        "n": len(rows),
        "gaps_before": _gap_snapshot(rows),
    }

    if not args.skip_smiles:
        print("==> SMILES enrich (all rows, missing-only)", flush=True)
        report["smiles"] = step_smiles_all(rows, workers=args.workers)
        print(json.dumps(report["smiles"], ensure_ascii=False, indent=2), flush=True)
    else:
        report["smiles"] = {"skipped": True}

    if not args.skip_sequences:
        print("==> Sequence recovery (tiered + API)", flush=True)
        report["sequences"] = step_sequences(
            rows,
            limit=args.seq_limit,
            enable_tier3=not args.no_tier3,
            api_fallback=not args.no_api_seq,
        )
        print(json.dumps(report["sequences"], ensure_ascii=False, indent=2), flush=True)
    else:
        report["sequences"] = {"skipped": True}

    if not args.skip_mass:
        print("==> Mass revalidate + data_tier reassign", flush=True)
        report["mass_tier"] = cont.step_mass_and_tier(rows)
        print(json.dumps(report["mass_tier"], ensure_ascii=False, indent=2), flush=True)
    else:
        report["mass_tier"] = {"skipped": True, "new_or_promoted_data_gold_ids": []}

    if not args.skip_chem:
        print("==> Chemical consistency (ΔFormula + MCS + 四态)", flush=True)
        from reaction_chem_consistency import run_chem_consistency_batch

        rows, chem_stats = run_chem_consistency_batch(rows)
        report["chem_consistency"] = chem_stats
        print(json.dumps(chem_stats, ensure_ascii=False, indent=2), flush=True)
    else:
        report["chem_consistency"] = {"skipped": True}

    if not args.skip_evidence:
        print("==> Evidence span backfill (all tiers)", flush=True)
        report["evidence"] = step_evidence_all(rows, limit=args.evidence_limit)
        print(json.dumps(report["evidence"], ensure_ascii=False, indent=2), flush=True)
    else:
        report["evidence"] = {"skipped": True}

    report["gaps_after"] = _gap_snapshot(rows)

    print("==> Write SSOT", flush=True)
    cont._write_csv(SSOT, rows)
    report["cohort_refreshed"] = cont.refresh_cohort_from_ssot(rows)

    if not args.skip_modular:
        print("==> Modular TSV export", flush=True)
        import importlib.util

        spec = importlib.util.spec_from_file_location(
            "export_modules", REPO / "scripts/export_pcypcatdb_modules.py"
        )
        assert spec and spec.loader
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        modules = mod.build_modules(rows)
        out_dir = REPO / "output/releases/PCYPCatDB_modular"
        for name, fields in mod.MODULE_FIELDS.items():
            mod.write_tsv(out_dir / f"{name}.tsv", fields, modules[name])
        spec2 = importlib.util.spec_from_file_location(
            "enrich_ml", REPO / "scripts/enrich_modular_ml_layer.py"
        )
        assert spec2 and spec2.loader
        ml_mod = importlib.util.module_from_spec(spec2)
        spec2.loader.exec_module(ml_mod)
        report["modular_ml"] = ml_mod.enrich_benchmark(out_dir)
        print(json.dumps(report["modular_ml"], ensure_ascii=False, indent=2), flush=True)
    else:
        report["modular_ml"] = {"skipped": True}

    if not args.skip_xlsx:
        print("==> Export Excel", flush=True)
        new_ids = set(report.get("mass_tier", {}).get("new_or_promoted_data_gold_ids") or [])
        report["xlsx"] = cont.export_xlsx(rows, new_gold_ids=new_ids, xlsx_path=args.xlsx)
        print(json.dumps(report["xlsx"], ensure_ascii=False, indent=2), flush=True)
    else:
        report["xlsx"] = {"skipped": True}

    report["finished_at"] = datetime.now().isoformat(timespec="seconds")
    out_report = REPORT_DIR / "enrich_full_coverage_pipeline.report.json"
    out_report.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Report → {out_report}", flush=True)


if __name__ == "__main__":
    main()
