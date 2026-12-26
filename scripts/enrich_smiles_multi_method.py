#!/usr/bin/env python3
"""
多方法 SMILES 补全 / 校验（PubChem 同义词 → ChEBI → KEGG → CIR → OPSIN → DECIMER）。

默认对 PUB-v2 cohort 中：
  - 无 SMILES，或
  - 来源为空 / 仅 cir，或
  - 名称像 Compound N
做增强解析，写回 cohort 并重建 release 表。
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))


def _load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = list(rows[0].keys())
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _is_non_gold(row: dict[str, str]) -> bool:
    tier = (row.get("gold_tier") or "").strip().lower()
    if tier:
        return tier != "gold"
    # PUB-v2 freeze field (if present)
    g = (row.get("gold_sequence_eligible") or "").strip().upper()
    if g:
        return g != "Y"
    return True


def _needs_refresh(
    name: str,
    smiles: str,
    source: str,
    *,
    force: bool,
    missing_only: bool,
) -> bool:
    from decimer_smiles import looks_like_figure_only_name

    if force:
        return bool(name)
    if not name:
        return False
    if name.strip().lower() in {"-", "na", "n/a", "unknown", "none", "null"}:
        return False
    if not (smiles or "").strip():
        return True
    if missing_only:
        return False
    src = (source or "").strip().lower().split("+")[0]
    if not src or src in {"cache", "unknown", "miss"}:
        return True
    # 弱来源：可用 PubChem 同义词 / ChEBI / KEGG 升级
    if src in {"cir", "opsin"}:
        return True
    if looks_like_figure_only_name(name):
        return True
    return False


def enrich_cohort(
    cohort: list[dict[str, str]],
    *,
    force: bool = False,
    limit: int = 0,
    try_decimer: bool = True,
    non_gold_only: bool = False,
    missing_only: bool = False,
    workers: int = 1,
    sources: tuple[str, ...] | None = None,
    use_pubchem_synonyms: bool = True,
    delay_sec: float = 0.15,
) -> dict[str, Any]:
    from concurrent.futures import ThreadPoolExecutor, as_completed

    from bio_enrich import _load_cache, _save_cache, normalize_compound_name
    from decimer_smiles import looks_like_figure_only_name, resolve_figure_only_compound
    from smiles_cascade import get_smiles

    cache_path = REPO / "output" / "cache" / "smiles_multi_method.json"
    cache = _load_cache(cache_path)
    stats: dict[str, Any] = {
        "queries": 0,
        "updated_sub": 0,
        "updated_prod": 0,
        "by_source": Counter(),
        "miss": 0,
        "decimer_attempts": 0,
        "rows_in_scope": 0,
        "non_gold_only": non_gold_only,
        "missing_only": missing_only,
        "workers": workers,
        "sources": list(sources) if sources else None,
    }

    scope = [r for r in cohort if (not non_gold_only) or _is_non_gold(r)]
    stats["rows_in_scope"] = len(scope)

    # unique names that need work
    todo: list[tuple[str, str]] = []  # (normalized_name, role hint)
    seen: set[str] = set()
    for row in scope:
        for role, nk, sk, src_k in (
            ("sub", "底物", "substrate_smiles", "substrate_smiles_source"),
            ("prod", "产物", "product_smiles", "product_smiles_source"),
        ):
            name = normalize_compound_name(row.get(nk)) or (row.get(nk) or "").strip()
            if not name:
                continue
            if not _needs_refresh(
                name,
                row.get(sk) or "",
                row.get(src_k) or "",
                force=force,
                missing_only=missing_only,
            ):
                continue
            key = name.lower()
            if key in seen:
                continue
            seen.add(key)
            todo.append((name, role))
    if limit > 0:
        todo = todo[:limit]

    src_label = ",".join(sources) if sources else "default"
    print(
        f"Multi-method SMILES targets: {len(todo)} "
        f"(scope_rows={len(scope)} non_gold_only={non_gold_only} "
        f"missing_only={missing_only} workers={workers} sources={src_label})",
        flush=True,
    )
    resolved: dict[str, dict[str, str]] = {}

    def _one(name: str) -> tuple[str, dict[str, str]]:
        # Per-call cache=None for thread safety; merge into shared cache after.
        rec = get_smiles(
            name,
            cache=None,
            delay_sec=delay_sec,
            sources=sources,
            use_pubchem_synonyms=use_pubchem_synonyms,
        )
        if not rec.get("smiles_used") and try_decimer and looks_like_figure_only_name(name):
            drec = resolve_figure_only_compound(name, repo_root=REPO)
            if drec.get("smiles_used"):
                rec = drec
        return name, rec

    # Warm from existing shared cache first (skip network only for positive hits)
    pending: list[str] = []
    for name, _role in todo:
        key = name.lower()
        cached = cache.get(key) if (not force) else None
        if isinstance(cached, dict) and cached.get("smiles_used"):
            rec = {k: v for k, v in cached.items() if k != "_negative"}
            stats["queries"] += 1
            resolved[key] = rec
            src = (rec.get("smiles_source") or "hit").lower()
            stats["by_source"][src] = stats["by_source"].get(src, 0) + 1
        else:
            pending.append(name)

    print(f"  cache hits: {len(todo) - len(pending)}; network pending: {len(pending)}", flush=True)

    done = len(todo) - len(pending)
    workers = max(1, int(workers))

    def _consume(name: str, rec: dict[str, str]) -> None:
        nonlocal done
        stats["queries"] += 1
        done += 1
        key = name.lower()
        cache[key] = rec if rec.get("smiles_used") else {**rec, "_negative": True}
        if rec.get("smiles_used"):
            resolved[key] = rec
            src = (rec.get("smiles_source") or "hit").lower()
            stats["by_source"][src] = stats["by_source"].get(src, 0) + 1
        else:
            stats["miss"] += 1
        if done % 10 == 0 or done == len(todo):
            _save_cache(cache_path, cache)
            print(
                f"  [{done}/{len(todo)}] hit={len(resolved)} miss={stats['miss']} "
                f"sources={dict(stats['by_source'])}",
                flush=True,
            )

    if pending and workers == 1:
        for name in pending:
            _consume(*_one(name))
    elif pending:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = {pool.submit(_one, name): name for name in pending}
            for fut in as_completed(futs):
                name, rec = fut.result()
                _consume(name, rec)

    _save_cache(cache_path, cache)

    # Write-back only into scoped rows (and never overwrite existing SMILES when missing_only)
    for row in scope:
        pmid = (row.get("PubMed_ID") or "").strip()
        for role, nk, sk, iso_k, src_k in (
            ("sub", "底物", "substrate_smiles", "substrate_smiles_isomeric", "substrate_smiles_source"),
            ("prod", "产物", "product_smiles", "product_smiles_isomeric", "product_smiles_source"),
        ):
            name = normalize_compound_name(row.get(nk)) or (row.get(nk) or "").strip()
            if not name:
                continue
            rec = resolved.get(name.lower())
            if not rec or not rec.get("smiles_used"):
                # optional per-row DECIMER with pmid
                if try_decimer and looks_like_figure_only_name(name) and not (row.get(sk) or "").strip():
                    drec = resolve_figure_only_compound(name, repo_root=REPO, pmid=pmid)
                    if drec.get("smiles_used"):
                        rec = drec
                    else:
                        continue
                else:
                    continue
            used = rec["smiles_used"]
            old = (row.get(sk) or "").strip()
            src = (rec.get("smiles_source") or "").strip()
            if missing_only and old:
                continue
            if not old or force or not (row.get(src_k) or "").strip():
                row[sk] = used
                row[iso_k] = rec.get("isomeric_smiles") or used
                row[src_k] = src
                if role == "sub":
                    stats["updated_sub"] += 1
                else:
                    stats["updated_prod"] += 1
            elif (not missing_only) and src and src.split("+")[0] in {"chebi", "kegg", "pubchem"} and (
                row.get(src_k) or ""
            ).lower() in {"cir", "opsin", "cache"}:
                # upgrade weaker sources when multi-method finds stronger DB hit
                row[sk] = used
                row[iso_k] = rec.get("isomeric_smiles") or used
                row[src_k] = src
                if role == "sub":
                    stats["updated_sub"] += 1
                else:
                    stats["updated_prod"] += 1

    stats["by_source"] = dict(stats["by_source"])
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cohort",
        type=Path,
        default=REPO / "output/provenance/cohorts/PCYPCatDB-PUB-v2.csv",
    )
    ap.add_argument(
        "--ssot",
        action="store_true",
        help="Use full SSOT (PCYPCatDB_provenance_v3.csv) instead of --cohort",
    )
    ap.add_argument(
        "--input",
        type=Path,
        default=None,
        help="Explicit input CSV (overrides --cohort/--ssot)",
    )
    ap.add_argument("--force", action="store_true", help="Re-resolve all compound names")
    ap.add_argument(
        "--missing-only",
        action="store_true",
        help="Only fill empty substrate/product SMILES (do not upgrade weak sources)",
    )
    ap.add_argument(
        "--non-gold-only",
        action="store_true",
        help="Only process rows with gold_tier!=gold (or gold_sequence_eligible!=Y)",
    )
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--no-decimer", action="store_true")
    ap.add_argument(
        "--workers",
        type=int,
        default=6,
        help="Parallel compound lookups (default 6)",
    )
    ap.add_argument(
        "--sources",
        type=str,
        default="pubchem,chebi,kegg,opsin",
        help="Comma cascade sources (default skips slow CIR)",
    )
    ap.add_argument("--include-cir", action="store_true", help="Append CIR to cascade")
    ap.add_argument("--no-synonyms", action="store_true", help="Disable PubChem synonym pass")
    ap.add_argument("--delay", type=float, default=0.1)
    ap.add_argument("--write-cohort", action="store_true", help="Write back to the input CSV")
    ap.add_argument("--rebuild-release", action="store_true")
    ap.add_argument("--smoke", action="store_true", help="Quick demo on a few hard names")
    args = ap.parse_args()

    if args.smoke:
        from smiles_cascade import fetch_pubchem_synonyms, get_smiles

        demos = [
            "5-deoxystrigol",
            "5DS",
            "p-coumaric acid",
            "phenylacetaldoxime",
            "carlactonoic acid",
            "CLA",
        ]
        for name in demos:
            syns = fetch_pubchem_synonyms(name, limit=5)
            rec = get_smiles(name, use_pubchem_synonyms=True)
            print(
                f"{name!r:30} → src={rec.get('smiles_source')!r:20} "
                f"syn={rec.get('synonym_resolved')!r} "
                f"smi={(rec.get('smiles_used') or '')[:50]!r} "
                f"pubchem_syns={syns[:3]}"
            )
        return

    if args.input:
        in_path = args.input
    elif args.ssot:
        in_path = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
    else:
        in_path = args.cohort

    cohort = _load_csv(in_path)
    srcs = [s.strip().lower() for s in (args.sources or "").split(",") if s.strip()]
    if args.include_cir and "cir" not in srcs:
        srcs.append("cir")
    stats = enrich_cohort(
        cohort,
        force=args.force,
        limit=args.limit,
        try_decimer=not args.no_decimer,
        non_gold_only=args.non_gold_only,
        missing_only=args.missing_only,
        workers=args.workers,
        sources=tuple(srcs) if srcs else None,
        use_pubchem_synonyms=not args.no_synonyms,
        delay_sec=args.delay,
    )
    report = {"input": str(in_path), "n": len(cohort), **stats}
    tag = "ssot_nongold_missing" if (args.ssot or args.non_gold_only) else "multi_method"
    out = REPO / f"output/provenance/releases/smiles_{tag}.report.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))

    if args.write_cohort:
        _write_csv(in_path, cohort)
        print(f"Wrote → {in_path}")

    # Rebuild PUB-v2 release only when the input is the PUB-v2 cohort
    if args.rebuild_release and args.write_cohort and in_path.name.startswith("PCYPCatDB-PUB-v2"):
        sys.path.insert(0, str(REPO / "scripts"))
        from export_pubv2_release_table import enrich_literature, row_to_release

        lit = enrich_literature(
            sorted({(r.get("PubMed_ID") or "").strip() for r in cohort if (r.get("PubMed_ID") or "").strip()}),
            cache_path=REPO / "output/provenance/releases/pmid_literature_cache.json",
            manifest_path=REPO / "output/literature_bulk_manifest.csv",
            fetch=False,
        )
        out_rows = [row_to_release(r, lit.get((r.get("PubMed_ID") or "").strip(), {})) for r in cohort]
        rel = REPO / "output/provenance/releases/PCYPCatDB-PUB-v2_release_table.csv"
        cols = list(out_rows[0].keys())
        with rel.open("w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(out_rows)
        mirror = Path("/Users/yangliantao/Desktop/程序设计报告/data/releases/PCYPCatDB-PUB-v2_release_table.csv")
        if mirror.parent.is_dir():
            import shutil

            shutil.copy2(rel, mirror)
        print(f"Release → {rel}")


if __name__ == "__main__":
    main()
