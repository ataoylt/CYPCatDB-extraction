#!/usr/bin/env python3
"""
Backfill missing substrate/product SMILES on chem_candidates.tsv.

Filters placeholder / non-chemical names, then resolves remaining unique names
via smiles_cascade (PubChem→ChEBI→KEGG→CIR→OPSIN + caches).

Does not write SSOT. Writes:
  - updated chem_candidates (optional in-place or sidecar)
  - unresolved queue for manual / DECIMER follow-up
  - newly dual-structure rows for PCIE expansion

Usage:
  venv/bin/python scripts/backfill_chem_smiles_unresolved.py --dry-run
  venv/bin/python scripts/backfill_chem_smiles_unresolved.py --online
  venv/bin/python scripts/backfill_chem_smiles_unresolved.py --online --limit 200
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

_JUNK_EXACT = {
    "-",
    "—",
    "–",
    "",
    "n/a",
    "na",
    "none",
    "null",
    "unknown",
    "substrate",
    "product",
    "compound",
    "metabolite",
    "metabolites",
    "the substrate",
    "the product",
    "代谢产物",
    "代谢物",
    "氧化产物",
    "解毒代谢产物",
    "解毒产物",
    "文中未报告",
    "文中未报告产物",
    "见正文上下文（未结构化）",
}
_JUNK_RE = re.compile(
    r"(文中未报告|未结构化|未指定|见正文|药物（|除草剂（|推测为|"
    r"^见正文|^未报告|上下文）?$)",
    re.I,
)


def is_junk_name(name: str) -> bool:
    n = (name or "").strip()
    if len(n) < 2:
        return True
    if n.lower() in _JUNK_EXACT or n in _JUNK_EXACT:
        return True
    if _JUNK_RE.search(n):
        return True
    # bare figure numbers / too short numeric tokens
    if re.fullmatch(r"\d{1,3}", n):
        return True
    if re.fullmatch(r"compound\s*\d+", n, re.I):
        return True
    return False


def _norm_key(name: str) -> str:
    return re.sub(r"\s+", " ", (name or "").strip().lower())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--chem",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/chem/chem_candidates.tsv",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/chem/smiles_backfill",
    )
    ap.add_argument("--online", action="store_true", help="Call network cascade for misses")
    ap.add_argument("--dry-run", action="store_true", help="Only build queues, no resolve")
    ap.add_argument("--limit", type=int, default=0, help="Cap unique names to resolve")
    ap.add_argument("--delay", type=float, default=0.12)
    ap.add_argument(
        "--write-chem",
        action="store_true",
        help="Write updated chem_candidates.backfilled.tsv (+ optional replace)",
    )
    ap.add_argument(
        "--replace-chem",
        action="store_true",
        help="Also overwrite --chem after backup (implies --write-chem)",
    )
    args = ap.parse_args()
    if args.replace_chem:
        args.write_chem = True
    args.out_dir.mkdir(parents=True, exist_ok=True)

    with args.chem.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
        fieldnames = list(rows[0].keys()) if rows else []

    before_dual = sum(
        1
        for r in rows
        if (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
    )

    # Collect missing names
    need_counter: Counter[str] = Counter()
    junk_counter: Counter[str] = Counter()
    for r in rows:
        for smi_k, name_k in (
            ("substrate_smiles", "substrate_name"),
            ("product_smiles", "product_name"),
        ):
            if (r.get(smi_k) or "").strip():
                continue
            name = (r.get(name_k) or "").strip()
            if not name:
                continue
            if is_junk_name(name):
                junk_counter[name] += 1
            else:
                need_counter[name] += 1

    todo = sorted(need_counter.keys(), key=lambda n: (-need_counter[n], n.lower()))
    if args.limit and args.limit > 0:
        todo = todo[: args.limit]

    queue_path = args.out_dir / "unresolved_names_queue.tsv"
    with queue_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["name", "occurrences", "junk"])
        for n, c in junk_counter.most_common():
            w.writerow([n, c, "Y"])
        for n in todo:
            w.writerow([n, need_counter[n], "N"])

    report = {
        "chem_rows": len(rows),
        "dual_before": before_dual,
        "unique_missing_resolvable": len(need_counter),
        "unique_missing_junk": len(junk_counter),
        "todo": len(todo),
        "online": args.online,
        "dry_run": args.dry_run,
    }
    print(json.dumps(report, ensure_ascii=False, indent=2), flush=True)
    if args.dry_run:
        (args.out_dir / "backfill_report.json").write_text(
            json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        return

    from bio_enrich import _load_cache, _save_cache
    from smiles_cascade import get_smiles

    cache_path = ROOT / "output/cache/smiles_multi_method.json"
    cache = _load_cache(cache_path) if cache_path.exists() else {}

    resolved: dict[str, dict[str, str]] = {}
    stats = Counter()
    t0 = time.time()

    for i, name in enumerate(todo, 1):
        if not args.online:
            # cache / offline sources only: still call get_smiles but sources limited
            # Prefer reading existing caches via full cascade with short timeout path —
            # get_smiles uses caches first.
            pass
        try:
            sources = None if args.online else ("pubchem", "chebi", "kegg")  # may still hit net
            # For offline-ish: only use what cascade finds quickly; user asked for completion → online
            if not args.online:
                # Skip network: probe multi_method + pubchem caches manually
                from bio_enrich import normalize_compound_name

                hit = None
                for key in (name, normalize_compound_name(name), _norm_key(name)):
                    if key in cache and isinstance(cache[key], dict) and cache[key].get("smiles"):
                        hit = cache[key]
                        break
                pub = _load_cache(ROOT / "output/cache/pubchem_smiles.json")
                if hit is None:
                    for key in (name, normalize_compound_name(name), _norm_key(name)):
                        rec = pub.get(key) or pub.get(key.lower())
                        if isinstance(rec, dict) and (rec.get("smiles_used") or rec.get("smiles")):
                            hit = {
                                "smiles": rec.get("smiles_used") or rec.get("smiles"),
                                "smiles_source": rec.get("smiles_source") or "pubchem_cache",
                            }
                            break
                        if isinstance(rec, str) and rec.strip():
                            hit = {"smiles": rec, "smiles_source": "pubchem_cache"}
                            break
                if hit and hit.get("smiles"):
                    resolved[name] = {
                        "smiles": hit["smiles"],
                        "source": hit.get("smiles_source") or "cache",
                    }
                    stats["hit_cache"] += 1
                else:
                    stats["miss_offline"] += 1
            else:
                rec = get_smiles(
                    name,
                    cache=cache,
                    delay_sec=args.delay,
                    use_pubchem_synonyms=True,
                )
                smi = (rec.get("smiles_used") or rec.get("smiles") or "").strip()
                if smi:
                    resolved[name] = {
                        "smiles": smi,
                        "source": rec.get("smiles_source") or "cascade",
                    }
                    stats[f"hit_{(rec.get('smiles_source') or 'cascade').split('+')[0]}"] += 1
                else:
                    stats["miss_online"] += 1
        except Exception as exc:
            stats["error"] += 1
            resolved[name] = {"smiles": "", "source": f"error:{type(exc).__name__}"}

        if i % 50 == 0 or i == len(todo):
            _save_cache(cache_path, cache)
            print(
                f"  [{i}/{len(todo)}] resolved={sum(1 for v in resolved.values() if v.get('smiles'))} "
                f"{dict(stats)} ({time.time()-t0:.0f}s)",
                flush=True,
            )

    _save_cache(cache_path, cache)

    # Apply to rows
    updated_sub = updated_prod = 0
    newly_dual_rows: list[dict[str, str]] = []
    for r in rows:
        was_dual = bool(
            (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
        )
        for smi_k, name_k, method_k, side in (
            ("substrate_smiles", "substrate_name", "substrate_match_method", "sub"),
            ("product_smiles", "product_name", "product_match_method", "prod"),
        ):
            if (r.get(smi_k) or "").strip():
                continue
            name = (r.get(name_k) or "").strip()
            hit = resolved.get(name)
            if not hit or not hit.get("smiles"):
                continue
            r[smi_k] = hit["smiles"]
            if method_k in r:
                r[method_k] = f"backfill:{hit.get('source') or 'cascade'}"
            if side == "sub":
                updated_sub += 1
            else:
                updated_prod += 1
        now_dual = bool(
            (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
        )
        if now_dual and not was_dual:
            newly_dual_rows.append(dict(r))

    after_dual = sum(
        1
        for r in rows
        if (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
    )

    # Still missing (resolvable names that failed)
    still: list[dict[str, str]] = []
    for name, occ in need_counter.most_common():
        hit = resolved.get(name)
        if not hit or not hit.get("smiles"):
            still.append(
                {
                    "name": name,
                    "occurrences": str(occ),
                    "source_tried": (hit or {}).get("source") or "",
                }
            )

    still_path = args.out_dir / "still_unresolved_after_backfill.tsv"
    with still_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["name", "occurrences", "source_tried"], delimiter="\t")
        w.writeheader()
        w.writerows(still)

    new_dual_path = args.out_dir / "newly_dual_after_backfill.tsv"
    if newly_dual_rows:
        cols = list(newly_dual_rows[0].keys())
        with new_dual_path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(newly_dual_rows)
    else:
        new_dual_path.write_text("", encoding="utf-8")

    if args.write_chem:
        out_chem = args.out_dir / "chem_candidates.backfilled.tsv"
        with out_chem.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        if args.replace_chem:
            bak = args.chem.with_suffix(args.chem.suffix + ".pre_smiles_backfill.bak")
            if not bak.exists():
                bak.write_bytes(args.chem.read_bytes())
            with args.chem.open("w", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
                w.writeheader()
                w.writerows(rows)
            print(f"replaced {args.chem} (backup {bak})", flush=True)

    report.update(
        {
            "resolved_names": sum(1 for v in resolved.values() if v.get("smiles")),
            "stats": dict(stats),
            "updated_substrate_cells": updated_sub,
            "updated_product_cells": updated_prod,
            "dual_after": after_dual,
            "dual_gained": after_dual - before_dual,
            "newly_dual_rows": len(newly_dual_rows),
            "still_unresolved": len(still),
            "seconds": round(time.time() - t0, 1),
            "outputs": {
                "queue": str(queue_path.relative_to(ROOT)),
                "still": str(still_path.relative_to(ROOT)),
                "newly_dual": str(new_dual_path.relative_to(ROOT)),
            },
        }
    )
    (args.out_dir / "backfill_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    summary = f"""# SMILES backfill summary

| Metric | N |
|--------|---|
| chem rows | {len(rows)} |
| dual before | {before_dual} |
| dual after | {after_dual} |
| dual gained | {after_dual - before_dual} |
| resolvable names todo | {len(todo)} |
| names resolved | {report['resolved_names']} |
| still unresolved | {len(still)} |
| newly dual rows | {len(newly_dual_rows)} |

Online: {args.online} · {report['seconds']}s
"""
    (args.out_dir / "backfill_summary.md").write_text(summary, encoding="utf-8")
    print(summary, flush=True)


if __name__ == "__main__":
    main()
