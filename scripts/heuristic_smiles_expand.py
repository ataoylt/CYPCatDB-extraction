#!/usr/bin/env python3
"""
Heuristic + synonym-table SMILES expansion for chem_candidates.

Rules:
  1) Synonym table (config/compound_synonyms.tsv) → real SMILES only
  2) Strip trailing (ABBR) and retry abbr / full form
  3) Pattern "hydroxylated X" / "mono-hydroxylated X":
       - try PubChem queries: hydroxy-X, X-OH, N-hydroxy-X, ...
       - if only parent X resolves → write PROXY (parent SMILES), do NOT
         put parent into product_smiles (avoids poisoning PCIE)
  4) O-glucuronide / demethylated patterns: try named variants; else proxy

Outputs:
  - updated chem_candidates (optional replace)
  - proxy annotations TSV
  - newly dual rows (real SMILES only)
  - report JSON

Usage:
  venv/bin/python scripts/heuristic_smiles_expand.py
  venv/bin/python scripts/heuristic_smiles_expand.py --replace-chem
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

_HYDROXYLATED = re.compile(
    r"(?i)^(mono-|di-|tri-)?hydroxylated\s+(.+)$"
)
_HYDROXY_PREFIX = re.compile(
    r"(?i)^(\d+[\'′]?-)?hydroxy[- ]?(.+)$"
)
_GLUCURONIDE = re.compile(r"(?i)^(.+?)[\s\-]?O?-?glucuronide$")
_DEMETHYLATED = re.compile(r"(?i)^(N-)?demethylated\s+(.+)$")
_PAREN_ABBR = re.compile(r"^(?P<main>.+?)\s*\((?P<abbr>[^)]+)\)\s*$")
_OXIDIZED = re.compile(r"(?i)^oxidized\s+(.+)$")


def load_synonyms(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    if not path.exists():
        return out
    with path.open(encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            alias, canon = parts[0].strip(), parts[1].strip()
            if alias and canon:
                out[alias] = canon
                out[alias.lower()] = canon
    return out


def candidate_queries(name: str, synonyms: dict[str, str]) -> list[tuple[str, str]]:
    """Return (query, reason) list, de-duplicated, best-first."""
    n = (name or "").strip()
    if not n:
        return []
    seen: set[str] = set()
    out: list[tuple[str, str]] = []

    def add(q: str, reason: str) -> None:
        q = (q or "").strip()
        if not q or q.lower() in seen:
            return
        # skip empty-mapped non-molecules
        seen.add(q.lower())
        out.append((q, reason))

    # 1) synonym table
    if n in synonyms:
        add(synonyms[n], "synonym")
    elif n.lower() in synonyms:
        add(synonyms[n.lower()], "synonym")

    add(n, "raw")

    m = _PAREN_ABBR.match(n)
    if m:
        add(m.group("main").strip(), "strip_abbr")
        add(m.group("abbr").strip(), "abbr_only")
        # synonym on parts
        for part, tag in ((m.group("main"), "syn_main"), (m.group("abbr"), "syn_abbr")):
            p = part.strip()
            if p in synonyms:
                add(synonyms[p], tag)
            elif p.lower() in synonyms:
                add(synonyms[p.lower()], tag)

    mh = _HYDROXYLATED.match(n)
    if mh:
        parent = mh.group(2).strip()
        add(f"hydroxy-{parent}", "hydroxylated_variant")
        add(f"hydroxy{parent}", "hydroxylated_variant")
        add(f"{parent}-OH", "hydroxylated_variant")
        add(f"N-hydroxy-{parent}", "hydroxylated_variant")
        add(f"4-hydroxy-{parent}", "hydroxylated_variant")
        add(parent, "hydroxylated_parent")
        if parent in synonyms:
            add(synonyms[parent], "hydroxylated_parent_syn")

    mh2 = _HYDROXY_PREFIX.match(n)
    if mh2 and not mh:
        # already a hydroxy-named compound; also try without space issues
        add(n.replace(" ", ""), "hydroxy_compact")
        add(n.replace("-", " "), "hydroxy_space")

    mg = _GLUCURONIDE.match(n)
    if mg:
        parent = mg.group(1).strip()
        add(f"{parent} glucuronide", "glucuronide_variant")
        add(f"{parent} O-glucuronide", "glucuronide_variant")
        add(parent, "glucuronide_parent")

    md = _DEMETHYLATED.match(n)
    if md:
        parent = md.group(2).strip()
        add(f"nor{parent}", "demethyl_variant")
        add(f"N-desmethyl-{parent}", "demethyl_variant")
        add(f"desmethyl-{parent}", "demethyl_variant")
        add(parent, "demethyl_parent")

    mo = _OXIDIZED.match(n)
    if mo:
        parent = mo.group(1).strip()
        add(f"dehydro{parent}", "oxidized_variant")
        add(f"oxo-{parent}", "oxidized_variant")
        add(parent, "oxidized_parent")

    return out


def resolve_name(
    name: str,
    synonyms: dict[str, str],
    cache: dict,
    *,
    delay: float,
) -> dict:
    from bio_enrich import get_compound_from_pubchem

    queries = candidate_queries(name, synonyms)
    parent_hit: dict | None = None
    for query, reason in queries:
        # synonym table may map to empty (= non-molecule)
        if not query:
            continue
        try:
            rec = get_compound_from_pubchem(query, cache=cache, delay_sec=delay)
        except Exception as exc:
            continue
        smi = (rec.get("smiles_used") or rec.get("smiles") or "").strip()
        if not smi:
            continue
        src = rec.get("smiles_source") or "pubchem"
        # Parent-only hits for metabolite patterns → proxy, not real product SMILES
        if reason.endswith("_parent") or reason.endswith("_parent_syn"):
            if parent_hit is None:
                parent_hit = {
                    "parent_name": query,
                    "parent_smiles": smi,
                    "proxy_kind": reason,
                    "source": src,
                }
            continue
        return {
            "ok": True,
            "smiles": smi,
            "source": f"heuristic:{reason}:{src}",
            "query": query,
            "proxy": False,
        }

    if parent_hit:
        return {
            "ok": True,
            "smiles": "",
            "source": f"proxy:{parent_hit['proxy_kind']}:{parent_hit['source']}",
            "query": parent_hit["parent_name"],
            "proxy": True,
            "parent_name": parent_hit["parent_name"],
            "parent_smiles": parent_hit["parent_smiles"],
            "proxy_kind": parent_hit["proxy_kind"],
        }
    return {"ok": False, "smiles": "", "source": "miss", "proxy": False}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--chem",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/chem/chem_candidates.tsv",
    )
    ap.add_argument(
        "--synonyms",
        type=Path,
        default=ROOT / "config/compound_synonyms.tsv",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/chem/heuristic_expand",
    )
    ap.add_argument("--delay", type=float, default=0.05)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--replace-chem", action="store_true")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    from bio_enrich import _load_cache, _save_cache

    synonyms = load_synonyms(args.synonyms)
    print(f"synonyms loaded: {len(synonyms)}", flush=True)

    with args.chem.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
        fields = list(rows[0].keys())

    # Ensure proxy columns exist on chem rows (additive)
    for col in (
        "structure_proxy_kind",
        "structure_proxy_parent_name",
        "structure_proxy_parent_smiles",
        "structure_proxy_side",
    ):
        if col not in fields:
            fields.append(col)

    before_dual = sum(
        1
        for r in rows
        if (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
    )

    # Unique missing names
    need: list[str] = []
    seen: set[str] = set()
    for r in rows:
        for sk, nk in (
            ("substrate_smiles", "substrate_name"),
            ("product_smiles", "product_name"),
        ):
            if (r.get(sk) or "").strip():
                continue
            name = (r.get(nk) or "").strip()
            if not name or name in seen:
                continue
            # skip obvious placeholders
            if any(x in name for x in ("文中未报告", "未指定", "未结构化", "见正文")):
                continue
            if name in {"-", "代谢产物", "代谢物", "氧化产物"}:
                continue
            seen.add(name)
            need.append(name)

    if args.limit:
        need = need[: args.limit]
    print(f"unique missing names to try: {len(need)}", flush=True)

    cache = _load_cache(ROOT / "output/cache/pubchem_smiles.json")
    resolved: dict[str, dict] = {}
    stats: Counter = Counter()
    t0 = time.time()

    def work(name: str) -> tuple[str, dict]:
        return name, resolve_name(name, synonyms, cache, delay=args.delay)

    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as ex:
        futs = [ex.submit(work, n) for n in need]
        for i, fut in enumerate(as_completed(futs), 1):
            name, rec = fut.result()
            resolved[name] = rec
            if rec.get("ok") and not rec.get("proxy") and rec.get("smiles"):
                stats["real_hit"] += 1
            elif rec.get("proxy"):
                stats["proxy_hit"] += 1
            else:
                stats["miss"] += 1
            if i % 100 == 0 or i == len(need):
                print(
                    f"  [{i}/{len(need)}] real={stats['real_hit']} proxy={stats['proxy_hit']} "
                    f"miss={stats['miss']} ({time.time()-t0:.0f}s)",
                    flush=True,
                )

    _save_cache(ROOT / "output/cache/pubchem_smiles.json", cache)

    newly_dual: list[dict] = []
    proxy_rows: list[dict] = []
    upd_real = Counter()

    for r in rows:
        was_dual = bool(
            (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
        )
        for sk, nk, mk, side in (
            ("substrate_smiles", "substrate_name", "substrate_match_method", "substrate"),
            ("product_smiles", "product_name", "product_match_method", "product"),
        ):
            if (r.get(sk) or "").strip():
                continue
            name = (r.get(nk) or "").strip()
            rec = resolved.get(name)
            if not rec or not rec.get("ok"):
                continue
            if rec.get("proxy"):
                r["structure_proxy_kind"] = rec.get("proxy_kind") or "parent"
                r["structure_proxy_parent_name"] = rec.get("parent_name") or ""
                r["structure_proxy_parent_smiles"] = rec.get("parent_smiles") or ""
                r["structure_proxy_side"] = side
                proxy_rows.append(
                    {
                        "candidate_id": r.get("candidate_id") or "",
                        "pmid": r.get("pmid") or "",
                        "side": side,
                        "name": name,
                        "proxy_kind": rec.get("proxy_kind") or "",
                        "parent_name": rec.get("parent_name") or "",
                        "parent_smiles": rec.get("parent_smiles") or "",
                        "source": rec.get("source") or "",
                        "reaction_type": r.get("reaction_type") or "",
                    }
                )
                continue
            # real SMILES
            r[sk] = rec["smiles"]
            if mk in r:
                r[mk] = rec.get("source") or "heuristic"
            upd_real[side] += 1

        now_dual = bool(
            (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
        )
        if now_dual and not was_dual:
            newly_dual.append(dict(r))

    after_dual = sum(
        1
        for r in rows
        if (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
    )

    # write outputs
    out_chem = args.out_dir / "chem_candidates.heuristic.tsv"
    with out_chem.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    if args.replace_chem:
        bak = args.chem.with_suffix(args.chem.suffix + ".pre_heuristic.bak")
        if not bak.exists():
            bak.write_bytes(args.chem.read_bytes())
        with args.chem.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        print(f"replaced {args.chem} (backup {bak.name})", flush=True)

    proxy_path = args.out_dir / "structure_proxy_annotations.tsv"
    with proxy_path.open("w", encoding="utf-8", newline="") as f:
        cols = [
            "candidate_id",
            "pmid",
            "side",
            "name",
            "proxy_kind",
            "parent_name",
            "parent_smiles",
            "source",
            "reaction_type",
        ]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(proxy_rows)

    new_dual_path = args.out_dir / "newly_dual_heuristic.tsv"
    if newly_dual:
        with new_dual_path.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(
                f, fieldnames=list(newly_dual[0].keys()), delimiter="\t", extrasaction="ignore"
            )
            w.writeheader()
            w.writerows(newly_dual)

    # resolved name table
    name_path = args.out_dir / "name_resolution_heuristic.tsv"
    with name_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "name",
                "ok",
                "proxy",
                "smiles",
                "parent_smiles",
                "source",
                "query",
                "proxy_kind",
            ],
            delimiter="\t",
        )
        w.writeheader()
        for name, rec in sorted(resolved.items()):
            w.writerow(
                {
                    "name": name,
                    "ok": "Y" if rec.get("ok") else "N",
                    "proxy": "Y" if rec.get("proxy") else "N",
                    "smiles": rec.get("smiles") or "",
                    "parent_smiles": rec.get("parent_smiles") or "",
                    "source": rec.get("source") or "",
                    "query": rec.get("query") or "",
                    "proxy_kind": rec.get("proxy_kind") or "",
                }
            )

    report = {
        "synonyms": len(synonyms),
        "names_tried": len(need),
        "stats": dict(stats),
        "updated_real_cells": dict(upd_real),
        "dual_before": before_dual,
        "dual_after": after_dual,
        "dual_gained": after_dual - before_dual,
        "newly_dual_rows": len(newly_dual),
        "proxy_annotations": len(proxy_rows),
        "seconds": round(time.time() - t0, 1),
        "policy": {
            "parent_smiles_written_to_product_smiles": False,
            "proxy_fields": [
                "structure_proxy_kind",
                "structure_proxy_parent_name",
                "structure_proxy_parent_smiles",
            ],
        },
    }
    (args.out_dir / "heuristic_expand_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    summary = f"""# Heuristic + synonym SMILES expansion

| Metric | N |
|--------|---|
| names tried | {len(need)} |
| real structure hits | {stats.get('real_hit', 0)} |
| proxy (parent only) | {stats.get('proxy_hit', 0)} |
| miss | {stats.get('miss', 0)} |
| dual before → after | {before_dual} → {after_dual} (**+{after_dual - before_dual}**) |
| newly dual rows | {len(newly_dual)} |
| proxy annotations | {len(proxy_rows)} |

Policy: parent SMILES never copied into `product_smiles` (PCIE-safe).
"""
    (args.out_dir / "heuristic_expand_summary.md").write_text(summary, encoding="utf-8")
    print(summary, flush=True)
    print(json.dumps(report, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
