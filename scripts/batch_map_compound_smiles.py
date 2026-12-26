#!/usr/bin/env python3
"""Batch-map substrate/product names to canonical SMILES.

Resolution order: local caches → PubChem PUG REST → OPSIN (plus ChEBI for NP
intermediates). Names that remain unresolved are marked Pending for ChemDraw.

Writes SMILES columns onto the gold and knowledge-base tables, a name dictionary,
and a ChemDraw pending queue.
"""

from __future__ import annotations

import csv
import json
import sys
import time
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from bio_enrich import _load_cache, _save_cache, normalize_compound_name  # noqa: E402
from compound_chem_enrich import enrich_compound_from_smiles  # noqa: E402
from scripts.backfill_chem_smiles_unresolved import is_junk_name  # noqa: E402

GOLD = REPO / "output" / "cyp_biosynthesis_reactions.csv"
KB = REPO / "output" / "cyp_knowledge_base.csv"
DICT_OUT = REPO / "output" / "np_biosynth" / "compound_smiles_dictionary.csv"
PENDING = REPO / "output" / "np_biosynth" / "chemdraw_pending_intermediates.csv"
REPORT = REPO / "output" / "np_biosynth" / "compound_smiles_map_report.json"
PROGRESS = REPO / "output" / "cache" / "compound_name_smiles.json"

SMILES_COLS = [
    "substrate_smiles",
    "product_smiles",
    "substrate_smiles_source",
    "product_smiles_source",
    "substrate_structure_status",
    "product_structure_status",
    "pair_structure_status",
]


def _fast_get(url: str, *, timeout: float = 5.0) -> tuple[int, str]:
    import ssl
    import urllib.error
    import urllib.request

    ctx = ssl.create_default_context()
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "plant_cyp450_crew/smiles-batch", "Accept": "*/*"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=ctx) as resp:
            return resp.status, resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        return e.code, ""
    except Exception:
        return -1, ""


def _pubchem_name(name: str) -> str:
    import urllib.parse

    enc = urllib.parse.quote(name, safe="")
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{enc}/property/IsomericSMILES,CanonicalSMILES/JSON"
    )
    status, body = _fast_get(url)
    if status != 200 or not body:
        return ""
    try:
        props = json.loads(body).get("PropertyTable", {}).get("Properties") or []
        p0 = props[0]
        return str(p0.get("IsomericSMILES") or p0.get("CanonicalSMILES") or "").strip()
    except Exception:
        return ""


def _opsin_name(name: str) -> str:
    import urllib.parse

    enc = urllib.parse.quote(name, safe="")
    status, body = _fast_get(f"https://opsin.ch.cam.ac.uk/opsin/{enc}.smi", timeout=10.0)
    if status != 200:
        return ""
    smi = (body or "").strip().splitlines()[0].strip().strip("\"'")
    if "OPSIN has failed" in smi or "Page not found" in smi:
        return ""
    return smi


def _canon(smi: str) -> str:
    if not (smi or "").strip():
        return ""
    info = enrich_compound_from_smiles(smi)
    return (info.get("canonical_smiles") or smi or "").strip()


def _lookup_caches(name: str, caches: list[dict]) -> dict[str, str] | None:
    keys = []
    n = (name or "").strip()
    if n:
        keys.append(n)
        keys.append(n.lower())
    q = normalize_compound_name(n) or ""
    if q:
        keys.extend([q, q.lower()])
    seen: set[str] = set()
    for key in keys:
        if not key or key in seen:
            continue
        seen.add(key)
        for cache in caches:
            rec = cache.get(key)
            if rec is None:
                rec = cache.get(key.lower()) if isinstance(key, str) else None
            if isinstance(rec, str) and rec.strip():
                return {"smiles": rec.strip(), "source": "cache"}
            if isinstance(rec, dict):
                smi = (
                    rec.get("smiles_used")
                    or rec.get("canonical_smiles")
                    or rec.get("isomeric_smiles")
                    or rec.get("smiles")
                    or ""
                ).strip()
                if rec.get("_negative"):
                    return {"smiles": "", "source": "negative_cache"}
                if smi:
                    return {
                        "smiles": smi,
                        "source": rec.get("smiles_source") or "cache",
                    }
    return None


def _status_for(name: str, hit: dict[str, str] | None) -> str:
    if not (name or "").strip():
        return "empty"
    if is_junk_name(name):
        return "junk"
    if hit and hit.get("smiles"):
        return "resolved"
    return "pending"


def _pair_status(ss: str, ps: str, sub_name: str, prod_name: str) -> str:
    if not sub_name.strip() or not prod_name.strip():
        return "incomplete_esp"
    if ss == "resolved" and ps == "resolved":
        return "both_resolved"
    if "pending" in (ss, ps):
        return "pending_chemdraw"
    if "junk" in (ss, ps):
        return "junk_name"
    return "partial"


def resolve_names(names: list[str], *, online: bool, delay: float) -> dict[str, dict[str, str]]:
    pub = _load_cache(REPO / "output/cache/pubchem_smiles.json")
    multi = _load_cache(REPO / "output/cache/smiles_multi_method.json")
    progress = _load_cache(PROGRESS) if PROGRESS.is_file() else {}
    caches = [progress, pub, multi]
    out: dict[str, dict[str, str]] = {}
    stats: Counter[str] = Counter()
    t0 = time.time()
    todo_online: list[str] = []

    for name in names:
        if is_junk_name(name):
            out[name] = {"smiles": "", "source": "junk", "status": "junk"}
            stats["junk"] += 1
            continue
        hit = _lookup_caches(name, caches)
        if hit and hit.get("smiles"):
            smi = _canon(hit["smiles"])
            out[name] = {"smiles": smi, "source": hit["source"], "status": "resolved"}
            stats["cache"] += 1
            continue
        if hit and hit.get("source") == "negative_cache":
            out[name] = {"smiles": "", "source": "negative_cache", "status": "pending"}
            stats["pending_cached"] += 1
            continue
        todo_online.append(name)

    print(
        f"unique {len(names)}; cache/junk {len(names) - len(todo_online)}; online {len(todo_online)}",
        flush=True,
    )
    if not online:
        for name in todo_online:
            out[name] = {"smiles": "", "source": "", "status": "pending"}
            stats["pending_offline"] += 1
        return out

    from concurrent.futures import ThreadPoolExecutor, as_completed

    def _online_one(name: str) -> tuple[str, str, str]:
        smi = _pubchem_name(name)
        src = "pubchem" if smi else ""
        if not smi and (
            name.count("-") >= 2 or re.search(r"\d-[A-Za-z]", name) or "acid" in name.lower()
        ):
            smi = _opsin_name(name)
            src = "opsin" if smi else ""
        return name, smi, src

    done = 0
    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(_online_one, n) for n in todo_online]
        for fut in as_completed(futs):
            done += 1
            name, smi_raw, src = fut.result()
            try:
                smi = _canon(smi_raw)
            except Exception:
                smi = (smi_raw or "").strip()
            if smi:
                out[name] = {"smiles": smi, "source": src or "pubchem", "status": "resolved"}
                progress[name.lower()] = {
                    "smiles_used": smi,
                    "canonical_smiles": smi,
                    "smiles_source": src or "pubchem",
                    "query": name,
                }
                stats["online_hit"] += 1
            else:
                out[name] = {"smiles": "", "source": "", "status": "pending"}
                progress[name.lower()] = {"_negative": True, "query": name}
                stats["online_miss"] += 1
            if done % 20 == 0 or done == len(todo_online):
                _save_cache(PROGRESS, progress)
                print(
                    f"  online [{done}/{len(todo_online)}] hit={stats['online_hit']} miss={stats['online_miss']} ({time.time() - t0:.0f}s)",
                    flush=True,
                )
    _save_cache(PROGRESS, progress)
    _save_cache(REPO / "output/cache/smiles_multi_method.json", multi)
    print("resolve stats", dict(stats), flush=True)
    return out


def annotate_table(path: Path, resolved: dict[str, dict[str, str]], occ: Counter[str]) -> dict[str, int]:
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}
    fields = list(rows[0].keys())
    for col in SMILES_COLS:
        if col not in fields:
            fields.append(col)
    stats: Counter[str] = Counter()
    for row in rows:
        sub = (row.get("底物") or "").strip()
        prod = (row.get("产物") or "").strip()
        sh = resolved.get(sub, {})
        ph = resolved.get(prod, {})
        ss = _status_for(sub, sh if sub else None)
        ps = _status_for(prod, ph if prod else None)
        row["substrate_smiles"] = sh.get("smiles") or ""
        row["product_smiles"] = ph.get("smiles") or ""
        row["substrate_smiles_source"] = sh.get("source") or ""
        row["product_smiles_source"] = ph.get("source") or ""
        row["substrate_structure_status"] = ss
        row["product_structure_status"] = ps
        row["pair_structure_status"] = _pair_status(ss, ps, sub, prod)
        stats[row["pair_structure_status"]] += 1
        if ss == "resolved":
            stats["substrate_resolved"] += 1
        if ps == "resolved":
            stats["product_resolved"] += 1
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    return dict(stats)


def write_dictionary(resolved: dict[str, dict[str, str]], occ: Counter[str], examples: dict[str, dict[str, str]]) -> None:
    DICT_OUT.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    pending_rows = []
    for name in sorted(resolved, key=lambda n: (-occ[n], n.lower())):
        rec = resolved[name]
        ex = examples.get(name, {})
        row = {
            "name": name,
            "occurrences": str(occ[name]),
            "smiles": rec.get("smiles") or "",
            "source": rec.get("source") or "",
            "status": rec.get("status") or "",
            "example_pmid": ex.get("pmid") or "",
            "example_enzyme": ex.get("酶") or "",
            "action": "",
        }
        rows.append(row)
        if rec.get("status") == "pending":
            row = dict(row)
            row["action"] = "ChemDraw_or_equivalent; rare biosynthetic intermediate"
            pending_rows.append(row)
    with DICT_OUT.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "name",
                "occurrences",
                "smiles",
                "source",
                "status",
                "example_pmid",
                "example_enzyme",
                "action",
            ],
        )
        w.writeheader()
        w.writerows(rows)
    with PENDING.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "name",
                "occurrences",
                "smiles",
                "source",
                "status",
                "example_pmid",
                "example_enzyme",
                "action",
            ],
        )
        w.writeheader()
        w.writerows(pending_rows)


def collect() -> tuple[Counter[str], dict[str, dict[str, str]]]:
    occ: Counter[str] = Counter()
    examples: dict[str, dict[str, str]] = {}
    for path in (GOLD, KB):
        with path.open(encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                for k in ("底物", "产物"):
                    n = (r.get(k) or "").strip()
                    if not n:
                        continue
                    occ[n] += 1
                    if n not in examples:
                        examples[n] = r
    return occ, examples


def main() -> None:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--online", action="store_true", help="Call PubChem PUG + OPSIN for cache misses")
    ap.add_argument("--delay", type=float, default=0.25)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    occ, examples = collect()
    names = [n for n, _ in occ.most_common()]
    if args.limit:
        names = names[: args.limit]
    resolved = resolve_names(names, online=args.online, delay=args.delay)
    # names not in resolved (limit cut) stay pending when annotating only those in `names`
    gold_stats = annotate_table(GOLD, resolved, occ)
    kb_stats = annotate_table(KB, resolved, occ)
    write_dictionary(resolved, occ, examples)
    n_res = sum(1 for v in resolved.values() if v.get("status") == "resolved")
    n_pen = sum(1 for v in resolved.values() if v.get("status") == "pending")
    n_junk = sum(1 for v in resolved.values() if v.get("status") == "junk")
    report = {
        "unique_names": len(names),
        "resolved": n_res,
        "pending_chemdraw": n_pen,
        "junk": n_junk,
        "gold": gold_stats,
        "knowledge_base": kb_stats,
        "dictionary": str(DICT_OUT),
        "pending_queue": str(PENDING),
        "online": args.online,
    }
    REPORT.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
