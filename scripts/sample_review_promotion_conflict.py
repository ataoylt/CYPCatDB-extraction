#!/usr/bin/env python3
"""
Sample review for promotion-ready (KEEP) and chem CONFLICT candidates.

Checks: entity names present in literature MD, SMILES parseable, flags summary.
Does NOT promote to SSOT.

Usage:
  python scripts/sample_review_promotion_conflict.py
  python scripts/sample_review_promotion_conflict.py --n-ready 40 --n-conflict 40
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import re
from collections import Counter
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CHEM = ROOT / "output/post_extract_dryrun/chem/chem_candidates.tsv"
READY = ROOT / "output/post_extract_dryrun/chem/promotion_ready_candidates.tsv"
OUT_DIR = ROOT / "output/post_extract_dryrun/manual_review"
LIT = ROOT / "output/literature_from_pdf"


def _norm(s: str) -> str:
    s = (s or "").strip().lower()
    return re.sub(r"\s+", " ", s.replace("−", "-").replace("–", "-"))


def _md_for_pmid(pmid: str) -> Path | None:
    if not pmid:
        return None
    p = LIT / f"{pmid}.md"
    return p if p.is_file() else None


def _text_hit(text: str, name: str) -> bool:
    n = _norm(name)
    if len(n) < 3:
        return False
    t = _norm(text)
    if n in t:
        return True
    # CYP token
    m = re.search(r"cyp\d{1,3}[a-z]?\d*", n, re.I)
    if m and m.group(0) in t:
        return True
    return False


def _rdkit_ok(smi: str) -> bool:
    if not (smi or "").strip():
        return False
    try:
        from rdkit import Chem

        return Chem.MolFromSmiles(smi) is not None
    except Exception:
        return False


def _load(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _review_row(r: dict[str, str], *, cohort: str) -> dict[str, str]:
    pmid = (r.get("pmid") or "").strip()
    md = _md_for_pmid(pmid)
    text = ""
    if md:
        try:
            text = md.read_text(encoding="utf-8", errors="replace")
        except OSError:
            text = ""
    enz = r.get("enzyme_raw") or r.get("enzyme_canonical") or ""
    sub = r.get("substrate_name") or ""
    prod = r.get("product_name") or ""
    enz_hit = _text_hit(text, enz) if text else False
    sub_hit = _text_hit(text, sub) if text else False
    prod_hit = _text_hit(text, prod) if text else False
    sub_ok = _rdkit_ok(r.get("substrate_smiles") or "")
    prod_ok = _rdkit_ok(r.get("product_smiles") or "")

    issues: list[str] = []
    if not md:
        issues.append("NO_LITERATURE_MD")
    else:
        if not enz_hit:
            issues.append("ENZYME_NOT_IN_TEXT")
        if not sub_hit:
            issues.append("SUBSTRATE_NOT_IN_TEXT")
        if not prod_hit:
            issues.append("PRODUCT_NOT_IN_TEXT")
    if not sub_ok:
        issues.append("SUBSTRATE_SMILES_INVALID")
    if not prod_ok:
        issues.append("PRODUCT_SMILES_INVALID")
    org = (r.get("source_organism") or "").strip().lower()
    if org.startswith(("enzyme is", "the enzyme", "this is", "homo sapiens", "human")):
        issues.append("ORGANISM_SUSPECT")

    # auto review verdict (sampling aid, not final curation)
    if cohort == "promotion_ready":
        if not issues:
            auto = "PASS_SAMPLE"
        elif set(issues) <= {"SUBSTRATE_NOT_IN_TEXT", "PRODUCT_NOT_IN_TEXT"} and enz_hit and sub_ok and prod_ok:
            auto = "REVIEW_SYNONYM_LIKELY"  # name may be synonym / figure-only
        else:
            auto = "REVIEW_NEEDED"
    else:  # CONFLICT
        if "SUBSTRATE_SMILES_INVALID" in issues or "PRODUCT_SMILES_INVALID" in issues:
            auto = "HOLD_BAD_STRUCTURE"
        elif not enz_hit and not sub_hit:
            auto = "HOLD_WEAK_ENTITY"
        else:
            auto = "REVIEW_CHEM_CONFLICT"

    return {
        "cohort": cohort,
        "candidate_id": r.get("candidate_id") or "",
        "pmid": pmid,
        "enzyme": enz[:80],
        "substrate": sub[:100],
        "product": prod[:100],
        "reaction_type": r.get("reaction_type") or "",
        "evidence_type": r.get("evidence_type") or "",
        "novelty_type": r.get("novelty_type") or "",
        "chem_consistency_status": r.get("chem_consistency_status") or "",
        "formula_delta": r.get("formula_delta") or "",
        "mass_check": r.get("mass_check") or "",
        "mcs_coverage_sub": r.get("mcs_coverage_sub") or "",
        "mcs_coverage_prod": r.get("mcs_coverage_prod") or "",
        "has_literature_md": "Y" if md else "N",
        "enzyme_in_text": "Y" if enz_hit else "N",
        "substrate_in_text": "Y" if sub_hit else "N",
        "product_in_text": "Y" if prod_hit else "N",
        "substrate_smiles_ok": "Y" if sub_ok else "N",
        "product_smiles_ok": "Y" if prod_ok else "N",
        "source_organism": (r.get("source_organism") or "")[:60],
        "reason_codes": r.get("reason_codes") or "",
        "auto_review_verdict": auto,
        "review_issues": ";".join(issues),
        "human_verdict": "",  # blank for curator
        "human_notes": "",
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-ready", type=int, default=40)
    ap.add_argument("--n-conflict", type=int, default=40)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)

    ready = _load(READY) if READY.exists() else []
    all_rows = _load(CHEM)
    conflict = [r for r in all_rows if (r.get("chem_consistency_status") or "") == "CONFLICT"]

    # unique by canonical_event_key for ready
    ready_u: list[dict] = []
    seen: set[str] = set()
    for r in ready:
        k = r.get("canonical_event_key") or r.get("candidate_id") or ""
        if k in seen:
            continue
        seen.add(k)
        ready_u.append(r)

    ready_sample = ready_u if len(ready_u) <= args.n_ready else rng.sample(ready_u, args.n_ready)
    conflict_sample = conflict if len(conflict) <= args.n_conflict else rng.sample(conflict, args.n_conflict)

    reviewed: list[dict[str, str]] = []
    for r in ready_sample:
        reviewed.append(_review_row(r, cohort="promotion_ready"))
    for r in conflict_sample:
        reviewed.append(_review_row(r, cohort="chem_conflict"))

    out_tsv = OUT_DIR / "sample_review_queue.tsv"
    fields = list(reviewed[0].keys()) if reviewed else []
    with out_tsv.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(reviewed)

    # also dump full ready + conflict index lists (not only sample) for curator browsing
    ready_index = OUT_DIR / "promotion_ready_full_index.tsv"
    with ready_index.open("w", encoding="utf-8", newline="") as f:
        cols = [
            "candidate_id", "pmid", "enzyme_canonical", "substrate_name", "product_name",
            "reaction_type", "evidence_type", "novelty_type", "formula_delta",
            "chem_consistency_status", "promotion_ready",
        ]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(ready_u)

    conflict_index = OUT_DIR / "chem_conflict_full_index.tsv"
    with conflict_index.open("w", encoding="utf-8", newline="") as f:
        cols = [
            "candidate_id", "pmid", "enzyme_raw", "substrate_name", "product_name",
            "reaction_type", "formula_delta", "mass_check", "mcs_coverage_sub",
            "mcs_coverage_prod", "chem_consistency_note", "reason_codes",
        ]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(conflict)

    by_cohort: dict[str, list] = {"promotion_ready": [], "chem_conflict": []}
    for r in reviewed:
        by_cohort[r["cohort"]].append(r)

    def stats(items: list[dict]) -> dict:
        return {
            "n": len(items),
            "auto_verdict": dict(Counter(x["auto_review_verdict"] for x in items)),
            "has_md": sum(1 for x in items if x["has_literature_md"] == "Y"),
            "all_entities_in_text": sum(
                1
                for x in items
                if x["enzyme_in_text"] == "Y" and x["substrate_in_text"] == "Y" and x["product_in_text"] == "Y"
            ),
            "dual_smiles_ok": sum(
                1 for x in items if x["substrate_smiles_ok"] == "Y" and x["product_smiles_ok"] == "Y"
            ),
            "organism_suspect": sum(1 for x in items if "ORGANISM_SUSPECT" in x["review_issues"]),
        }

    report = {
        "date": date.today().isoformat(),
        "seed": args.seed,
        "universe": {
            "promotion_ready_unique": len(ready_u),
            "chem_conflict_rows": len(conflict),
        },
        "sample": {
            "promotion_ready": stats(by_cohort["promotion_ready"]),
            "chem_conflict": stats(by_cohort["chem_conflict"]),
        },
        "outputs": {
            "sample_queue": str(out_tsv),
            "ready_full_index": str(ready_index),
            "conflict_full_index": str(conflict_index),
        },
        "note": "auto_review_verdict is a sampling aid; human_verdict column is blank for curator fill-in.",
    }
    report_path = OUT_DIR / "sample_review_report.json"
    report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    pr = report["sample"]["promotion_ready"]
    cf = report["sample"]["chem_conflict"]
    md = f"""# Manual sample review — promotion-ready & CONFLICT

Date: {report['date']}

Universe: **{len(ready_u)}** promotion-ready unique events; **{len(conflict)}** CONFLICT rows.

## Sample ({args.n_ready} ready + {args.n_conflict} conflict)

### Promotion-ready sample (n={pr['n']})

| auto_review_verdict | count |
|---------------------|------:|
"""
    for k, v in sorted(pr["auto_verdict"].items(), key=lambda x: -x[1]):
        md += f"| `{k}` | {v} |\n"
    md += f"""
- literature MD available: {pr['has_md']}/{pr['n']}
- enzyme+substrate+product all hit text: {pr['all_entities_in_text']}/{pr['n']}
- dual SMILES parse OK: {pr['dual_smiles_ok']}/{pr['n']}
- organism suspect: {pr['organism_suspect']}/{pr['n']}

### CONFLICT sample (n={cf['n']})

| auto_review_verdict | count |
|---------------------|------:|
"""
    for k, v in sorted(cf["auto_verdict"].items(), key=lambda x: -x[1]):
        md += f"| `{k}` | {v} |\n"
    md += f"""
- literature MD available: {cf['has_md']}/{cf['n']}
- all entities in text: {cf['all_entities_in_text']}/{cf['n']}
- dual SMILES OK: {cf['dual_smiles_ok']}/{cf['n']}

## Files

- Sample queue (fill `human_verdict`): `{out_tsv}`
- Full ready index: `{ready_index}`
- Full conflict index: `{conflict_index}`

**SSOT not modified.**
"""
    summary = OUT_DIR / "sample_review_summary.md"
    summary.write_text(md, encoding="utf-8")
    print(md)
    print(f"Report → {report_path}")


if __name__ == "__main__":
    main()
