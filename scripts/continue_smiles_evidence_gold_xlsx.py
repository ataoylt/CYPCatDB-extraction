#!/usr/bin/env python3
"""
继续补 SMILES → 重跑 ΔMass / data_tier → 回填原文 evidence_span →
筛新进 Gold → 更新 Desktop PCYPCatDB-PUB-v2_release_table.xlsx
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import sys
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

SSOT = REPO / "output/provenance/PCYPCatDB_provenance_v3.csv"
COHORT = REPO / "output/provenance/cohorts/PCYPCatDB-PUB-v2.csv"
RELEASE_CSV = REPO / "output/provenance/releases/PCYPCatDB-PUB-v2_release_table.csv"
DESKTOP_XLSX = Path.home() / "Desktop/PCYPCatDB-PUB-v2_release_table.xlsx"
REPORT_DIR = REPO / "output/provenance/releases"


def _blank(x: Any) -> bool:
    return not (str(x or "").strip())


# openpyxl rejects ASCII control chars except tab/LF/CR
_ILLEGAL_XML_RE = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f]")


def _sanitize_excel(val: Any) -> Any:
    if not isinstance(val, str):
        return val
    return _ILLEGAL_XML_RE.sub("", val)


def _load_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cols: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for k in row:
            if k not in seen:
                seen.add(k)
                cols.append(k)
    with path.open("w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _clear_negative_cache_for(names: list[str]) -> int:
    cache_path = REPO / "output/cache/smiles_multi_method.json"
    if not cache_path.is_file():
        return 0
    data = json.loads(cache_path.read_text(encoding="utf-8"))
    dropped = 0
    keys = {n.strip().lower() for n in names if n and n.strip()}
    for k in list(data.keys()):
        v = data.get(k)
        if not isinstance(v, dict) or v.get("smiles_used"):
            continue
        if k.lower() in keys or any(k.lower() == a for a in keys):
            del data[k]
            dropped += 1
    cache_path.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    return dropped


def step_smiles(rows: list[dict[str, str]], *, workers: int = 8) -> dict[str, Any]:
    import importlib.util

    mod_path = REPO / "scripts/enrich_smiles_multi_method.py"
    spec = importlib.util.spec_from_file_location("enrich_smiles_multi_method", mod_path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    # clear negatives for currently missing compound names
    miss_names: list[str] = []
    for r in rows:
        if (r.get("gold_tier") or "").strip().lower() == "gold":
            continue
        for k in ("底物", "产物"):
            if _blank(r.get("substrate_smiles" if k == "底物" else "product_smiles")) and not _blank(
                r.get(k)
            ):
                miss_names.append(r.get(k) or "")
    dropped = _clear_negative_cache_for(miss_names)
    stats = mod.enrich_cohort(
        rows,
        force=False,
        limit=0,
        try_decimer=False,
        non_gold_only=True,
        missing_only=True,
        workers=workers,
        delay_sec=0.08,
    )
    stats["negative_cache_dropped"] = dropped
    return stats


def step_mass_and_tier(rows: list[dict[str, str]]) -> dict[str, Any]:
    from data_tier import assign_data_tier
    from reaction_mass_validate import validate_row_relaxed

    before_gold = sum(1 for r in rows if (r.get("data_tier") or "") == "Gold")
    revalidated = 0
    newly_pass = 0
    for r in rows:
        has_both = not _blank(r.get("substrate_smiles")) and not _blank(r.get("product_smiles"))
        mass = (r.get("mass_check") or "").strip().lower()
        if has_both and mass in ("", "no_smiles", "none", "rdkit_fail"):
            res = validate_row_relaxed(
                r.get("substrate_smiles") or "",
                r.get("product_smiles") or "",
                r.get("reaction_type") or "",
                enzyme=r.get("酶") or "",
                gene=r.get("基因") or "",
                enzyme_class=r.get("enzyme_class") or "",
            )
            # keep existing gold_tier label; mass helper also writes gold_tier for pass
            old_gt = r.get("gold_tier") or ""
            for k, v in res.items():
                if k == "gold_tier":
                    continue
                r[k] = v
            r["gold_tier"] = old_gt
            revalidated += 1
            if res.get("mass_check") == "pass":
                newly_pass += 1

    tier_delta: Counter[str] = Counter()
    new_data_gold: list[str] = []
    for r in rows:
        old = (r.get("data_tier") or "").strip()
        assigned = assign_data_tier(r)
        new = assigned["data_tier"]
        r["data_tier"] = new
        r["data_tier_note"] = assigned.get("data_tier_note") or ""
        if "display_status" in assigned:
            r["display_status"] = assigned["display_status"]
        if old != new:
            tier_delta[f"{old or '∅'}→{new}"] += 1
        # promote gold_tier when newly meeting data_tier Gold
        if new == "Gold" and old != "Gold":
            rid = (r.get("记录ID") or "").strip()
            if rid:
                new_data_gold.append(rid)
            if (r.get("gold_tier") or "").strip().lower() != "gold":
                r["gold_tier"] = "gold"

    after_gold = sum(1 for r in rows if (r.get("data_tier") or "") == "Gold")
    return {
        "before_data_tier_gold": before_gold,
        "after_data_tier_gold": after_gold,
        "mass_revalidated": revalidated,
        "mass_newly_pass": newly_pass,
        "tier_transitions": dict(tier_delta),
        "new_or_promoted_data_gold_ids": sorted({x for x in new_data_gold if x}),
    }


def step_evidence(rows: list[dict[str, str]], *, limit: int = 0) -> dict[str, Any]:
    from span_resolver import attach_evidence_span, gold_span_gate, is_span_resolved

    # prioritize: data_tier Gold unresolved, then silver experimental with both SMILES unresolved
    targets: list[dict[str, str]] = []
    for r in rows:
        if is_span_resolved(r) and (r.get("evidence_span") or "").strip():
            continue
        tier = (r.get("data_tier") or "").strip()
        if tier == "Gold":
            targets.append(r)
        elif tier == "Silver" and (r.get("evidence_type") or "") in {"In vitro", "In vivo"}:
            if not _blank(r.get("substrate_smiles")) and not _blank(r.get("product_smiles")):
                targets.append(r)
    if limit > 0:
        targets = targets[:limit]

    before_resolved = sum(1 for r in rows if is_span_resolved(r))
    before_gold_gate = sum(
        1
        for r in rows
        if (r.get("data_tier") or "") == "Gold" and gold_span_gate(r)[0]
    )
    updated = 0
    methods: Counter[str] = Counter()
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
        1
        for r in rows
        if (r.get("data_tier") or "") == "Gold" and gold_span_gate(r)[0]
    )
    return {
        "targets": len(targets),
        "span_updated": updated,
        "methods": dict(methods),
        "resolved_before": before_resolved,
        "resolved_after": after_resolved,
        "gold_span_gate_before": before_gold_gate,
        "gold_span_gate_after": after_gold_gate,
    }


def _evidence_text(row: dict[str, str]) -> str:
    for key in ("evidence_span", "supporting_sentence", "evidence_claim", "ai_notes"):
        val = (row.get(key) or "").strip()
        if val:
            if key == "ai_notes":
                val = re.sub(r"^(ation;\s*)+", "", val, flags=re.I)
                val = re.sub(r"\s*;\s*section=unknown\s*$", "", val, flags=re.I)
            return val.strip()
    return ""


def _fasta_seq(raw: str) -> str:
    if not raw:
        return ""
    parts = []
    for line in raw.replace("\r", "").split("\n"):
        s = line.strip()
        if not s or s.startswith(">"):
            continue
        parts.append(re.sub(r"[^A-Za-z*]", "", s))
    return "".join(parts)


def _reaction_center(row: dict[str, str]) -> str:
    sub = (row.get("sub_atom_idx") or "").strip()
    prod = (row.get("prod_atom_idx") or "").strip()
    bonds = (row.get("rc_changed_bonds") or "").strip()
    parts = []
    if sub:
        parts.append(f"substrate_atoms={sub}")
    if prod:
        parts.append(f"product_atoms={prod}")
    if bonds:
        parts.append(f"changed_bonds={bonds}")
    return "; ".join(parts)


def _derive_cyp_family(enzyme: str, family: str) -> str:
    fam = (family or "").strip()
    if fam:
        return fam
    m = re.search(r"(CYP\d+[A-Z]?)", enzyme or "", flags=re.I)
    if not m:
        return ""
    token = m.group(1).upper()
    m2 = re.match(r"(CYP\d+)", token)
    return m2.group(1) if m2 else token


def row_to_release_flat(row: dict[str, str], *, is_new_gold: bool = False) -> dict[str, str]:
    seq = _fasta_seq(row.get("enzyme_fasta") or "")
    return {
        "record_id": (row.get("记录ID") or "").strip(),
        "PMID": (row.get("PubMed_ID") or "").strip(),
        "Title": (row.get("文献标题") or "").strip(),
        "Authors": (row.get("Authors") or "").strip(),
        "Journal": (row.get("Journal") or "").strip(),
        "Year": (row.get("Year") or row.get("year") or "").strip(),
        "Plant species": (
            row.get("accepted_organism_name") or row.get("source_organism") or ""
        ).strip(),
        "CYP name": (row.get("酶") or "").strip(),
        "CYP family": _derive_cyp_family(row.get("酶") or "", row.get("cyp_family") or ""),
        "Protein sequence": seq if len(seq) >= 50 else "",
        "Substrate name": (row.get("底物") or "").strip(),
        "Product name": (row.get("产物") or "").strip(),
        "Substrate SMILES": (row.get("substrate_smiles") or "").strip(),
        "Product SMILES": (row.get("product_smiles") or "").strip(),
        "Reaction type": (row.get("reaction_type") or "").strip(),
        "Reaction center": _reaction_center(row),
        "Evidence text": _evidence_text(row),
        "data_tier": (row.get("data_tier") or "").strip(),
        "gold_tier": (row.get("gold_tier") or "").strip(),
        "mass_check": (row.get("mass_check") or "").strip(),
        "span_match_method": (row.get("span_match_method") or "").strip(),
        "is_new_gold": "Y" if is_new_gold else "",
    }


def refresh_cohort_from_ssot(ssot_rows: list[dict[str, str]]) -> int:
    if not COHORT.is_file():
        return 0
    old = _load_csv(COHORT)
    ids = [(r.get("记录ID") or "").strip() for r in old]
    by_id = {(r.get("记录ID") or "").strip(): r for r in ssot_rows}
    refreshed = []
    for rid in ids:
        if rid not in by_id:
            continue
        row = dict(by_id[rid])
        row["cohort_id"] = "PCYPCatDB-PUB-v2"
        refreshed.append(row)
    if refreshed:
        _write_csv(COHORT, refreshed)
    return len(refreshed)


def export_xlsx(
    ssot_rows: list[dict[str, str]],
    *,
    new_gold_ids: set[str],
    xlsx_path: Path,
) -> dict[str, Any]:
    import openpyxl
    from openpyxl.styles import Font, PatternFill

    cohort_ids: set[str] = set()
    if COHORT.is_file():
        cohort_ids = {(r.get("记录ID") or "").strip() for r in _load_csv(COHORT)}

    by_id = {(r.get("记录ID") or "").strip(): r for r in ssot_rows}

    # Base: existing PUB-v2 membership (frozen), refreshed fields
    base_rows: list[dict[str, str]] = []
    for rid in sorted(cohort_ids):
        r = by_id.get(rid)
        if not r:
            continue
        base_rows.append(row_to_release_flat(r, is_new_gold=False))

    # New Gold not already in PUB-v2
    added: list[dict[str, str]] = []
    for rid in sorted(new_gold_ids):
        if rid in cohort_ids:
            continue
        r = by_id.get(rid)
        if not r:
            continue
        if (r.get("data_tier") or "") != "Gold":
            continue
        added.append(row_to_release_flat(r, is_new_gold=True))

    # Also include other data_tier Gold outside cohort that now pass span gate
    from span_resolver import gold_span_gate

    extra_candidates = 0
    for r in ssot_rows:
        rid = (r.get("记录ID") or "").strip()
        if not rid or rid in cohort_ids or rid in new_gold_ids:
            continue
        if (r.get("data_tier") or "") != "Gold":
            continue
        ok, _ = gold_span_gate(r)
        if not ok:
            continue
        if not (r.get("evidence_span") or "").strip():
            continue
        added.append(row_to_release_flat(r, is_new_gold=True))
        extra_candidates += 1

    # de-dup added
    seen_add: set[str] = set()
    uniq_added: list[dict[str, str]] = []
    for row in added:
        rid = row["record_id"]
        if rid in seen_add:
            continue
        seen_add.add(rid)
        uniq_added.append(row)
    added = uniq_added

    cols = [
        "record_id",
        "PMID",
        "Title",
        "Authors",
        "Journal",
        "Year",
        "Plant species",
        "CYP name",
        "CYP family",
        "Protein sequence",
        "Substrate name",
        "Product name",
        "Substrate SMILES",
        "Product SMILES",
        "Reaction type",
        "Reaction center",
        "Evidence text",
        "data_tier",
        "gold_tier",
        "mass_check",
        "span_match_method",
        "is_new_gold",
    ]

    if xlsx_path.is_file():
        bak = xlsx_path.with_suffix(
            f".bak_{datetime.now().strftime('%Y%m%d_%H%M%S')}.xlsx"
        )
        try:
            shutil.copy2(xlsx_path, bak)
        except Exception:
            bak = None
    else:
        bak = None

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "PCYPCatDB-PUB-v2_release_table"
    ws.append(cols)
    for row in base_rows:
        ws.append([_sanitize_excel(row.get(c, "")) for c in cols])

    ws2 = wb.create_sheet("new_gold_added")
    ws2.append(cols)
    fill = PatternFill("solid", fgColor="FFF2CC")
    bold = Font(bold=True)
    for cell in ws2[1]:
        cell.font = bold
    for row in added:
        ws2.append([_sanitize_excel(row.get(c, "")) for c in cols])
        for cell in ws2[ws2.max_row]:
            cell.fill = fill

    # summary sheet
    ws3 = wb.create_sheet("update_summary")
    summary = [
        ("updated_at", datetime.now().isoformat(timespec="seconds")),
        ("pub_v2_rows", len(base_rows)),
        ("new_gold_added", len(added)),
        ("total_rows_main_sheet", len(base_rows)),
        ("backup", str(bak) if bak else ""),
        ("note", "主表保持 PUB-v2 冻结 1149 成员；新 Gold 写入 new_gold_added 工作表"),
    ]
    ws3.append(["key", "value"])
    for k, v in summary:
        ws3.append([_sanitize_excel(k), _sanitize_excel(v)])

    xlsx_path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(xlsx_path)

    # also write companion CSV of new gold
    new_csv = REPORT_DIR / "new_gold_added.csv"
    if added:
        _write_csv(new_csv, added)
    else:
        new_csv.write_text("record_id\n", encoding="utf-8")

    return {
        "xlsx": str(xlsx_path),
        "backup": str(bak) if bak else "",
        "pub_v2_rows": len(base_rows),
        "new_gold_added": len(added),
        "extra_span_pass_gold": extra_candidates,
        "new_gold_csv": str(new_csv),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--skip-smiles", action="store_true")
    ap.add_argument("--skip-mass", action="store_true")
    ap.add_argument("--skip-evidence", action="store_true")
    ap.add_argument("--evidence-limit", type=int, default=0)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--xlsx", type=Path, default=DESKTOP_XLSX)
    args = ap.parse_args()

    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    rows = _load_csv(SSOT)
    report: dict[str, Any] = {
        "started_at": datetime.now().isoformat(timespec="seconds"),
        "ssot": str(SSOT),
        "n": len(rows),
    }

    if not args.skip_smiles:
        print("==> SMILES enrich (non-gold missing-only)", flush=True)
        report["smiles"] = step_smiles(rows, workers=args.workers)
        print(json.dumps(report["smiles"], ensure_ascii=False, indent=2), flush=True)
    else:
        report["smiles"] = {"skipped": True}

    if not args.skip_mass:
        print("==> Mass revalidate + data_tier reassign", flush=True)
        report["mass_tier"] = step_mass_and_tier(rows)
        print(json.dumps(report["mass_tier"], ensure_ascii=False, indent=2), flush=True)
    else:
        report["mass_tier"] = {"skipped": True, "new_or_promoted_data_gold_ids": []}

    if not args.skip_evidence:
        print("==> Evidence span backfill", flush=True)
        report["evidence"] = step_evidence(rows, limit=args.evidence_limit)
        print(json.dumps(report["evidence"], ensure_ascii=False, indent=2), flush=True)
    else:
        report["evidence"] = {"skipped": True}

    print("==> Write SSOT", flush=True)
    _write_csv(SSOT, rows)
    n_cohort = refresh_cohort_from_ssot(rows)
    report["cohort_refreshed"] = n_cohort

    new_ids = set(report.get("mass_tier", {}).get("new_or_promoted_data_gold_ids") or [])
    # also treat data_tier Gold that newly gained resolved span as new-gold for export
    from span_resolver import gold_span_gate, is_span_resolved

    for r in rows:
        rid = (r.get("记录ID") or "").strip()
        if (r.get("data_tier") or "") != "Gold":
            continue
        if is_span_resolved(r) and gold_span_gate(r)[0]:
            # will be picked by export if outside cohort
            pass

    print("==> Export Excel", flush=True)
    report["xlsx"] = export_xlsx(rows, new_gold_ids=new_ids, xlsx_path=args.xlsx)
    report["finished_at"] = datetime.now().isoformat(timespec="seconds")

    out_report = REPORT_DIR / "continue_smiles_evidence_gold_xlsx.report.json"
    out_report.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report["xlsx"], ensure_ascii=False, indent=2), flush=True)
    print(f"Report → {out_report}", flush=True)


if __name__ == "__main__":
    main()
