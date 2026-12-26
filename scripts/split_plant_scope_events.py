#!/usr/bin/env python3
"""Move non-plant / out-of-scope Events out of the SUB-v0.1 main table.

Does not delete rows. Writes:
  events_submission.tsv              plant Latin-binomial source only
  events_out_of_plant_scope.tsv      everything else + exclusion_reason
  claims_submission.tsv              claims whose event_id remains in main
  claims_out_of_plant_scope.tsv      remaining claims
  release_manifest.json              recount from the split tables

Backup of the pre-split 3,198-row table is written once as
events_submission_unfiltered_3198.tsv if missing.
"""
from __future__ import annotations

import csv
import json
import re
import shutil
import sys
from collections import Counter
from datetime import date
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from biosynth_microbe_panel import is_biosynth_microbe_organism  # noqa: E402
from organism_validate import (  # noqa: E402
    classify_organism_status,
    is_needs_salvage_organism,
    is_non_plant_organism,
    is_valid_plant_source_organism,
    normalize_latin_organism,
)

OUT = REPO / "output" / "submission_freeze_v0.1"
SITE = REPO / "plant_cyp_db" / "release" / "subv01"
AUDIT = Path("/Users/yangliantao/Desktop/程序设计报告/audit/submission_freeze_v0.1")

HOST = re.compile(
    r"recombinant\s+yeast|\byeast\b|saccharomyces|pichia|komagataella|"
    r"escherichia\s+coli|\be\.\s*coli\b|\bbl21\b|baculovirus|\bsf9\b",
    re.I,
)
MICROBE_ENZ = re.compile(
    r"(?:^|[^A-Za-z0-9])("
    r"EpoK|EryF|EryK|FilC|FilD|PteC|PteD|PikC|OrdA|Ord1|AvnA|VerA|"
    r"BM3|CYP102A|CYP105|CYP107|CYP167A"
    r")(?:$|[^A-Za-z0-9])",
    re.I,
)
HYBRID = re.compile(
    r"^[A-Z][a-z]{2,}\s+x\s+[a-z][a-z-]+$",
    re.I,
)
ENGLISH_HEAD = frozenset(
    {
        "enzyme",
        "the",
        "this",
        "that",
        "a",
        "an",
        "plant",
        "unknown",
        "recombinant",
        "heterologous",
        "transient",
        "functional",
        "it",
        "we",
        "in",
        "of",
        "for",
        "as",
        "our",
        "these",
        "those",
        "sequence",
        "gene",
        "protein",
        "reaction",
        "statement",
        "paper",
        "text",
    }
)


def is_plant_hybrid(organism: str) -> bool:
    s = normalize_latin_organism(organism)
    if not HYBRID.match(s):
        return False
    return not is_biosynth_microbe_organism(s) and not is_non_plant_organism(s)


def exclusion_reason(row: dict[str, str]) -> str | None:
    """None => keep on main plant Event table."""
    o = (row.get("source_organism") or "").strip()
    e = (row.get("enzyme") or "").strip()
    if MICROBE_ENZ.search(e):
        return "microbial_enzyme_name"
    # "Recombinant yeast" matches the binomial regex; host strings must be first.
    if HOST.search(o) and not is_plant_hybrid(o):
        return "host_string_in_source_organism"
    head = o.split()[0].lower() if o else ""
    if head in ENGLISH_HEAD:
        return "english_phrase_not_latin_binomial"
    if is_biosynth_microbe_organism(o) or is_non_plant_organism(o):
        return "non_plant_or_microbe_source"
    if not o or is_needs_salvage_organism(o):
        return "empty_or_needs_salvage"
    if is_plant_hybrid(o):
        return None
    if not is_valid_plant_source_organism(o):
        st, _ = classify_organism_status(o)
        return f"not_plant_latin:{st}"
    return None


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def recount(events: list[dict[str, str]]) -> dict:
    named = [r for r in events if r.get("enzyme") and r.get("substrate") and r.get("product")]
    both = sum(
        1
        for r in named
        if (r.get("substrate_smiles") or "").strip() and (r.get("product_smiles") or "").strip()
    )
    tiers = Counter(r["release_tier"] for r in events)
    return {
        "n_events": len(events),
        "n_gold_events": tiers.get("Gold", 0),
        "n_silver_events": tiers.get("Silver", 0),
        "n_review_events": tiers.get("Review", 0),
        "n_named_triples": len(named),
        "n_both_smiles": both,
        "n_chem_status_pass": sum(1 for r in events if (r.get("chem_status") or "").upper() == "PASS"),
        "tier_counts": dict(tiers),
    }


def main() -> None:
    ev_path = OUT / "events_submission.tsv"
    cl_path = OUT / "claims_submission.tsv"
    bak = OUT / "events_submission_unfiltered_3198.tsv"
    cl_bak = OUT / "claims_submission_unfiltered_3198.tsv"
    if not bak.exists():
        shutil.copy2(ev_path, bak)
        shutil.copy2(cl_path, cl_bak)
    source_ev = bak if bak.exists() else ev_path
    source_cl = cl_bak if cl_bak.exists() else cl_path

    events = list(csv.DictReader(source_ev.open(encoding="utf-8-sig"), delimiter="\t"))
    claims = list(csv.DictReader(source_cl.open(encoding="utf-8-sig"), delimiter="\t"))
    ev_fields = list(events[0].keys())
    cl_fields = list(claims[0].keys())

    main_ev, out_ev = [], []
    why = Counter()
    for r in events:
        reason = exclusion_reason(r)
        if reason is None:
            main_ev.append(r)
            why["valid_plant_latin"] += 1
        else:
            row = dict(r)
            row["exclusion_reason"] = reason
            if reason == "host_string_in_source_organism" and not (row.get("assay_system") or "").strip():
                row["assay_system"] = row.get("source_organism") or ""
            out_ev.append(row)
            why[reason] += 1

    main_ids = {r["event_id"] for r in main_ev}
    main_cl = [c for c in claims if c.get("event_id") in main_ids]
    out_cl = [c for c in claims if c.get("event_id") not in main_ids]
    for c in out_cl:
        c.setdefault("exclusion_note", "event_moved_out_of_plant_scope")

    write_tsv(OUT / "events_submission.tsv", main_ev, ev_fields)
    write_tsv(OUT / "events_out_of_plant_scope.tsv", out_ev, ev_fields + ["exclusion_reason"])
    write_tsv(OUT / "claims_submission.tsv", main_cl, cl_fields)
    write_tsv(
        OUT / "claims_out_of_plant_scope.tsv",
        out_cl,
        cl_fields + (["exclusion_note"] if "exclusion_note" not in cl_fields else []),
    )

    stats = recount(main_ev)
    out_stats = recount(out_ev)
    pct = 100.0 * stats["n_both_smiles"] / stats["n_named_triples"] if stats["n_named_triples"] else 0.0
    pmids = {c.get("pmid") or "" for c in main_cl if (c.get("pmid") or "").strip()}
    enzymes = {r.get("enzyme") or "" for r in main_ev if (r.get("enzyme") or "").strip()}

    man_path = OUT / "release_manifest.json"
    man = json.loads(man_path.read_text(encoding="utf-8"))
    man.update(
        {
            "n_events": stats["n_events"],
            "n_gold_events": stats["n_gold_events"],
            "n_silver_events": stats["n_silver_events"],
            "n_review_events": stats["n_review_events"],
            "tier_counts": stats["tier_counts"],
            "n_claims": len(main_cl),
            "n_unique_pmids_in_claims": len(pmids),
            "n_named_triples": stats["n_named_triples"],
            "n_both_smiles": stats["n_both_smiles"],
            "n_chem_status_pass": stats["n_chem_status_pass"],
            "n_events_unfiltered_pre_scope_split": 3198,
            "n_events_out_of_plant_scope": out_stats["n_events"],
            "out_of_plant_scope_reasons": dict(why),
            "out_of_plant_scope_tiers": out_stats["tier_counts"],
            "plant_scope_split_date": date.today().isoformat(),
            "note": (
                "7373 is legacy table-row inventory, not n_events. "
                "PMID–E–S–P keys are not CatalyticEvents. "
                "2026-09-20: dropped 5 database-seed Events (no PDF extraction) and EpoK seed claim kb:91. "
                "2026-09-21: main Event table keeps plant Latin-binomial source_organism only "
                "(Petunia x hybrida kept). Host strings, microbial sources/enzyme names, "
                "English-phrase organism fields, empty/NEEDS_SALVAGE moved to "
                "events_out_of_plant_scope.tsv and were not silently deleted. "
                "Gold six gates otherwise unchanged; remaining Gold g3 is plant Latin source "
                "by construction. 3198 is the pre-split inventory."
            ),
        }
    )
    man_path.write_text(json.dumps(man, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    for dest in (SITE, AUDIT):
        dest.mkdir(parents=True, exist_ok=True)
        for name in (
            "events_submission.tsv",
            "events_out_of_plant_scope.tsv",
            "claims_submission.tsv",
            "claims_out_of_plant_scope.tsv",
            "release_manifest.json",
            "events_submission_unfiltered_3198.tsv",
            "claims_submission_unfiltered_3198.tsv",
        ):
            src = OUT / name
            if src.exists():
                shutil.copy2(src, dest / name)

    print("MAIN", stats, f"both_pct={pct:.1f}")
    print("OUT", out_stats)
    print("REASONS", dict(why))
    print("claims main/out", len(main_cl), len(out_cl), "pmids", len(pmids), "enzymes", len(enzymes))


if __name__ == "__main__":
    main()
