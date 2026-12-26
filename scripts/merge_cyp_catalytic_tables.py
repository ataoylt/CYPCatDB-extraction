#!/usr/bin/env python3
"""Build one biosynthesis-oriented CYP reaction table (not a pan-species CYPome).

Keep only characterized one-step CYP catalysis that can serve natural-product
biosynthesis: Latin producer name + enzyme + substrate + product.
Drop housekeeping/drug-metabolism CYPs, placeholder organisms, enzyme-only ORFs,
and empty-substrate MIBiG cluster rows.
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

OUT = REPO / "output" / "cyp_biosynthesis_reactions.csv"
OUT_ALIAS = REPO / "output" / "cyp_catalytic_reactions_all.csv"

_MAMMALIAN_CYP = re.compile(
    r"^CYP(?:1A|1B|2A|2B|2C|2D|2E|2F|2J|2R|2S|2U|2W|3A|4A|4B|4F|4V|4X|4Z|"
    r"11A|11B|17A|19A|21A|24A|27A|27B|46A)\d",
    re.I,
)
_PLACEHOLDER_ORG = re.compile(
    r"^(enzyme is|the enzyme|this is|the paper|unknown|plant|needs_salvage)$",
    re.I,
)
_ASSAY = frozenset({"In vitro", "In vivo"})

# Natural-product pathway bins — not "all CYPs of species X".
# sterol_hormones (CYP85/90/707…) omitted: they pile Arabidopsis hormone CYPomes.
_EXTRA_NP_PREFIX = (
    ("CYP725", "diterpene_taxane"),
    ("CYP720", "diterpene_resin"),
    ("CYP711", "strigolactones"),
    ("CYP87", "triterpene_saponins"),
    ("CYP102", "bm3_benchmark"),
    ("CYP105", "microbial_np_bgc"),
    ("CYP107", "microbial_np_bgc"),
    ("CYP167", "microbial_np_bgc"),
    ("CYP266", "microbial_np_bgc"),
)
_ALIAS_PATHWAY = {
    "C4H": "phenylpropanoids",
    "C3H": "phenylpropanoids",
    "F3H": "phenylpropanoids",
    "F3'H": "phenylpropanoids",
    "F3'5'H": "phenylpropanoids",
    "F5H": "phenylpropanoids",
    "MAX1": "strigolactones",
    "FILC": "microbial_np_bgc",
    "FILD": "microbial_np_bgc",
    "EPOK": "microbial_np_bgc",
    "ERYF": "microbial_np_bgc",
    "ERYK": "microbial_np_bgc",
    "EMEO": "microbial_np_bgc",
    "EMEE": "microbial_np_bgc",
    "EMER": "microbial_np_bgc",
    "LIGK": "microbial_np_bgc",
    "ROSC": "microbial_np_bgc",
    "PIKC": "microbial_np_bgc",
    "VENC": "microbial_np_bgc",
    "LRGC1": "microbial_np_bgc",
    "LRGC2": "microbial_np_bgc",
    "RUFM": "microbial_np_bgc",
    "PYR3": "microbial_np_bgc",
    "PYR9": "microbial_np_bgc",
    "ORDA": "microbial_np_bgc",
    "ORD1": "microbial_np_bgc",
    "AVNA": "microbial_np_bgc",
    "VERA": "microbial_np_bgc",
    "CYPA": "microbial_np_bgc",
    "CLOA": "microbial_np_bgc",
    "AFLQ": "microbial_np_bgc",
    "AFLG": "microbial_np_bgc",
    "AFLN": "microbial_np_bgc",
    "AFLU": "microbial_np_bgc",
    "PPB3": "microbial_np_bgc",
    "PPB4": "microbial_np_bgc",
    "OXAL": "microbial_np_bgc",
    "OXAB": "microbial_np_bgc",
    "LOVA": "microbial_np_bgc",
    "LTMK": "microbial_np_bgc",
    "OHML": "microbial_np_bgc",
    "TRI22": "microbial_np_bgc",
    "TRI13": "microbial_np_bgc",
    "TRI11": "microbial_np_bgc",
    "TRI4": "microbial_np_bgc",
    "TRI1": "microbial_np_bgc",
    "PTEC": "microbial_np_bgc",
    "PTED": "microbial_np_bgc",
    "CRTS": "carotenoid_np",
}


def _np_prefix_table() -> list[tuple[str, str]]:
    from pcpd_sequence_db import FAMILY_PRESETS

    skip = {"sterol_hormones"}
    items: list[tuple[str, str]] = list(_EXTRA_NP_PREFIX)
    for fam, prefixes in FAMILY_PRESETS.items():
        if fam in skip:
            continue
        for p in prefixes:
            items.append((p.upper(), fam))
    items.sort(key=lambda x: len(x[0]), reverse=True)
    return items


_NP_PREFIXES = _np_prefix_table()


def pathway_family_for(enzyme: str) -> str:
    e = re.sub(r"\s+", "", (enzyme or "")).upper()
    if not e:
        return ""
    if e in _ALIAS_PATHWAY:
        return _ALIAS_PATHWAY[e]
    for alias, fam in _ALIAS_PATHWAY.items():
        if e.startswith(alias) and alias not in {"TRI1", "TRI4"}:
            return fam
    for prefix, fam in _NP_PREFIXES:
        if re.match(rf"^{re.escape(prefix)}(?!\d)", e):
            return fam
    return ""


UNIFIED = [
    "pathway_family",
    "酶",
    "基因",
    "底物",
    "产物",
    "reaction_type",
    "evidence_type",
    "confidence",
    "mutant_id",
    "source_organism",
    "also_reported_in",
    "organism_role",
    "cohort",
    "evidence_origin",
    "source_db",
    "文献标题",
    "文献ID",
    "pmid",
    "doi",
    "claim段原文",
    "source_file",
    "bgc_id",
    "genbank_id",
    "uniprot_accession",
    "catalytic_polarity",
    "ai_notes",
]


def _pmid_doi(lit_id: str, pmid: str = "", doi: str = "") -> tuple[str, str]:
    lit_id = lit_id or ""
    m = re.search(r"PMID[:\s]*(\d+)", lit_id, re.I)
    pmid = pmid or (m.group(1) if m else "")
    m = re.search(r"DOI[:\s]*(\S+)", lit_id, re.I)
    doi = doi or (m.group(1).rstrip(";") if m else "")
    return pmid, doi


def _blank() -> dict[str, str]:
    return {k: "" for k in UNIFIED}


def keep_biosynthesis_row(row: dict[str, str]) -> bool:
    """Natural-product biosynthesis catalysis, not a species-wide CYP catalog."""
    from biosynth_microbe_panel import is_biosynth_microbe_organism
    from enzyme_validate import is_cytochrome_p450_catalyst
    from organism_validate import is_fake_garbage_organism, is_valid_plant_source_organism

    enz = (row.get("酶") or "").strip()
    if not is_cytochrome_p450_catalyst(enz):
        return False
    if not (row.get("底物") or "").strip() or not (row.get("产物") or "").strip():
        return False
    org = (row.get("source_organism") or "").strip()
    micro = is_biosynth_microbe_organism(org)
    if not org or _PLACEHOLDER_ORG.match(org):
        return False
    if is_fake_garbage_organism(org) and not micro:
        return False
    blob = f"{org} {enz}".lower()
    if any(x in blob for x in ("homo sapiens", "mus musculus", "rattus norvegicus", "human liver")):
        return False
    if _MAMMALIAN_CYP.match(enz):
        return False

    plant = is_valid_plant_source_organism(org)
    if not plant and not micro:
        return False
    fam = pathway_family_for(enz)
    if not fam:
        return False
    row["pathway_family"] = fam

    ev = (row.get("evidence_type") or "").strip()
    origin = (row.get("evidence_origin") or "").strip()
    if micro:
        return True
    if origin == "database":
        return False
    return ev in _ASSAY


def _dedupe_key(row: dict[str, str]) -> tuple[str, ...]:
    return (
        (row.get("酶") or "").strip().lower(),
        (row.get("底物") or "").strip().lower(),
        (row.get("产物") or "").strip().lower(),
        (row.get("pmid") or "").strip(),
        (row.get("source_file") or "").strip().lower(),
    )


_EVIDENCE_RANK = {"In vitro": 0, "In vivo": 1, "Pathway_inference": 2}


def collapse_same_reaction(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """One row per enzyme–substrate–product; extra producers go to also_reported_in."""
    buckets: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for r in rows:
        key = (
            (r.get("酶") or "").strip().lower(),
            (r.get("底物") or "").strip().lower(),
            (r.get("产物") or "").strip().lower(),
        )
        buckets.setdefault(key, []).append(r)
    out: list[dict[str, str]] = []
    for grp in buckets.values():
        grp.sort(
            key=lambda r: (
                _EVIDENCE_RANK.get((r.get("evidence_type") or "").strip(), 9),
                r.get("pmid") or "",
            )
        )
        best = dict(grp[0])
        orgs: list[str] = []
        for r in grp:
            o = (r.get("source_organism") or "").strip()
            if o and o not in orgs:
                orgs.append(o)
        best["source_organism"] = orgs[0] if orgs else ""
        best["also_reported_in"] = "; ".join(orgs[1:])
        out.append(best)
    out.sort(
        key=lambda r: (
            r.get("pathway_family") or "",
            r.get("酶") or "",
            r.get("底物") or "",
            r.get("产物") or "",
        )
    )
    return out


def from_plant(path: Path) -> list[dict[str, str]]:
    from enzyme_validate import is_cytochrome_p450_catalyst

    out = []
    if not path.is_file():
        return out
    with path.open(encoding="utf-8-sig", newline="") as f:
        for src in csv.DictReader(f):
            enz = (src.get("酶") or "").strip()
            if not is_cytochrome_p450_catalyst(enz):
                continue
            row = _blank()
            row["cohort"] = "plant"
            row["evidence_origin"] = "literature"
            row["source_db"] = "pdf"
            row["文献标题"] = (src.get("文献标题") or "").strip()
            row["文献ID"] = (src.get("文献ID") or "").strip()
            row["pmid"], row["doi"] = _pmid_doi(row["文献ID"])
            row["source_organism"] = (src.get("source_organism") or src.get("物种") or "").strip()
            row["organism_role"] = "native_producer"
            row["基因"] = (src.get("基因") or "").strip()
            row["酶"] = enz
            row["底物"] = (src.get("底物") or "").strip()
            row["产物"] = (src.get("产物") or "").strip()
            row["reaction_type"] = (src.get("reaction_type") or src.get("反应类型") or "").strip()
            row["evidence_type"] = (src.get("evidence_type") or src.get("证据类型") or "").strip()
            row["confidence"] = (src.get("confidence") or src.get("置信度") or "").strip()
            row["catalytic_polarity"] = (src.get("catalytic_polarity") or "Positive").strip()
            row["claim段原文"] = (
                src.get("supporting_sentence") or src.get("claim段原文") or src.get("evidence_span") or ""
            ).strip()
            row["source_file"] = (src.get("source_file") or src.get("PDF文件名") or "").strip()
            row["genbank_id"] = (src.get("genbank_id") or "").strip()
            row["uniprot_accession"] = (src.get("uniprot_accession") or "").strip()
            row["ai_notes"] = (src.get("ai_notes") or "").strip()
            out.append(row)
    return out


def from_microbe(path: Path, *, require_esp: bool) -> list[dict[str, str]]:
    from enzyme_validate import is_cytochrome_p450_catalyst

    out = []
    if not path.is_file():
        return out
    with path.open(encoding="utf-8-sig", newline="") as f:
        for src in csv.DictReader(f):
            enz = (src.get("酶") or "").strip()
            if not is_cytochrome_p450_catalyst(enz):
                continue
            sub = (src.get("底物") or "").strip()
            prod = (src.get("产物") or "").strip()
            if require_esp and not (sub and prod):
                continue
            row = _blank()
            row["cohort"] = "biosynth_microbe"
            row["evidence_origin"] = (src.get("evidence_origin") or "literature").strip()
            row["source_db"] = (src.get("source_db") or "pdf").strip()
            row["文献标题"] = (src.get("文献标题") or "").strip()
            row["文献ID"] = (src.get("文献ID") or "").strip()
            row["pmid"], row["doi"] = _pmid_doi(
                row["文献ID"], (src.get("pmid") or "").strip(), (src.get("doi") or "").strip()
            )
            row["source_organism"] = (src.get("source_organism") or src.get("物种") or "").strip()
            row["organism_role"] = (src.get("organism_role") or "").strip()
            row["基因"] = (src.get("基因") or "").strip()
            row["酶"] = enz
            row["mutant_id"] = (src.get("mutant_id") or "").strip()
            row["底物"] = sub
            row["产物"] = prod
            row["reaction_type"] = (src.get("reaction_type") or src.get("反应类型") or "").strip()
            row["evidence_type"] = (src.get("evidence_type") or src.get("证据类型") or "").strip()
            row["confidence"] = (src.get("confidence") or src.get("置信度") or "").strip()
            row["catalytic_polarity"] = "Positive"
            row["claim段原文"] = (src.get("claim段原文") or src.get("supporting_sentence") or "").strip()
            row["source_file"] = (src.get("source_file") or src.get("PDF文件名") or "").strip()
            row["bgc_id"] = (src.get("bgc_id") or "").strip()
            row["genbank_id"] = (src.get("genbank_id") or "").strip()
            row["uniprot_accession"] = (src.get("uniprot_accession") or "").strip()
            row["ai_notes"] = (src.get("ai_notes") or "").strip()
            out.append(row)
    return out


def from_phase2_selected(path: Path) -> list[dict[str, str]]:
    """Curated Phase-2 biosynthetic_event rows (Gold + one-step Silver)."""
    out: list[dict[str, str]] = []
    if not path.is_file():
        return out
    with path.open(encoding="utf-8-sig", newline="") as f:
        for src in csv.DictReader(f):
            row = _blank()
            for k in UNIFIED:
                if k in src:
                    row[k] = (src.get(k) or "").strip()
            row["cohort"] = row["cohort"] or "phase2_gap_pathways"
            row["evidence_origin"] = "literature"
            row["source_db"] = "pdf_phase2"
            row["organism_role"] = row["organism_role"] or "native_producer"
            row["catalytic_polarity"] = row["catalytic_polarity"] or "Positive"
            out.append(row)
    return out


def main() -> None:
    plant = from_plant(REPO / "output" / "reactions_cleaned.csv")
    micro_lit = from_microbe(
        REPO / "output" / "biosynth_microbe" / "cyp_reactions_from_literature.csv",
        require_esp=False,
    )
    micro_db = from_microbe(
        REPO / "output" / "biosynth_microbe" / "cyp_reactions_from_databases.csv",
        require_esp=True,
    )
    phase2 = from_phase2_selected(
        REPO / "output" / "np_biosynth" / "phase2" / "events_merge_selected.csv"
    )
    phase2b = from_phase2_selected(
        REPO / "output" / "np_biosynth" / "phase2b" / "events_merge_selected.csv"
    )
    phase3 = from_phase2_selected(
        REPO / "output" / "np_biosynth" / "phase3" / "events_merge_selected.csv"
    )
    sniper = from_phase2_selected(
        REPO / "output" / "np_biosynth" / "sniper" / "events_merge_selected.csv"
    )
    sniper_plant = from_phase2_selected(
        REPO / "output" / "np_biosynth" / "sniper_plant" / "events_merge_selected.csv"
    )
    for r in phase2b:
        r["cohort"] = "phase2b_named_enzymes"
        r["source_db"] = "pdf_phase2b"
    for r in phase3:
        r["cohort"] = "phase3_mibig_literature"
        r["source_db"] = "pdf_phase3"
    for r in sniper:
        r["cohort"] = "sniper_foundational"
        r["source_db"] = "pdf_sniper"
    for r in sniper_plant:
        r["cohort"] = "sniper_plant"
        r["source_db"] = "pdf_sniper_plant"
    random10 = from_plant(REPO / "output" / "review_random10_cleaned" / "random10_清晰claim提取表.csv")
    for r in random10:
        if not r["source_organism"] or r["source_organism"].lower() in {"this is", "enzyme is"}:
            r["source_organism"] = (r.get("文献标题") or "")[:80]
        r["cohort"] = "literature_review10"

    merged: list[dict[str, str]] = []
    seen: set[tuple[str, ...]] = set()
    for block in (plant, micro_lit, micro_db, phase2, phase2b, phase3, sniper, sniper_plant, random10):
        for row in block:
            if not keep_biosynthesis_row(row):
                continue
            key = _dedupe_key(row)
            if key in seen:
                continue
            seen.add(key)
            merged.append(row)

    merged = collapse_same_reaction(merged)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=UNIFIED, extrasaction="ignore")
        w.writeheader()
        w.writerows(merged)
    with OUT_ALIAS.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=UNIFIED, extrasaction="ignore")
        w.writeheader()
        w.writerows(merged)

    from collections import Counter

    c = Counter(r["cohort"] for r in merged)
    print(f"wrote {len(merged)} biosynthesis CYP rows → {OUT}")
    print(f"alias → {OUT_ALIAS}")
    print("by pathway:", dict(Counter(r["pathway_family"] for r in merged)))
    print("by cohort:", dict(c))
    print("producer species (metadata only):", len({r["source_organism"] for r in merged}))


if __name__ == "__main__":
    main()
