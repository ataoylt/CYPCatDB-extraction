"""
轻量级确定性物种打捞：从 ai_notes / 文献标题正则提取拉丁双名，不调用 LLM。
适用于 Bronze/Silver 中 source_organism 为 Floral volatile 等功能描述的行。
"""

from __future__ import annotations

import csv
import os
from pathlib import Path

from organism_validate import (
    classify_organism_status,
    is_functional_organism_descriptor,
    is_fake_garbage_organism,
    is_needs_salvage_organism,
    is_valid_plant_source_organism,
    needs_species_reinfer,
    normalize_latin_organism,
    salvage_organism_from_context,
)

SALVAGE_LIGHT_NOTE = "species_salvage_light (regex from ai_notes)"


def _default_input(repo_root: Path) -> Path:
    raw = (os.environ.get("P450_SPECIES_SALVAGE_LIGHT_INPUT") or "").strip()
    if raw:
        p = Path(raw).expanduser()
        return p if p.is_absolute() else (repo_root / p)
    for name in (
        "output/reactions_mass_validated.csv",
        "output/reactions_enriched_latest.csv",
        "output/reactions_enriched.csv",
        "output/reactions_cleaned.csv",
    ):
        p = repo_root / name
        if p.is_file():
            return p
    return repo_root / "output" / "reactions_mass_validated.csv"


def needs_light_salvage(organism: str | None) -> bool:
    org = (organism or "").strip()
    if not org:
        return True
    if is_needs_salvage_organism(org):
        return True
    if is_functional_organism_descriptor(org):
        return True
    if is_fake_garbage_organism(org):
        return True
    status, _ = classify_organism_status(org)
    return status in ("fake_garbage", "needs_salvage", "missing", "suspicious")


def salvage_row_organism(row: dict[str, str]) -> tuple[str, bool]:
    """返回 (新物种, 是否更新)。"""
    cur = (row.get("source_organism") or "").strip()
    if not needs_light_salvage(cur):
        return cur, False
    salvaged = salvage_organism_from_context(
        cur,
        ai_notes=row.get("ai_notes") or "",
        literature_title=row.get("文献标题") or "",
    )
    if (
        salvaged
        and salvaged != cur
        and is_valid_plant_source_organism(salvaged)
        and not is_fake_garbage_organism(salvaged)
    ):
        return normalize_latin_organism(salvaged), True
    return cur, False


def run_species_salvage_light(
    repo_root: Path,
    *,
    input_csv: Path | None = None,
    output_csv: Path | None = None,
    tier_filter: frozenset[str] | None = None,
) -> tuple[Path, int]:
    """
    扫描表内假物种/功能描述行，从 ai_notes 打捞拉丁学名并写回。
    tier_filter 可选：仅处理 data_tier 在集合内的行（如 Bronze,Silver）。
    """
    inp = input_csv or _default_input(repo_root)
    out = output_csv or inp
    rows = list(csv.DictReader(inp.open(encoding="utf-8-sig")))
    updated = 0
    scanned = 0

    for row in rows:
        tier = (row.get("data_tier") or "").strip()
        if tier_filter and tier not in tier_filter:
            continue
        if not needs_species_reinfer(row.get("source_organism")) and not needs_light_salvage(
            row.get("source_organism")
        ):
            continue
        scanned += 1
        new_org, changed = salvage_row_organism(row)
        if changed:
            row["source_organism"] = new_org
            st, note = classify_organism_status(new_org)
            row["species_status"] = st
            row["species_status_note"] = SALVAGE_LIGHT_NOTE
            row["species_review_status"] = "approved"
            row["species_review_note"] = note or SALVAGE_LIGHT_NOTE
            updated += 1

    fields = list(rows[0].keys()) if rows else []
    for col in (
        "species_status",
        "species_status_note",
        "species_review_status",
        "species_review_note",
    ):
        if col not in fields:
            fields.append(col)

    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    print(
        f"轻量物种打捞：扫描 {scanned} 行，更新 {updated} 行 → {out.resolve()}"
    )
    return out, updated
