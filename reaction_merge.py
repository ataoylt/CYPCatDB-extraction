"""
合并多份反应抽取 CSV：当前表 + 历史备份/旧表，按反应键去重（新表优先）。
"""

from __future__ import annotations

import csv
import os
import re
from pathlib import Path
from typing import Any

from reaction_normalize import TABLE_COLS, read_legacy_csv, write_table_csv, write_table_md

_WS = re.compile(r"\s+")


def _norm(s: str) -> str:
    return _WS.sub(" ", (s or "").strip().lower())


def _enzyme(row: dict[str, str]) -> str:
    return _norm(row.get("酶") or row.get("enzyme") or row.get("enzyme_name") or "")


def _substrate(row: dict[str, str]) -> str:
    return _norm(row.get("底物") or row.get("substrate") or "")


def _product(row: dict[str, str]) -> str:
    return _norm(row.get("产物") or row.get("product") or "")


def reaction_dedup_key(row: dict[str, str]) -> tuple[str, ...]:
    return (
        _norm(row.get("source_file") or ""),
        _enzyme(row),
        _substrate(row),
        _product(row),
        _norm(row.get("reaction_type") or ""),
    )


def _canonical_row(row: dict[str, str]) -> dict[str, str]:
    """统一到 TABLE_COLS + source_file 列名。"""
    out: dict[str, str] = {c: "" for c in TABLE_COLS}
    out["source_file"] = (row.get("source_file") or "").strip()
    mapping = {
        "文献标题": ("文献标题", "title", "literature_title"),
        "文献ID": ("文献ID", "literature_id", "pmid_doi"),
        "source_organism": ("source_organism", "species", "organism"),
        "基因": ("基因", "gene", "gene_name"),
        "酶": ("酶", "enzyme", "enzyme_name"),
        "底物": ("底物", "substrate"),
        "产物": ("产物", "product"),
        "reaction_type": ("reaction_type",),
        "evidence_type": ("evidence_type",),
        "confidence": ("confidence",),
        "ai_notes": ("ai_notes", "notes"),
        "cofactor": ("cofactor",),
        "catalytic_polarity": ("catalytic_polarity",),
        "review_flag": ("review_flag",),
        "genbank_id": ("genbank_id",),
        "uniprot_accession": ("uniprot_accession", "uniprot_id"),
        "enzyme_class": ("enzyme_class",),
        "non_cyp_warning": ("non_cyp_warning",),
        "text_section": ("text_section",),
    }
    for col, aliases in mapping.items():
        for alias in aliases:
            v = (row.get(alias) or "").strip()
            if v:
                out[col] = v
                break
    return out


def _fill_missing(base: dict[str, str], other: dict[str, str]) -> dict[str, str]:
    merged = dict(base)
    for k, v in other.items():
        if not (merged.get(k) or "").strip() and (v or "").strip():
            merged[k] = v
    return merged


def merge_reaction_csvs(
    primary_rows: list[dict[str, str]],
    secondary_rows: list[dict[str, str]],
    *,
    prefer: str = "primary",
) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """合并两份反应表；同键冲突时 prefer=primary 保留主表行并补全空字段。"""
    primary = [_canonical_row(r) for r in primary_rows]
    secondary = [_canonical_row(r) for r in secondary_rows]
    from enzyme_validate import is_cytochrome_p450_catalyst

    primary = [r for r in primary if is_cytochrome_p450_catalyst(r.get("酶") or "", gene=r.get("基因"))]
    secondary = [r for r in secondary if is_cytochrome_p450_catalyst(r.get("酶") or "", gene=r.get("基因"))]

    by_key: dict[tuple[str, ...], dict[str, str]] = {}
    order: list[tuple[str, ...]] = []

    def _insert(row: dict[str, str], *, from_secondary: bool) -> None:
        k = reaction_dedup_key(row)
        if k in by_key:
            if prefer == "primary" and not from_secondary:
                by_key[k] = _fill_missing(row, by_key[k])
            elif prefer == "primary" and from_secondary:
                by_key[k] = _fill_missing(by_key[k], row)
            return
        by_key[k] = row
        order.append(k)

    for r in primary:
        _insert(r, from_secondary=False)
    added_from_secondary = 0
    for r in secondary:
        k = reaction_dedup_key(r)
        if k not in by_key:
            added_from_secondary += 1
        _insert(r, from_secondary=True)

    merged = [by_key[k] for k in order]
    stats = {
        "primary_rows": len(primary_rows),
        "secondary_rows": len(secondary_rows),
        "merged_rows": len(merged),
        "added_from_secondary": added_from_secondary,
        "overlap_keys": len(primary) + len(secondary) - len(merged) - added_from_secondary,
        "primary_unique_keys": len({reaction_dedup_key(r) for r in primary}),
        "secondary_unique_keys": len({reaction_dedup_key(r) for r in secondary}),
    }
    return merged, stats


def _resolve_path(repo_root: Path, raw: str) -> Path:
    p = Path(raw.strip())
    return p if p.is_absolute() else (repo_root / p)


def _default_legacy_path(repo_root: Path) -> Path | None:
    env = (os.environ.get("P450_MERGE_LEGACY") or "").strip()
    if env:
        p = _resolve_path(repo_root, env)
        return p if p.is_file() else None
    backup_dir = repo_root / "output"
    backups = sorted(
        backup_dir.glob("backup_*/reactions_from_downloaded_pdfs.csv"),
        key=lambda p: p.stat().st_mtime,
        reverse=True,
    )
    return backups[0] if backups else None


def run_merge_reaction_sources(repo_root: Path) -> tuple[Path, Path, dict[str, Any]]:
    """默认：当前 reactions_from_downloaded_pdfs.csv + 最新 backup 或 P450_MERGE_LEGACY。"""
    out_dir = repo_root / "output"
    primary_path = _resolve_path(
        repo_root,
        os.environ.get("P450_MERGE_PRIMARY") or "output/reactions_from_downloaded_pdfs.csv",
    )
    legacy_path = _default_legacy_path(repo_root)
    if not primary_path.is_file():
        raise FileNotFoundError(f"主表不存在: {primary_path}")
    if legacy_path is None or not legacy_path.is_file():
        raise FileNotFoundError(
            "未找到历史表。请设置 P450_MERGE_LEGACY=path/to/old.csv "
            "或保留 output/backup_*/reactions_from_downloaded_pdfs.csv"
        )

    primary_rows = read_legacy_csv(primary_path)
    secondary_rows = read_legacy_csv(legacy_path)
    merged, stats = merge_reaction_csvs(primary_rows, secondary_rows)
    stats["primary_path"] = str(primary_path)
    stats["legacy_path"] = str(legacy_path)

    merged_csv = out_dir / "reactions_from_downloaded_pdfs_merged.csv"
    merged_md = out_dir / "reactions_from_downloaded_pdfs_merged.md"
    write_table_csv(merged, merged_csv)
    write_table_md(merged, merged_md)

    replace = (os.environ.get("P450_MERGE_REPLACE_MAIN") or "1").strip().lower() not in (
        "0",
        "false",
        "no",
    )
    if replace:
        main_csv = out_dir / "reactions_from_downloaded_pdfs.csv"
        main_md = out_dir / "reactions_from_downloaded_pdfs.md"
        write_table_csv(merged, main_csv)
        write_table_md(merged, main_md)
        stats["main_replaced"] = True
        stats["main_csv"] = str(main_csv)
    else:
        stats["main_replaced"] = False

    return merged_csv, merged_md, stats
