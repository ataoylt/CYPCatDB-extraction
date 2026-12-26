"""
Provenance Single Source of Truth (SSOT) — canonical dataset path and legacy guards.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from evidence_infrastructure import (
    CANONICAL_MANIFEST_REL,
    CANONICAL_PROVENANCE_REL,
    DATASET_VERSION,
    LEGACY_MASTER_CSV_NAMES,
    PROVENANCE_VERSION,
)

ALLOW_LEGACY_ENV = "PROVENANCE_ALLOW_LEGACY"
DATASET_NAME = "PCYPCatDB"


def repo_provenance_csv(repo_root: Path) -> Path:
    return repo_root / CANONICAL_PROVENANCE_REL


def repo_manifest_path(repo_root: Path) -> Path:
    return repo_root / CANONICAL_MANIFEST_REL


def is_legacy_provenance_csv(path: Path) -> bool:
    name = path.name
    if name in LEGACY_MASTER_CSV_NAMES:
        return True
    if name.endswith(".provenance.csv") and "PCYPCatDB_provenance" not in name:
        # ad-hoc backfill outputs are not SSOT
        return name != "PCYPCatDB_provenance_v3.csv"
    return False


def assert_production_provenance_csv(path: Path) -> None:
    """
    Raise ValueError if a non-SSOT CSV is used in production pipelines.

    Set PROVENANCE_ALLOW_LEGACY=1 to bypass (dev / migration only).
    """
    if os.environ.get(ALLOW_LEGACY_ENV, "").strip().lower() in ("1", "true", "yes"):
        return
    resolved = path.resolve()
    name = resolved.name
    if name == "PCYPCatDB_provenance_v3.csv":
        return
    if is_legacy_provenance_csv(resolved):
        raise ValueError(
            f"Legacy/non-SSOT provenance CSV blocked: {path}\n"
            f"Use canonical: {CANONICAL_PROVENANCE_REL}\n"
            f"Or set {ALLOW_LEGACY_ENV}=1 for one-off migration."
        )


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_commit_short(repo_root: Path) -> str:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=repo_root,
            capture_output=True,
            text=True,
            check=True,
            timeout=5,
        )
        return out.stdout.strip()[:12]
    except Exception:
        return ""


def compute_dataset_stats(rows: list[dict[str, str]]) -> dict[str, Any]:
    from span_resolver import is_span_resolved

    total = len(rows)
    resolved = sum(1 for r in rows if is_span_resolved(r))
    publication = sum(
        1 for r in rows if (r.get("publication_status") or "").strip() == "publication_ready"
    )
    coverage_pct = round(resolved / total * 100, 1) if total else 0.0
    return {
        "records": total,
        "resolved_spans": resolved,
        "evidence_span_coverage": coverage_pct,
        "publication_cohort": publication,
    }


def write_manifest(
    csv_path: Path,
    *,
    repo_root: Path,
    row_count: int | None = None,
    rows: list[dict[str, str]] | None = None,
    extra: dict[str, Any] | None = None,
) -> Path:
    manifest_path = repo_manifest_path(repo_root)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    stats = compute_dataset_stats(rows) if rows else {}
    count = row_count if row_count is not None else stats.get("records", 0)
    rel_csv = (
        str(csv_path.relative_to(repo_root))
        if csv_path.is_relative_to(repo_root)
        else str(csv_path)
    )
    payload = {
        "dataset_name": DATASET_NAME,
        "version": DATASET_VERSION,
        "provenance_version": PROVENANCE_VERSION,
        "created_at": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
        "published_at": datetime.now(timezone.utc).isoformat(),
        "source_csv": rel_csv,
        "canonical_csv": rel_csv,
        "sha256": sha256_file(csv_path),
        "row_count": count,
        "records": count,
        "git_commit": git_commit_short(repo_root),
        **stats,
        **(extra or {}),
    }
    manifest_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    return manifest_path


def load_manifest(repo_root: Path) -> dict[str, Any]:
    path = repo_manifest_path(repo_root)
    if not path.is_file():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def publish_provenance_csv(
    source_csv: Path,
    repo_root: Path,
    *,
    inject_version_columns: bool = True,
) -> tuple[Path, Path]:
    """
    Copy/normalize a provenance-enriched CSV to the canonical SSOT location + manifest.
    """
    from evidence_infrastructure import attach_infrastructure_fields
    from span_resolver import PROVENANCE_COLS, attach_evidence_span

    dest = repo_provenance_csv(repo_root)
    dest.parent.mkdir(parents=True, exist_ok=True)

    with source_csv.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))

    fieldnames: list[str] = []
    seen: set[str] = set()
    if rows:
        for key in rows[0].keys():
            seen.add(key)
            fieldnames.append(key)
    for col in (
        "dataset_version",
        "provenance_version",
        *PROVENANCE_COLS,
        "evidence_status",
        "evidence_span_hash",
        "evidence_score",
        "evidence_claim",
        "supporting_sentence",
        "extraction_confidence",
        "entity_aliases",
        "entity_match_score",
        "publication_status",
        "cohort_id",
        "evidence_attribution",
        "provenance_status",
        "provenance_failure_reason",
        "sub_atom_idx",
        "prod_atom_idx",
        "rc_changed_bonds",
        "rc_is_conflict",
        "rc_label_complete",
        "curation_queue",
    ):
        if col not in seen:
            fieldnames.append(col)

    for row in rows:
        if inject_version_columns:
            if not (row.get("evidence_span") or "").strip():
                attach_evidence_span(row, repo_root=repo_root)
            attach_infrastructure_fields(row)
        row.setdefault("dataset_version", DATASET_VERSION)
        row.setdefault("provenance_version", PROVENANCE_VERSION)

    with dest.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    manifest = write_manifest(dest, repo_root=repo_root, rows=rows)
    return dest, manifest


def republish_ssot(
    repo_root: Path,
    rows: list[dict[str, str]],
    fieldnames: list[str],
    *,
    csv_path: Path | None = None,
    changed_ids: set[str] | None = None,
    validate: bool = True,
    refresh_spans: bool = True,
) -> tuple[Path, Path, dict[str, Any]]:
    """
    Write rows to canonical SSOT, optionally refresh evidence on changed records, validate, update manifest.

    Set refresh_spans=False when only metadata (e.g. section_name) changed — avoids overwriting fixes.
    """
    from evidence_infrastructure import attach_infrastructure_fields
    from span_resolver import attach_evidence_span, normalize_section_name

    dest = csv_path or repo_provenance_csv(repo_root)
    dest.parent.mkdir(parents=True, exist_ok=True)

    if changed_ids:
        by_id = {r.get("记录ID", ""): r for r in rows}
        for rid in changed_ids:
            row = by_id.get(rid)
            if not row:
                continue
            preserved_section = normalize_section_name(row.get("section_name") or "")
            if refresh_spans:
                attach_evidence_span(row, repo_root=repo_root)
                # Keep primary section if relocator already fixed it
                if preserved_section not in ("Unknown", "Introduction", "Discussion", ""):
                    row["section_name"] = preserved_section
            attach_infrastructure_fields(row)

    for col in ("dataset_version", "provenance_version"):
        if col not in fieldnames:
            fieldnames.append(col)
    for row in rows:
        row.setdefault("dataset_version", DATASET_VERSION)
        row.setdefault("provenance_version", PROVENANCE_VERSION)

    with dest.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    validation: dict[str, Any] = {"ok": True, "skipped": True}
    if validate:
        from provenance_validate import validate_rows

        validation = validate_rows(rows, repo_root=repo_root)

    manifest = write_manifest(dest, repo_root=repo_root, rows=rows)
    return dest, manifest, validation


def resolve_production_csv(repo_root: Path, explicit: Path | None = None) -> Path:
    """Return SSOT CSV path; explicit must pass legacy guard."""
    if explicit is not None:
        assert_production_provenance_csv(explicit)
        return explicit
    canonical = repo_provenance_csv(repo_root)
    if not canonical.is_file():
        raise FileNotFoundError(
            f"Canonical provenance CSV missing: {canonical}\n"
            f"Run: python scripts/publish_provenance_ssot.py --source <provenance.csv>"
        )
    return canonical
