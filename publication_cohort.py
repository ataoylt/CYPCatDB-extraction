"""
Frozen publication cohort management — versioned paper-ready subsets.
"""

from __future__ import annotations

import csv
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

DEFAULT_COHORT_ID = "PCYPCatDB-PUB-v1"
COHORTS_DIR_REL = "output/provenance/cohorts"
PUBLICATION_MANIFEST_REL = "output/provenance/publication_manifest.json"


def cohort_csv_path(repo_root: Path, cohort_id: str) -> Path:
    safe = cohort_id.replace("/", "_")
    return repo_root / COHORTS_DIR_REL / f"{safe}.csv"


def publication_manifest_path(repo_root: Path) -> Path:
    return repo_root / PUBLICATION_MANIFEST_REL


def is_gold_tier(row: dict[str, str]) -> bool:
    return (row.get("gold_tier") or row.get("data_tier") or "").strip().lower() == "gold"


def is_rc_complete(row: dict[str, str]) -> bool:
    return (row.get("mass_check") or "").strip().lower() == "pass"


def select_publication_rows(
    rows: list[dict[str, str]],
    *,
    require_rc: bool = True,
    min_evidence_score: float = 0.75,
) -> list[dict[str, str]]:
    from span_resolver import gold_span_gate

    cohort: list[dict[str, str]] = []
    for row in rows:
        if not is_gold_tier(row):
            continue
        if require_rc and not is_rc_complete(row):
            continue
        ok, _reason = gold_span_gate(row)
        if not ok:
            continue
        try:
            score = float(row.get("evidence_score") or 0)
        except (TypeError, ValueError):
            score = 0.0
        if score < min_evidence_score:
            continue
        out_row = dict(row)
        out_row["publication_status"] = "publication_ready"
        cohort.append(out_row)
    return cohort


def freeze_cohort(
    repo_root: Path,
    cohort_rows: list[dict[str, str]],
    *,
    cohort_id: str = DEFAULT_COHORT_ID,
    source_csv: Path,
    allow_overwrite: bool = False,
) -> dict[str, Any]:
    from provenance_ssot import git_commit_short, sha256_file

    out_csv = cohort_csv_path(repo_root, cohort_id)
    manifest_path = publication_manifest_path(repo_root)

    if out_csv.is_file() and not allow_overwrite:
        raise FileExistsError(
            f"Frozen cohort already exists: {out_csv}\n"
            "Use --new-cohort or --allow-overwrite to replace."
        )

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    for row in cohort_rows:
        row["cohort_id"] = cohort_id
        row["publication_status"] = "publication_ready"

    fieldnames: list[str] = []
    seen: set[str] = set()
    if cohort_rows:
        for key in cohort_rows[0].keys():
            seen.add(key)
            fieldnames.append(key)
    for col in ("cohort_id", "publication_status"):
        if col not in seen:
            fieldnames.append(col)

    with out_csv.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(cohort_rows)

    payload: dict[str, Any] = {
        "cohort_id": cohort_id,
        "dataset_name": "PCYPCatDB",
        "frozen_at": datetime.now(timezone.utc).isoformat(),
        "record_count": len(cohort_rows),
        "source_ssot": str(source_csv),
        "source_ssot_sha256": sha256_file(source_csv) if source_csv.is_file() else "",
        "cohort_csv": str(out_csv.relative_to(repo_root)) if out_csv.is_relative_to(repo_root) else str(out_csv),
        "cohort_sha256": sha256_file(out_csv),
        "git_commit": git_commit_short(repo_root),
        "criteria": {
            "gold_tier": True,
            "rc_complete": True,
            "gold_span_gate": True,
            "min_evidence_score": 0.75,
        },
    }
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    return payload


def stamp_cohort_on_ssot(
    ssot_rows: list[dict[str, str]],
    cohort_rows: list[dict[str, str]],
    cohort_id: str,
) -> int:
    cohort_ids = {(r.get("记录ID") or "").strip() for r in cohort_rows}
    stamped = 0
    for row in ssot_rows:
        rid = (row.get("记录ID") or "").strip()
        if rid in cohort_ids:
            row["cohort_id"] = cohort_id
            row["publication_status"] = "publication_ready"
            stamped += 1
    return stamped
