"""Register the missing PDF assets for externally imported review decisions.

The UniProtKB/NCBI external import created `paper` rows and `review_decision`
rows that cite a `body_asset_sha256`, but never wrote the matching
`document_asset` row.  `scripts/publication_v1/verify.py` requires every
decision to link an available asset whose file digest equals the recorded
hash, so those decisions fail the check even though the PDF is present in
`output/pdfs/`.

This script only registers assets: it matches a decision's `body_asset_sha256`
against the digest of a local PDF and inserts the `document_asset` row that
the decision already claims.  No decision, event, grade, Gold, G6 or training
row is modified.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sqlite3
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CURRENT = ROOT / "data/curation/publication_v1/current.json"
PDF_DIR = ROOT / "output/pdfs"
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
AUDIT = OUT / "P1_MISSING_ASSET_REGISTRATION_AUDIT.tsv"
RECEIPT = OUT / "P1_MISSING_ASSET_REGISTRATION_RECEIPT.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def local_pdf_index() -> dict[str, Path]:
    """Digest -> path for every local PDF, so decisions can be matched by hash."""
    index: dict[str, Path] = {}
    for path in PDF_DIR.rglob("*.pdf"):
        try:
            digest = sha256(path)
        except OSError:
            continue
        # Prefer the shortest relative path when a PDF exists in several places.
        existing = index.get(digest)
        if existing is None or len(str(path)) < len(str(existing)):
            index[digest] = path
    # The P450Rdb import read its source PDFs out of these work directories, not
    # out of `output/pdfs`, so their decisions could not be matched by the index
    # built above.  Include them so those decisions can be linked again.
    for work_dir in ("work/p450rdb_newpdf_20261118", "work/p450rdb_zip2_20261119"):
        base = ROOT / work_dir
        if not base.exists():
            continue
        for path in base.rglob("*"):
            if not path.is_file() or path.suffix.lower() != ".pdf":
                continue
            try:
                digest = sha256(path)
            except OSError:
                continue
            existing = index.get(digest)
            if existing is None or len(str(path)) < len(str(existing)):
                index[digest] = path
    # Some P450Rdb decisions cite the source CSV itself as the body asset.  Those
    # CSVs are part of the frozen v0.9 input bundle and are the referenced body.
    for csv_path in (
        ROOT / "outputs/publication_validation_v09_20261101/raw/p450rdb_reactions.csv",
        ROOT / "outputs/publication_validation_v09_20261101/raw/p450rdb_enzymes.csv",
        ROOT / "outputs/publication_validation_v09_20261101/raw/p450rdb_compounds.csv",
    ):
        if not csv_path.exists():
            continue
        try:
            digest = sha256(csv_path)
        except OSError:
            continue
        index.setdefault(digest, csv_path)
    return index


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--apply", action="store_true",
                        help="insert the missing document_asset rows")
    args = parser.parse_args()

    pointer = json.loads(CURRENT.read_text())
    db_path = ROOT / pointer["database"]
    before_sha = sha256(db_path)

    index = local_pdf_index()
    print(f"local PDFs indexed: {len(index)}")

    conn = sqlite3.connect(db_path, isolation_level=None)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")

    orphans = conn.execute("""
        SELECT d.decision_id, d.paper_id, d.body_asset_sha256
        FROM review_decision d
        WHERE NOT EXISTS (
            SELECT 1 FROM document_asset a
            WHERE a.paper_id = d.paper_id AND a.sha256 = d.body_asset_sha256)
        GROUP BY d.paper_id, d.body_asset_sha256
    """).fetchall()

    plan = []
    for row in orphans:
        digest = row["body_asset_sha256"]
        path = index.get(digest)
        plan.append({
            "paper_id": row["paper_id"],
            "body_asset_sha256": digest,
            "local_path": str(path.relative_to(ROOT)) if path else "",
            "action": "REGISTER_ASSET" if path else "NO_LOCAL_PDF",
        })

    summary = {
        "scope": "P1_MISSING_ASSET_REGISTRATION",
        "planned_utc": datetime.now(timezone.utc).isoformat(),
        "orphan_papers": len(orphans),
        "registerable": sum(1 for p in plan if p["action"] == "REGISTER_ASSET"),
        "unmatched": sum(1 for p in plan if p["action"] == "NO_LOCAL_PDF"),
        "applied": False,
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    if not args.apply:
        conn.close()
        return

    backup = db_path.with_suffix(
        f".before_asset_registration_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')}.sqlite")
    shutil.copy2(db_path, backup)

    applied = 0
    try:
        conn.execute("BEGIN IMMEDIATE")
        for item in plan:
            if item["action"] != "REGISTER_ASSET":
                continue
            existing = conn.execute(
                "SELECT asset_id FROM document_asset WHERE paper_id=? AND sha256=?",
                (item["paper_id"], item["body_asset_sha256"])).fetchone()
            if existing:
                continue
            # Only a real PDF may be registered as MAIN_PDF; a decision that cites a
            # source CSV is registered under its own kind so the provenance stays honest.
            kind = "MAIN_PDF" if item["local_path"].lower().endswith(".pdf") else "SOURCE_CSV"
            conn.execute(
                "INSERT INTO document_asset "
                "(paper_id, kind, path, sha256, pages, identity_status) "
                "VALUES (?,?,?,?,?,?)",
                (item["paper_id"], kind, item["local_path"],
                 item["body_asset_sha256"], None,
                 "SOURCE_CONTENT_READ_FOR_LINKED_EVENT_DECISIONS"))
            applied += 1
        conn.execute("COMMIT")
    except Exception:
        conn.execute("ROLLBACK")
        conn.close()
        raise

    conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    integrity = conn.execute("PRAGMA integrity_check").fetchone()[0]
    fk = len(conn.execute("PRAGMA foreign_key_check").fetchall())
    remaining = conn.execute("""
        SELECT count(*) FROM (
          SELECT DISTINCT d.paper_id, d.body_asset_sha256 FROM review_decision d
          WHERE NOT EXISTS (
            SELECT 1 FROM document_asset a
            WHERE a.paper_id = d.paper_id AND a.sha256 = d.body_asset_sha256))
    """).fetchone()[0]
    conn.close()

    with AUDIT.open("w", encoding="utf-8", newline="") as handle:
        handle.write("paper_id\tbody_asset_sha256\tlocal_path\taction\n")
        for item in plan:
            handle.write(f"{item['paper_id']}\t{item['body_asset_sha256']}\t"
                         f"{item['local_path']}\t{item['action']}\n")

    after_sha = sha256(db_path)
    pointer["previous_sha256"] = pointer["sha256"]
    pointer["sha256"] = after_sha
    pointer["last_operation"] = "P1_MISSING_ASSET_REGISTRATION"
    pointer["updated_utc"] = datetime.now(timezone.utc).isoformat()
    CURRENT.write_text(json.dumps(pointer, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    receipt = {
        **summary,
        "applied": True,
        "applied_utc": datetime.now(timezone.utc).isoformat(),
        "assets_registered": applied,
        "remaining_orphan_papers": remaining,
        "action_counts": dict(sorted(Counter(p["action"] for p in plan).items())),
        "before_sha256": before_sha,
        "after_sha256": after_sha,
        "backup": str(backup),
        "integrity_check": integrity,
        "foreign_key_violations": fk,
        "rule": ("Only document_asset rows were inserted; no decision, event, grade, "
                 "Gold, G6, verified_core or training row was modified."),
    }
    RECEIPT.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
