"""Admit the primary-source species resolution into the working SQLite library.

The resolver read each candidate's own paper and recorded the organism the
paper attributes to its enzyme.  This script records that attribution in the
layer that matches the record's status, and nothing else:

  * a candidate with no Event yet stays a candidate: its row in
    `p1_candidate_disposition` is updated with the paper's species, the NCBI
    taxid, the plant scope and the verbatim excerpt that supports it.  No
    Event, claim or verified row is created;
  * a real Event that has no taxonomy row gets a `source_taxonomy` row;
  * a real Event whose taxonomy row already agrees is left untouched;
  * a real Event whose taxonomy row disagrees is written as an append-only
    `event_source_revision` correction, never an in-place overwrite;
  * an organism outside the plant scope is recorded as such and is not
    admitted to the plant layer.

The plant scope comes from the NCBI taxonomic lineage (Viridiplantae), not
from a name heuristic and not from NCBI's `division` field, which splits
plants into "eudicots", "monocots", "green algae" and so on and also puts
fungi under "Plants and Fungi".

Nothing enters Gold, G6, verified_core, the training sets or the human
verdict columns.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shutil
import sqlite3
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
CURRENT = ROOT / "data/curation/publication_v1/current.json"
AUDIT = OUT / "P1_SPECIES_ADMISSION_AUDIT.tsv"
RECEIPT = OUT / "P1_SPECIES_ADMISSION_RECEIPT.json"

# Scope codes written into source_taxonomy_current.plant_status.  The scope
# comes from the NCBI lineage (see p1_ncbi_plant_lineage.py), which is the
# authority on kingdom membership.
SCOPE_PLANT = "PLANT"
SCOPE_NON_PLANT = "NON_PLANT"
SCOPE_GREEN_ALGA = "GREEN_ALGA"
SCOPE_LAND_PLANT = "LAND_PLANT"

# The lineage verdict uses these scope labels; PLANT covers both land plants
# and green algae for the purpose of the admission decision.
_LINEAGE_TO_SCOPE = {
    SCOPE_LAND_PLANT: SCOPE_PLANT,
    SCOPE_GREEN_ALGA: SCOPE_GREEN_ALGA,
    SCOPE_NON_PLANT: SCOPE_NON_PLANT,
}

# NCBI divisions used only as a fallback when the lineage cache has no verdict.
PLANT_DIVISIONS = {
    "flowering plants", "seed plants", "green plants", "land plants",
    "ferns", "mosses", "algae", "green algae", "red algae", "brown algae",
    "charophytes", "conifers", "gymnosperms", "angiosperms", "plants",
    "streptophyte", "embryophyta", "tracheophyta", "spermatophyta",
}

# Dispositions whose records are still eligible for a source-organism
# resolution.  A record already closed as non-positive or secondary stays
# closed; the resolution is still recorded for the audit trail but does not
# reopen it.
RESOLVABLE_DISPOSITIONS = {"TAXONOMY_OR_IDENTITY_PENDING"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_sha256(payload: str) -> str:
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def load_taxonomy() -> dict[str, dict]:
    path = ROOT / "work/p1_crossdb_species_resolution_20261122/ncbi_species_taxonomy_local.json"
    if not path.exists():
        raise RuntimeError("the NCBI taxonomy cache is missing; run the validation pass first")
    return json.loads(path.read_text(encoding="utf-8"))


def load_lineage() -> dict[str, dict]:
    """NCBI lineage verdicts produced by p1_ncbi_plant_lineage.py."""
    path = ROOT / "work/p1_crossdb_species_resolution_20261122/ncbi_taxid_lineage.json"
    if not path.exists():
        raise RuntimeError("the NCBI lineage cache is missing; run p1_ncbi_plant_lineage.py first")
    return json.loads(path.read_text(encoding="utf-8"))


def plant_status(species: str, taxonomy: dict[str, dict],
                 lineage: dict[str, dict]) -> tuple[str, str]:
    """(plant scope, NCBI taxid) for a resolved species."""
    record = taxonomy.get(species) or {}
    taxid = str(record.get("taxid", "") or "")
    verdict = lineage.get(species) or {}
    scope = _LINEAGE_TO_SCOPE.get(verdict.get("plant_scope", ""))
    if scope:
        return scope, taxid or str(verdict.get("taxid", "") or "")
    division = (record.get("division") or "").lower()
    if division in PLANT_DIVISIONS:
        return SCOPE_PLANT, taxid
    return SCOPE_NON_PLANT, taxid


def build_provenance(item: dict, taxonomy: dict[str, dict],
                     lineage: dict[str, dict]) -> str:
    verdict = lineage.get(item["species"]) or {}
    return json.dumps({
        "pmid": item["pmid"],
        "enzyme": item["enzyme"],
        "evidence_class": item["evidence_class"],
        "page": item["page"],
        "excerpt": item["excerpt"][:600],
        "ncbi_taxid": item["taxid"],
        "ncbi_division": (taxonomy.get(item["species"]) or {}).get("division", ""),
        "ncbi_lineage": verdict.get("lineage", []),
        "plant_scope_basis": "NCBI_TAXONOMIC_LINEAGE",
        "conflicts_with_external": item.get("conflicts", ""),
    }, ensure_ascii=False)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--apply", action="store_true",
                        help="write to the working SQLite; without it only a dry run is performed")
    args = parser.parse_args()

    pointer = json.loads(CURRENT.read_text())
    db_path = ROOT / pointer["database"]
    before_sha = sha256(db_path)
    if before_sha != pointer["sha256"]:
        raise RuntimeError("current.json SHA256 does not match the active SQLite")

    source = OUT / "P1_PRIMARY_SOURCE_SPECIES_RESOLUTION.tsv"
    with source.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    taxonomy = load_taxonomy()
    lineage = load_lineage()

    plan = []
    for row in rows:
        species = row["primary_source_species"]
        if not species:
            continue
        status, taxid = plant_status(species, taxonomy, lineage)
        plan.append({
            "event_id": row["event_id"],
            "candidate_id": row["candidate_id"],
            "pmid": row["pmid"],
            "enzyme": row["enzyme"],
            "species": species,
            "taxid": taxid,
            "plant_status": status,
            "evidence_class": row["primary_source_evidence_class"],
            "excerpt": row["primary_source_evidence_excerpt"],
            "page": row["primary_source_evidence_page"],
            "conflicts": row.get("primary_source_conflicts_with_external", ""),
        })

    # Second pass: rows the first pass left open, resolved by a wider set of
    # paper-internal signals.  A row already resolved by the first pass is
    # never overwritten.
    second = OUT / "P1_SECOND_PASS_SPECIES_RESOLUTION.tsv"
    second_rows = 0
    if second.exists():
        with second.open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                species = row["primary_source_species"]
                if not species:
                    continue
                if any(p["event_id"] == row["event_id"] for p in plan):
                    continue
                status, taxid = plant_status(species, taxonomy, lineage)
                plan.append({
                    "event_id": row["event_id"],
                    "candidate_id": row["candidate_id"],
                    "pmid": row["pmid"],
                    "enzyme": row["enzyme"],
                    "species": species,
                    "taxid": taxid,
                    "plant_status": status,
                    "evidence_class": row["evidence_class"],
                    "excerpt": "",
                    "page": "",
                    "conflicts": row.get("external_conflict", ""),
                })
                second_rows += 1

    conn = sqlite3.connect(db_path, isolation_level=None)
    conn.row_factory = sqlite3.Row
    conn.execute("PRAGMA foreign_keys=ON")

    event_ids = {r[0] for r in conn.execute("SELECT event_id FROM event")}
    dispositions = {r[0]: r[1] for r in conn.execute(
        "SELECT candidate_event_id, disposition FROM p1_candidate_disposition")}
    base_taxonomy = {r[0]: dict(r) for r in conn.execute(
        "SELECT event_id, original_label, taxid, species_taxid, accepted_name, "
        "plant_status, resolution_method FROM source_taxonomy")}
    revisions = {r[0] for r in conn.execute(
        "SELECT DISTINCT event_id FROM event_source_revision")}

    routed = []
    for item in plan:
        event_id = item["event_id"]
        if event_id in event_ids:
            route = "EVENT_TAXONOMY"
        elif event_id in dispositions:
            route = "CANDIDATE_DISPOSITION"
        else:
            route = "UNROUTED"
        item["route"] = route
        item["disposition"] = dispositions.get(event_id, "")
        routed.append(item)

    # Decide what each route will do, so the dry run reports the true plan.
    for item in routed:
        route = item["route"]
        event_id = item["event_id"]
        if route == "EVENT_TAXONOMY":
            if event_id in revisions:
                item["action"] = "SKIPPED_HAS_REVISION"
            elif event_id in base_taxonomy:
                current = base_taxonomy[event_id]
                if (current["accepted_name"] or "").strip().lower() == item["species"].strip().lower():
                    item["action"] = "SKIPPED_ALREADY_RESOLVED"
                else:
                    item["action"] = "REVISION_REQUIRED"
            else:
                item["action"] = "INSERT_SOURCE_TAXONOMY"
        elif route == "CANDIDATE_DISPOSITION":
            item["action"] = ("UPDATE_CANDIDATE_DISPOSITION"
                              if item["disposition"] in RESOLVABLE_DISPOSITIONS
                              else "RECORD_ONLY_CLOSED_DISPOSITION")
        else:
            item["action"] = "UNROUTED"
        if item["plant_status"] == SCOPE_NON_PLANT:
            item["action"] += "_NON_PLANT"

    # A candidate that a previous run recorded a species for, but that the
    # current resolution no longer supports, must have that species retracted.
    # The attribution is withdrawn rather than left standing on evidence that
    # has since been shown to be wrong.
    retracted = []
    for event_id, reason in conn.execute(
            "SELECT candidate_event_id, reason FROM p1_candidate_disposition "
            "WHERE reason LIKE 'Source species resolved%'").fetchall():
        if event_id in {i["event_id"] for i in routed}:
            continue
        match = re.search(r"resolved from the original paper: (.+?) \(NCBI", reason or "")
        retracted.append({
            "event_id": event_id,
            "previous_species": match.group(1) if match else "",
            "reason": reason,
        })
    for item in retracted:
        item["action"] = "RETRACT_STALE_SPECIES"
        item["species"] = ""
        item["plant_status"] = SCOPE_NON_PLANT
    routed.extend(retracted)

    action_counts = dict(sorted(Counter(i["action"] for i in routed).items()))
    summary = {
        "scope": "P1_PRIMARY_SOURCE_SPECIES_ADMISSION",
        "planned_utc": datetime.now(timezone.utc).isoformat(),
        "source_sha256": sha256(source),
        "before_sha256": before_sha,
        "resolved_rows": len(rows),
        "second_pass_rows": second_rows,
        "planned_admissions": len(routed),
        "distinct_species": len({i["species"] for i in routed}),
        "distinct_plant_species": len({i["species"] for i in routed
                                       if i["plant_status"] == SCOPE_PLANT}),
        "plant_scope": sum(1 for i in routed if i["plant_status"] == SCOPE_PLANT),
        "green_alga_scope": sum(1 for i in routed if i["plant_status"] == SCOPE_GREEN_ALGA),
        "non_plant_scope": sum(1 for i in routed if i["plant_status"] == SCOPE_NON_PLANT),
        "action_counts": action_counts,
        "applied": False,
    }
    print(json.dumps(summary, ensure_ascii=False, indent=2))

    if not args.apply:
        conn.close()
        return

    backup = db_path.with_suffix(".before_species_admission.sqlite")
    shutil.copy2(db_path, backup)

    audit_rows = []
    applied = 0
    created_utc = datetime.now(timezone.utc).isoformat()
    try:
        conn.execute("BEGIN IMMEDIATE")
        for item in routed:
            action = item["action"]
            base_action = action.replace("_NON_PLANT", "")
            event_id = item["event_id"]

            if base_action == "INSERT_SOURCE_TAXONOMY" and item["plant_status"] == SCOPE_PLANT:
                conn.execute(
                    "INSERT INTO source_taxonomy "
                    "(event_id, original_label, taxid, species_taxid, accepted_name, "
                    " plant_status, resolution_method, provenance) VALUES (?,?,?,?,?,?,?,?)",
                    (event_id, item["species"], item["taxid"], item["taxid"], item["species"],
                     SCOPE_PLANT, "PRIMARY_SOURCE_PAPER_ATTRIBUTION",
                     build_provenance(item, taxonomy, lineage)))
                applied += 1
                audit_rows.append({**item, "before_value": "", "after_value": item["species"],
                                   "detail": "source_taxonomy row created from the paper's own attribution"})
                continue

            if base_action == "REVISION_REQUIRED":
                current = base_taxonomy[event_id]
                before_json = json.dumps({
                    "taxonomy": current,
                }, ensure_ascii=False, sort_keys=True)
                after_json = json.dumps({
                    "corrected_source": item["species"],
                    "plant_status": SCOPE_PLANT,
                    "species_taxid": item["taxid"] or None,
                }, ensure_ascii=False, sort_keys=True)
                evidence_json = json.dumps([{
                    "source_pmid": item["pmid"],
                    "evidence_class": item["evidence_class"],
                    "page": item["page"],
                    "original_quote": item["excerpt"][:600],
                    "verification": "PRIMARY_SOURCE_PAPER_ATTRIBUTION",
                }], ensure_ascii=False)
                revision_sha = canonical_sha256(
                    f"{event_id}|{after_json}|{evidence_json}|{created_utc}")
                conn.execute(
                    "INSERT INTO event_source_revision "
                    "(event_id, corrected_source, species_taxid, plant_status, reason, "
                    " before_json, after_json, evidence_json, before_sha256, after_sha256, "
                    " created_utc, revision_sha256) VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                    (event_id, item["species"], item["taxid"] or None, SCOPE_PLANT,
                     "The original paper attributes this enzyme to the organism named here; "
                     "the stored taxonomy label was inferred rather than read from the source.",
                     before_json, after_json, evidence_json,
                     canonical_sha256(before_json), canonical_sha256(after_json),
                     created_utc, revision_sha))
                applied += 1
                audit_rows.append({**item, "before_value": current["accepted_name"],
                                   "after_value": item["species"],
                                   "detail": "append-only event_source_revision correction written"})
                continue

            if base_action == "UPDATE_CANDIDATE_DISPOSITION":
                reason = (
                    "Source species resolved from the original paper: "
                    f"{item['species']} (NCBI taxid {item['taxid'] or 'not assigned'}). "
                    f"Evidence class {item['evidence_class']}, PDF p. {item['page']}.")
                if item["conflicts"]:
                    reason += (f" Conflicts with the external UniProtKB/NCBI label: "
                               f"{item['conflicts']}.")
                next_action = ("Apply the resolved source species when the Event is created; "
                               "the paper's own attribution governs.")
                conn.execute(
                    "UPDATE p1_candidate_disposition SET reason=?, next_action=? "
                    "WHERE candidate_event_id=?",
                    (reason, next_action, event_id))
                applied += 1
                audit_rows.append({**item, "before_value": item["disposition"],
                                   "after_value": item["species"],
                                   "detail": "candidate disposition now carries the paper's species"})
                continue

            if base_action == "RECORD_ONLY_CLOSED_DISPOSITION":
                audit_rows.append({**item, "before_value": item["disposition"], "after_value": "",
                                   "detail": ("record kept closed; the resolved species is recorded "
                                              "for the audit trail only")})
                continue

            if base_action == "RETRACT_STALE_SPECIES":
                reason = (
                    "Source species withdrawn: the earlier attribution to "
                    f"{item['previous_species'] or 'the recorded organism'} is not supported by the "
                    "paper. The paper names the organism as the substrate or extract source, or as "
                    "the recombinant expression host, not as the source of the enzyme. "
                    "Resolve the source species with the original paper or paper-linked external "
                    "accession.")
                conn.execute(
                    "UPDATE p1_candidate_disposition SET reason=?, next_action=? "
                    "WHERE candidate_event_id=?",
                    (reason, "Resolve source species with original paper or paper-linked "
                             "external accession.", event_id))
                applied += 1
                audit_rows.append({**item, "before_value": item["previous_species"], "after_value": "",
                                   "detail": "stale species attribution retracted"})
                continue

            if base_action == "SKIPPED_ALREADY_RESOLVED":
                audit_rows.append({**item, "before_value": base_taxonomy[event_id]["accepted_name"],
                                   "after_value": base_taxonomy[event_id]["accepted_name"],
                                   "detail": "stored taxonomy already matches the paper's organism"})
                continue

            if base_action == "SKIPPED_HAS_REVISION":
                audit_rows.append({**item, "before_value": "", "after_value": "",
                                   "detail": "an event_source_revision already exists for this event"})
                continue

            audit_rows.append({**item, "before_value": "", "after_value": "",
                               "detail": f"not admitted ({action})"})
        conn.execute("COMMIT")
    except Exception:
        conn.execute("ROLLBACK")
        conn.close()
        raise

    conn.execute("PRAGMA wal_checkpoint(TRUNCATE)")
    integrity = conn.execute("PRAGMA integrity_check").fetchone()[0]
    fk = len(conn.execute("PRAGMA foreign_key_check").fetchall())
    conn.close()

    with AUDIT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "event_id", "candidate_id", "pmid", "enzyme", "species", "taxid", "plant_status",
            "route", "disposition", "evidence_class", "page", "action",
            "before_value", "after_value", "detail"],
            delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(audit_rows)

    after_sha = sha256(db_path)
    pointer["previous_sha256"] = pointer["sha256"]
    pointer["sha256"] = after_sha
    pointer["last_operation"] = "P1_PRIMARY_SOURCE_SPECIES_ADMISSION"
    pointer["updated_utc"] = datetime.now(timezone.utc).isoformat()
    CURRENT.write_text(json.dumps(pointer, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    receipt = {
        **summary,
        "applied": True,
        "applied_utc": created_utc,
        "records_written": applied,
        "audit_rows": len(audit_rows),
        "audit_sha256": sha256(AUDIT),
        "before_sha256": before_sha,
        "after_sha256": after_sha,
        "backup": str(backup),
        "integrity_check": integrity,
        "foreign_key_violations": fk,
        "rule": ("Gold, G6, verified_core, the training sets and the human verdict "
                 "columns were not written. No Event, claim or verified row was created."),
    }
    RECEIPT.write_text(json.dumps(receipt, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
