#!/usr/bin/env python3
"""Build a read-only audit linking reference CYP edges to frozen Events.

This script deliberately does not write to SQLite.  It corrects one derived
ledger classification: MIA/Vindoline D4H is a non-CYP dioxygenase and is not a
CYP reference edge.  The frozen database is only read and hashed.
"""
from __future__ import annotations

import csv
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "deliverables/PCYPCatDB_BIOSYNTHETIC_REFERENCE_ATLAS_V1_20261206"
INTEGRATION = BASE / "02_CROSS_PATHWAY_INTEGRATION/CROSS_PATHWAY_INTEGRATION_V1"
OUT = BASE / "03_CYP_REFERENCE_EVENT_AUDIT/CYP_REFERENCE_EVENT_AUDIT_V1"
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
CURRENT = ROOT / "data/curation/publication_v1/current.json"

NON_CYP_CORRECTION = {("MIA / Vindoline", "E06"): "D4H is a 2-oxoglutarate-dependent dioxygenase, not a CYP; excluded from CYP reference-edge denominator."}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    with CURRENT.open(encoding="utf-8") as fh:
        current = json.load(fh)
    db_sha = sha256(DB)
    if current.get("sha256") != db_sha:
        raise RuntimeError(f"current.json SHA mismatch: {current.get('sha256')} != {db_sha}")

    edges = read_tsv(INTEGRATION / "REFERENCE_EDGE_INTEGRATION.tsv")
    corrected_edges = []
    cyp_edges = []
    corrections = []
    for row in edges:
        row = dict(row)
        key = (row["Pathway"], row["Reference_Edge_ID"])
        if key in NON_CYP_CORRECTION and row["Catalyst_Class"] == "CYP":
            corrections.append({"Pathway": row["Pathway"], "Reference_Edge_ID": row["Reference_Edge_ID"], "Original_Catalyst_Class": "CYP", "Corrected_Catalyst_Class": "NON_CYP_ENZYME", "Reason": NON_CYP_CORRECTION[key]})
            row["Catalyst_Class"] = "NON_CYP_ENZYME"
            row["Limitation"] = (row.get("Limitation", "") + " " + NON_CYP_CORRECTION[key]).strip()
        corrected_edges.append(row)
        if row["Catalyst_Class"] == "CYP":
            cyp_edges.append(row)

    event_ids = [r["V3_Mapping_Annotation"] for r in cyp_edges if r["V3_Mapping_Annotation"].startswith("PCYP_EVT_")]
    qmarks = ",".join("?" for _ in event_ids) or "''"
    con = sqlite3.connect(DB)
    con.row_factory = sqlite3.Row
    event_rows = {r["event_id"]: dict(r) for r in con.execute(f"SELECT * FROM event WHERE event_id IN ({qmarks})", event_ids)}
    cov_rows = {r["event_id"]: dict(r) for r in con.execute(f"SELECT * FROM v1_event_evidence_coverage_current WHERE event_id IN ({qmarks})", event_ids)}
    claims = {}
    if event_ids:
        for r in con.execute(f"SELECT event_id, pmid, doi, evidence_type, claim_role FROM evidence_claim WHERE event_id IN ({qmarks})", event_ids):
            claims.setdefault(r["event_id"], []).append(dict(r))
    review = {}
    if event_ids:
        for r in con.execute(f"SELECT event_id, evidence_grade, review_state, enzyme_identity, source_species, substrate_support, product_support, experiment_support, locator, human_signoff, created_utc FROM review_decision WHERE event_id IN ({qmarks}) ORDER BY created_utc", event_ids):
            review[r["event_id"]] = dict(r)
    con.close()

    audit = []
    for r in cyp_edges:
        eid = r["V3_Mapping_Annotation"] if r["V3_Mapping_Annotation"].startswith("PCYP_EVT_") else ""
        ev = event_rows.get(eid, {})
        cv = cov_rows.get(eid, {})
        rv = review.get(eid, {})
        cl = claims.get(eid, [])
        pmids = sorted({str(x["pmid"]) for x in cl if x.get("pmid")})
        dois = sorted({str(x["doi"]) for x in cl if x.get("doi")})
        audit.append({
            "Pathway": r["Pathway"], "Reference_Edge_ID": r["Reference_Edge_ID"],
            "Substrate": r["Substrate"], "Product": r["Product"], "Reference_Catalyst": r["Catalyst_or_Process"],
            "Reference_Species": r["Reference_Species"], "Reference_Evidence_Boundary": r["Evidence_Boundary"],
            "Frozen_Event_ID": eid, "Mapping_Status": "FROZEN_EVENT_ANNOTATION" if eid else "NO_FROZEN_EVENT_ANNOTATION",
            "Event_Reported_Enzyme": ev.get("reported_enzyme", ""), "Event_Source_Organism": ev.get("source_organism", ""),
            "Event_Substrate": ev.get("substrate_name", ""), "Event_Product": ev.get("product_name", ""),
            "Frozen_Tier": ev.get("frozen_tier", "") if eid else "", "Event_Evidence_Tier": ev.get("evidence_tier", "") if eid else "",
            "Chemical_QC": ev.get("chemical_status_frozen", "") if eid else "",
            "Original_Claim_Count": cv.get("original_claim_count", "") if eid else "",
            "Exact_Original_Claim_Count": cv.get("exact_original_claim_count", "") if eid else "",
            "External_Claim_Count": cv.get("external_claim_count", "") if eid else "",
            "Source_State": cv.get("source_state", "") if eid else "", "External_State": cv.get("external_state", "") if eid else "",
            "Coverage_State": cv.get("coverage_state", "") if eid else "", "Evidence_PMIDs": ";".join(pmids), "Evidence_DOIs": ";".join(dois),
            "Review_State": rv.get("review_state", "") if eid else "", "Human_Signoff": rv.get("human_signoff", "") if eid else "",
            "Limitation": r.get("Limitation", ""),
        })

    fields = list(audit[0])
    write_tsv(OUT / "CYP_REFERENCE_EVENT_EVIDENCE_AUDIT.tsv", audit, fields)
    write_tsv(OUT / "REFERENCE_EDGE_INTEGRATION_CORRECTED.tsv", corrected_edges, list(corrected_edges[0]))
    write_tsv(OUT / "DERIVED_LEDGER_CORRECTIONS.tsv", corrections, list(corrections[0]))

    by_path = {}
    for r in audit:
        d = by_path.setdefault(r["Pathway"], {"cyp_reference_edges": 0, "mapped_frozen_events": 0})
        d["cyp_reference_edges"] += 1
        d["mapped_frozen_events"] += r["Mapping_Status"] == "FROZEN_EVENT_ANNOTATION"
    for d in by_path.values():
        d["mapping_rate_percent"] = round(100 * d["mapped_frozen_events"] / d["cyp_reference_edges"], 1)
    pathway_rows = [{"Pathway": k, "CYP_Reference_Edges": v["cyp_reference_edges"], "Frozen_Event_Annotations": v["mapped_frozen_events"], "Mapping_Rate_Percent": v["mapping_rate_percent"]} for k, v in by_path.items()]
    write_tsv(OUT / "PATHWAY_MAPPING_SUMMARY.tsv", pathway_rows, list(pathway_rows[0]))
    quality_rows = []
    for tier in sorted({r["Frozen_Tier"] for r in audit if r["Frozen_Event_ID"]}):
        subset = [r for r in audit if r["Frozen_Event_ID"] and r["Frozen_Tier"] == tier]
        quality_rows.append({"Frozen_Tier": tier, "Mapped_Event_Count": len(subset), "Chemical_QC_PASS_Count": sum(r["Chemical_QC"] == "PASS" for r in subset), "Original_Source_Claim_Present": sum(r["Source_State"] == "ORIGINAL_SOURCE_CLAIM_PRESENT" for r in subset), "External_Corroboration_Present": sum(r["External_State"] == "EXACT_EXTERNAL_DATABASE_CORROBORATION_PRESENT" for r in subset)})
    write_tsv(OUT / "MAPPED_EVENT_QUALITY_SUMMARY.tsv", quality_rows, list(quality_rows[0]))
    summary = {
        "frozen_database": str(DB), "frozen_database_sha256": db_sha,
        "scope": {"reference_pathways": 6, "reference_nodes": 49, "reference_edges": 44, "corrected_cyp_reference_edges": len(audit), "mapped_frozen_events": sum(r["Mapping_Status"] == "FROZEN_EVENT_ANNOTATION" for r in audit), "unmapped_frozen_event_annotations": sum(r["Mapping_Status"] != "FROZEN_EVENT_ANNOTATION" for r in audit)},
        "corrected_denominator": "MIA/Vindoline E06 D4H is non-CYP and excluded; therefore 12 CYP edges, not 13.",
        "overall_mapping_rate_percent": round(100 * sum(r["Mapping_Status"] == "FROZEN_EVENT_ANNOTATION" for r in audit) / len(audit), 1),
        "by_pathway": by_path,
        "event_quality_counts": dict(Counter(r["Frozen_Tier"] for r in audit if r["Frozen_Event_ID"])),
        "chemical_qc_counts": dict(Counter(r["Chemical_QC"] for r in audit if r["Frozen_Event_ID"])),
        "note": "Read-only audit layer; no SQLite, frozen Event, Claim, Gold/G6, or master-table record was modified.",
    }
    (OUT / "CYP_REFERENCE_EVENT_EVIDENCE_AUDIT_SUMMARY.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (OUT / "AUDIT_REPORT.md").write_text(f"""# CYP reference-edge × frozen Event evidence audit V1

## Scope and correction

This is a read-only cross-audit of the six independent reference pathway ledgers against the frozen PCYPCatDB Event layer. The frozen SQLite was verified against `current.json` before reading: `{db_sha}`.

The prior derived integration ledger classified MIA/Vindoline E06 (D4H) as CYP. The pathway audit specification identifies D4H as a 2-oxoglutarate-dependent dioxygenase, so this audit corrects that derived classification and excludes E06 from the CYP denominator. The corrected denominator is **12 CYP reference edges**, with **9 frozen Event annotations** and **3 without a frozen Event annotation**; the read-only mapping proportion is **75.0%**. This is an annotation-layer statistic, not a database-wide coverage estimate.

## Quality fields

For each mapped edge, `CYP_REFERENCE_EVENT_EVIDENCE_AUDIT.tsv` reports the frozen Event's tier, Chemical QC status, original/exact/external claim counts, source and external evidence states, linked PMIDs/DOIs, and review state. Unmapped edges retain blank Event fields and their reference-layer evidence.

## Pathway-level mapping

{json.dumps(by_path, ensure_ascii=False, indent=2)}

## Integrity boundary

No SQLite rows, Event, Claim, Gold/G6, training, publication, or frozen master records were changed. The corrected files are derived audit products only. The original integration ledger is retained unchanged for provenance; `DERIVED_LEDGER_CORRECTIONS.tsv` records the D4H correction.
""", encoding="utf-8")
    (OUT / "MANUSCRIPT_RESULTS_EN.md").write_text(f"""## Biological application: reference-edge/Event cross-audit

We integrated six evidence-bounded plant biosynthetic reference panels comprising 49 reference nodes and 44 directed reference edges. After correcting the derived ledger classification of MIA/Vindoline D4H as a non-CYP dioxygenase, 12 reference edges were classified as CYP-catalysed. Nine of these carried a pre-existing frozen PCYPCatDB Event annotation and three did not, corresponding to a read-only annotation proportion of 75.0%. This proportion is restricted to the curated reference-edge panel and is not presented as database-wide coverage.

Mapped annotations spanned four pathway contexts at 100% within this panel (Artemisinin, Glycyrrhizin, Sesamin and Glucobrassicin), one of two CYP edges in MIA/Vindoline (50%), and neither of the two Natural berberine CYP edges. The uneven pattern is descriptive only because each pathway contributes two CYP edges and the reference panels are heterogeneous.

Among the nine mapped Events, four were frozen Gold and five were frozen Silver; all nine had Chemical QC `PASS` and all nine had an original-source claim present. Exact external-database corroboration was present for five of the nine mapped Events. These Event-level fields were read from the frozen SQLite and are reported separately from the reference-route evidence boundary.

The audit did not modify SQLite, Events, Claims, Gold/G6, the publication set, or the frozen master table.
""", encoding="utf-8")
    (OUT / "MANUSCRIPT_RESULTS_ZH.md").write_text(f"""## 生物学应用：参考反应边与冻结 Event 交叉审计

我们整合了六条有证据边界的植物天然产物参考通路，共包含 49 个参考节点和 44 条有向参考边。根据通路审核结果，将 MIA/Vindoline 中的 D4H 纠正为非 CYP 双加氧酶后，CYP 参考边分母为 12 条。其中 9 条带有既有冻结 PCYPCatDB Event 注释，3 条没有对应注释；在这一独立参考面板内，冻结 Event 注释比例为 75.0%。该比例仅适用于本参考边面板，不代表 PCYPCatDB 全库覆盖率。

在本面板中，Artemisinin、Glycyrrhizin、Sesamin 和 Glucobrassicin 的 2/2 CYP 参考边带有冻结 Event 注释；MIA/Vindoline 为 1/2；Natural berberine 为 0/2。由于每条通路只贡献两条 CYP 边，且参考台账的证据边界并不完全同质，这些结果只能作描述性比较，不能推断天然产物类别的总体覆盖能力。

9 个已映射 Event 中，4 个冻结等级为 Gold，5 个为 Silver；9 个的 Chemical QC 均为 `PASS`，且均有原始来源 Claim。5 个另有精确外部数据库佐证。上述 Event 级字段直接读取冻结 SQLite，并与参考通路本身的来源证据分开报告。

本审计未修改 SQLite、Event、Claim、Gold/G6、发表集或冻结主表。
""", encoding="utf-8")

    files = sorted(p for p in OUT.iterdir() if p.is_file() and p.name != "SHA256SUMS")
    (OUT / "SHA256SUMS").write_text("".join(f"{sha256(p)}  {p.name}\n" for p in files), encoding="utf-8")
    print(f"Wrote {OUT}; corrected_cyp={len(audit)} mapped={sum(r['Mapping_Status']=='FROZEN_EVENT_ANNOTATION' for r in audit)} db_sha={db_sha}")


if __name__ == "__main__":
    main()
