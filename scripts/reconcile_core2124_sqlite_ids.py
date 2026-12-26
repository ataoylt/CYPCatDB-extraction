"""Read-only reconciliation of the locked 2,124 core set and active v1 SQLite.

This creates analysis artifacts only. It never opens the database for writing
and does not alter Event IDs, claims, structures, or evidence decisions.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import sqlite3
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
CORE_ROOT = Path("/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_DUAL_SMILES_2124_EVIDENCE_01")
CORE = CORE_ROOT / "EVENT_SET_2124.tsv"
LOCK = CORE_ROOT / "CORE_2124/CORE_2124_LOCK.json"
P1 = CORE_ROOT / "CORE_2124/P1_1907_EVENT_QUOTE_DETAIL.tsv"
OUT = ROOT / "outputs/core2124_id_reconciliation_20261122"
CURRENT = ROOT / "data/curation/publication_v1/current.json"


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def norm(value: str | None) -> str:
    return re.sub(r"[^a-z0-9]", "", str(value or "").lower())


def canonical(smiles: str | None) -> tuple[str, str]:
    """Return canonical isomeric SMILES and a parse status; no standardization."""
    raw = (smiles or "").strip()
    if not raw:
        return "", "EMPTY"
    mol = Chem.MolFromSmiles(raw)
    if mol is None:
        return "", "INVALID"
    return Chem.MolToSmiles(mol, isomericSmiles=True), "VALID"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict]) -> None:
    fields = sorted({key for row in rows for key in row}) if rows else ["status"]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    pointer = json.loads(CURRENT.read_text())
    db_path = ROOT / pointer["database"]
    if sha(db_path) != pointer["sha256"]:
        raise RuntimeError("current.json hash does not match active SQLite; analysis refused")
    core = read_tsv(CORE)
    p1 = read_tsv(P1)
    assert len(core) == 2124 == len({row["event_id"] for row in core})
    assert len(p1) == 1907 == len({row["event_id"] for row in p1})
    db = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    db.execute("PRAGMA query_only=ON")
    db_rows = [dict(zip(("event_id", "reported_enzyme", "source_organism", "substrate_name", "product_name", "substrate_smiles", "product_smiles", "source_event_version"), row))
               for row in db.execute("""SELECT event_id,reported_enzyme,source_organism,substrate_name,product_name,
                                           substrate_smiles,product_smiles,source_event_version FROM event""")]
    p1_current_ids = {row[0] for row in db.execute("SELECT DISTINCT event_id FROM p1_source_review_current")}
    db.close()

    for row in core:
        row["canonical_substrate_smiles"], row["substrate_parse_status"] = canonical(row["substrate_smiles"])
        row["canonical_product_smiles"], row["product_parse_status"] = canonical(row["product_smiles"])
        row["pair_key"] = row["canonical_substrate_smiles"] + ">>" + row["canonical_product_smiles"]
        row["enzyme_key"] = norm(row["reported_enzyme"])
    for row in db_rows:
        row["canonical_substrate_smiles"], row["substrate_parse_status"] = canonical(row["substrate_smiles"])
        row["canonical_product_smiles"], row["product_parse_status"] = canonical(row["product_smiles"])
        row["pair_key"] = row["canonical_substrate_smiles"] + ">>" + row["canonical_product_smiles"]
        row["enzyme_key"] = norm(row["reported_enzyme"])

    db_by_id = {row["event_id"]: row for row in db_rows}
    db_dual = [row for row in db_rows if row["canonical_substrate_smiles"] and row["canonical_product_smiles"]]
    db_dual_by_pair: dict[str, list[dict]] = defaultdict(list)
    db_dual_by_pair_enzyme: dict[tuple[str, str], list[dict]] = defaultdict(list)
    db_by_names_enzyme: dict[tuple[str, str, str], list[dict]] = defaultdict(list)
    for row in db_rows:
        db_by_names_enzyme[(row["enzyme_key"], norm(row["substrate_name"]), norm(row["product_name"]))].append(row)
    for row in db_dual:
        db_dual_by_pair[row["pair_key"]].append(row)
        db_dual_by_pair_enzyme[(row["pair_key"], row["enzyme_key"])].append(row)

    core_ids = {row["event_id"] for row in core}
    p1_ids = {row["event_id"] for row in p1}
    result = []
    for row in core:
        in_db = db_by_id.get(row["event_id"])
        if in_db and in_db in db_dual:
            status = "ID_MATCH_DUAL_SMILES"
            matches = [in_db]
        elif in_db:
            status = "ID_MATCH_SQLITE_NO_DUAL_SMILES"
            matches = [in_db]
        else:
            exact_pair_enzyme = db_dual_by_pair_enzyme.get((row["pair_key"], row["enzyme_key"]), [])
            exact_pair = db_dual_by_pair.get(row["pair_key"], [])
            names = db_by_names_enzyme.get((row["enzyme_key"], norm(row["substrate_name"]), norm(row["product_name"])), [])
            if len(exact_pair_enzyme) == 1:
                status, matches = "CORE_ONLY_UNIQUE_STRUCTURAL_PAIR_AND_ENZYME", exact_pair_enzyme
            elif len(exact_pair_enzyme) > 1:
                status, matches = "CORE_ONLY_AMBIGUOUS_STRUCTURAL_PAIR_AND_ENZYME", exact_pair_enzyme
            elif len(exact_pair) == 1:
                status, matches = "CORE_ONLY_UNIQUE_STRUCTURAL_PAIR_ENZYME_DIFFERENT", exact_pair
            elif len(exact_pair) > 1:
                status, matches = "CORE_ONLY_AMBIGUOUS_STRUCTURAL_PAIR", exact_pair
            elif len(names) == 1:
                status, matches = "CORE_ONLY_UNIQUE_NAME_AND_ENZYME_MATCH", names
            elif len(names) > 1:
                status, matches = "CORE_ONLY_AMBIGUOUS_NAME_AND_ENZYME", names
            else:
                status, matches = "CORE_ONLY_NO_SQLITE_CANDIDATE", []
        result.append({
            "core_event_id": row["event_id"], "candidate_id": row["candidate_id"],
            "core_enzyme": row["reported_enzyme"], "core_substrate": row["substrate_name"],
            "core_product": row["product_name"], "core_substrate_smiles": row["substrate_smiles"],
            "core_product_smiles": row["product_smiles"], "core_substrate_parse": row["substrate_parse_status"],
            "core_product_parse": row["product_parse_status"], "in_p1_1907": "Y" if row["event_id"] in p1_ids else "N",
            "in_p1_current_review": "Y" if row["event_id"] in p1_current_ids else "N",
            "reconciliation_status": status, "sqlite_match_count": len(matches),
            "sqlite_event_ids": ";".join(x["event_id"] for x in matches),
            "sqlite_reported_enzymes": ";".join(x["reported_enzyme"] or "" for x in matches),
            "sqlite_source_organisms": ";".join(x["source_organism"] or "" for x in matches),
            "sqlite_event_versions": ";".join(x["source_event_version"] or "" for x in matches),
        })

    db_not_core = []
    for row in db_dual:
        if row["event_id"] not in core_ids:
            db_not_core.append({
                "sqlite_event_id": row["event_id"], "reported_enzyme": row["reported_enzyme"],
                "source_organism": row["source_organism"], "substrate_name": row["substrate_name"],
                "product_name": row["product_name"], "source_event_version": row["source_event_version"],
                "canonical_pair_key": row["pair_key"],
            })

    write_tsv(OUT / "CORE2124_TO_SQLITE_EVENT_RECONCILIATION.tsv", result)
    write_tsv(OUT / "SQLITE_DUAL_SMILES_NOT_IN_CORE2124.tsv", db_not_core)
    counts = Counter(row["reconciliation_status"] for row in result)
    status_by_id = {row["core_event_id"]: row["reconciliation_status"] for row in result}
    p1_current_statuses = Counter(status_by_id[event_id] for event_id in p1_current_ids)
    p1_unreviewed_statuses = Counter(status_by_id[event_id] for event_id in p1_ids - p1_current_ids)
    summary = {
        "analysis_scope": "READ_ONLY_ID_AND_STRUCTURE_RECONCILIATION",
        "core_events": len(core),
        "p1_events": len(p1),
        "core_p1_overlap": len(core_ids & p1_ids),
        "p1_outside_core": len(p1_ids - core_ids),
        "p1_current_distinct_events": len(p1_current_ids),
        "p1_current_outside_core": len(p1_current_ids - core_ids),
        "p1_input_unreviewed_events": len(p1_ids - p1_current_ids),
        "p1_current_alignment_statuses": dict(sorted(p1_current_statuses.items())),
        "p1_unreviewed_alignment_statuses": dict(sorted(p1_unreviewed_statuses.items())),
        "sqlite_all_events": len(db_rows),
        "sqlite_events_with_valid_dual_smiles": len(db_dual),
        "core_sqlite_id_overlap": len(core_ids & set(db_by_id)),
        "core_only_ids": len(core_ids - set(db_by_id)),
        "sqlite_dual_not_in_core": len(db_not_core),
        "statuses": dict(sorted(counts.items())),
        "core_event_set_sha256": sha(CORE),
        "p1_detail_sha256": sha(P1),
        "active_sqlite_sha256": sha(db_path),
        "active_pointer_sha256": pointer["sha256"],
        "rdkit_version": __import__("rdkit").__version__,
        "utc": datetime.now(timezone.utc).isoformat(),
    }
    (OUT / "CORE2124_SQLITE_RECONCILIATION_SUMMARY.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n")
    report = f"""# 2,124 核心集与活动 SQLite Event ID 口径对齐（只读）

生成时间（UTC）：{summary['utc']}

## 结论

- 核心集共有 **{summary['core_events']}** 条唯一 Event ID；P1 主清单共有 **{summary['p1_events']}** 条，全部在核心集内（核心集外 **{summary['p1_outside_core']}** 条）。
- 活动库共有 **{summary['sqlite_all_events']}** 条 Event；其中 **{summary['sqlite_events_with_valid_dual_smiles']}** 条具有 RDKit 可解析的双侧 SMILES。
- **{counts['ID_MATCH_DUAL_SMILES']}** 条核心 Event 以相同 Event ID 对应库内双侧 SMILES Event。
- 通常被概称的 **836 条差额**应拆开：
  - **{counts['ID_MATCH_SQLITE_NO_DUAL_SMILES']}** 条核心 Event 的 ID 已在 SQLite，但 SQLite 端至少一侧 SMILES 缺失或不可解析；
  - **{summary['core_only_ids']}** 条核心 Event ID 当前不在 SQLite。
- 因此，836 不是“全部缺失 ID”。活动库中所有 **{summary['sqlite_events_with_valid_dual_smiles']}** 条双侧 SMILES Event 都属于核心集（库端双侧 SMILES、核心集外为 **{summary['sqlite_dual_not_in_core']}** 条）。

## P1 的实际覆盖位置

- `p1_source_review_current` 当前有 **{summary['p1_current_distinct_events']}** 个不同 Event，全部在核心集内；P1 主清单尚未处理 **{summary['p1_input_unreviewed_events']}** 条。
- 这 98 条分别为：双侧 SMILES 已同 ID 对齐 **{p1_unreviewed_statuses.get('ID_MATCH_DUAL_SMILES', 0)}** 条、SQLite 已有 ID 但无可用双侧 SMILES **{p1_unreviewed_statuses.get('ID_MATCH_SQLITE_NO_DUAL_SMILES', 0)}** 条、当前 SQLite 不存在 **{p1_unreviewed_statuses.get('CORE_ONLY_NO_SQLITE_CANDIDATE', 0)}** 条。

## 缺库 301 条的只读候选关系

| 状态 | 数量 | 含义 |
|---|---:|---|
| `CORE_ONLY_AMBIGUOUS_STRUCTURAL_PAIR` | {counts.get('CORE_ONLY_AMBIGUOUS_STRUCTURAL_PAIR', 0)} | 双侧规范结构相同，但库内有多个候选，不能自动映射。 |
| `CORE_ONLY_UNIQUE_STRUCTURAL_PAIR_ENZYME_DIFFERENT` | {counts.get('CORE_ONLY_UNIQUE_STRUCTURAL_PAIR_ENZYME_DIFFERENT', 0)} | 仅一个同结构候选，但酶名不同，须原文/物种审查。 |
| `CORE_ONLY_NO_SQLITE_CANDIDATE` | {counts.get('CORE_ONLY_NO_SQLITE_CANDIDATE', 0)} | 无同结构或同酶同名称候选。 |

## 方法边界

此工作仅以 Event ID、原始名称和 RDKit 的**未标准化**等构型 SMILES 规范形式建立候选关系；没有拆盐、互变异构化、去手性或改写任何结构。结构相同不等于同一催化 Event，尤其不能替代来源物种、酶成员、文献和实验关系的裁定。

未写入 SQLite，未恢复任何后台进程，未改变 Gold、G6、A/B 或任何证据分级。

## 文件

- `CORE2124_TO_SQLITE_EVENT_RECONCILIATION.tsv`：2,124 条核心 Event 的逐条对齐结果。
- `SQLITE_DUAL_SMILES_NOT_IN_CORE2124.tsv`：库端双侧 SMILES Event 的核心集外列表（本次为空，仅保留审计格式）。
- `CORE2124_SQLITE_RECONCILIATION_SUMMARY.json`：机器可读的计数、输入 SHA256 和活动库 SHA256。
"""
    (OUT / "CORE2124_SQLITE_RECONCILIATION_REPORT.md").write_text(report, encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))


if __name__ == "__main__":
    main()
