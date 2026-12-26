"""Lane-based dispatch for the P1 / P450RDB formal-layer routing.

Builds a per-record dispatch table that assigns every in-scope record to exactly one
processing lane, following the a-tao lane policy. This script is READ-ONLY against the
working SQLite: it emits TSV/XLSX planning artefacts and does not write the database,
does not touch Gold / G6 / the training set, and does not fill human_verdict.

Lanes
-----
L1  REMEDIATE_ORIGINAL_QUOTE      574  master quote not replayable -> recover a literal passage
L2  IDENTITY_ADMISSION_CHECK       33  no SQLite Event -> species / plant-CYP / scope check
L3  G6_DIRECT_CANDIDATE            42  P450RDB original direct candidates -> G6
L4  NON_POSITIVE_FREEZE            437  P1 misattributed + negative -> freeze as non-positive
L5  SECONDARY_RELINK              314  secondary -> find the cited primary paper
L6  PARTIAL_COMPLEMENT             449  partial -> complete the missing link
L7  EXTERNAL_CORROBORATION         137  P450RDB strict external match -> independent claim
L8  P450RDB_FUNCTIONAL_CONTEXT     159  P450RDB functional / background / unresolved
L9  P450RDB_CONFLICT_HOLD           13  P450RDB conflict or negative -> CONFLICT_HOLD
L10 VERIFIED_CORE_G6_READY        (computed) closed original evidence that may enter G6
"""

from __future__ import annotations

import csv
import hashlib
import json
import sqlite3
from collections import Counter
from pathlib import Path

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
REVIEW_DIR = ROOT / "work/P1_evidence_review_20261118"
REMAINING98_DIR = ROOT / "outputs/p1_remaining98_review_20261122"
OUT = ROOT / "outputs/p1_lane_dispatch_20261122"

REMEDIATION_TSV = REVIEW_DIR / "P1_NO_REPLAYABLE_EXCERPT_REMEDIATION_QUEUE.tsv"
IDENTITY_TSV = REMAINING98_DIR / "P1_REMAINING98_EVENT_IDENTITY_ADMISSION_QUEUE.tsv"

LANE_ID = {
    "L1": "L1_REMEDIATE_ORIGINAL_QUOTE",
    "L2": "L2_IDENTITY_ADMISSION_CHECK",
    "L3": "L3_G6_DIRECT_CANDIDATE",
    "L4": "L4_NON_POSITIVE_FREEZE",
    "L5": "L5_SECONDARY_RELINK",
    "L6": "L6_PARTIAL_COMPLEMENT",
    "L7": "L7_EXTERNAL_CORROBORATION",
    "L8": "L8_P450RDB_FUNCTIONAL_CONTEXT",
    "L9": "L9_P450RDB_CONFLICT_HOLD",
    "L10": "L10_VERIFIED_CORE_G6_READY",
}

# Execution order mandated by a-tao: 574 remediation first (it decides which
# records can close original evidence), 33 identity check in parallel, 42 G6
# next, non-positive freeze next, and only then Verified Core promotion.
EXEC_ORDER = {
    "L1": 1, "L2": 2, "L3": 3, "L4": 4, "L5": 5,
    "L6": 6, "L7": 7, "L8": 8, "L9": 9, "L10": 10,
}

# Lane -> (处理方式, 正式层结果, 可否称原文闭环, 可否进 Verified Core)
LANE_POLICY = {
    "L1": ("从本地 PDF/图注/表格/SI 提取连续原文；确实没有则记录精确缺口",
           "未补齐前不称原文闭环；有严格 P450RDB 匹配时可附加独立外部 Claim",
           "补齐并逐字回放后才可以", "不可以"),
    "L2": ("先确认来源物种、是否植物 CYP、酶身份和数据库范围",
           "VERIFIED 且范围合格者可新建证据受限 Event 后绑定原文 Claim；PARTIAL 只建受限/功能层；错配、阴性、二级引用不建正向 Event",
           "是（已有可回放摘录时）", "仅 VERIFIED 且范围合格、G6 全过后"),
    "L3": ("逐条完成 G6：核对原始 PDF、构建体、同实验关系、产物鉴定和对照",
           "全部通过后才考虑升级；未通过保持 PENDING_G6",
           "是", "仅 G6 全通过后"),
    "L4": ("记录具体错配：酶成员、底物、产物、物种或论文；如原文支持另一个正确反应，另建候选",
           "原错误记录转为纠错/历史溯源，不保留正向 Claim",
           "否（保留的是错配或阴性证据）", "禁止"),
    "L5": ("找被引用的原始论文；当前论文只保留二级引用背景",
           "保留 Secondary Claim，不建立正向直接催化结论",
           "否（当前论文不闭环）", "不可以"),
    "L6": ("补缺失环节：构建体、产物身份、同实验关联或反应方向",
           "可保留 Functional/Partial Claim；不作为直接催化 Event",
           "否", "不可以"),
    "L7": ("保留同 PMID、同酶、同方向底物—产物、同物种的严格匹配依据",
           "可作为正式 EXTERNAL_DB_CORROBORATION Claim，但永远不能替代 ORIGINAL_PDF 或进入 Verified Core",
           "否", "禁止"),
    "L8": ("分别保留功能支持、二级背景或具体缺口",
           "不作为直接催化准入", "否", "禁止"),
    "L9": ("保留原始证据和冲突原因，撤销其正向用途",
           "CONFLICT_HOLD，不删除历史、不升级", "否", "禁止"),
    "L10": ("核对 G6：酶成员、物种、构建体、同实验 E–S–P、产物身份、方向/对照",
            "通过 G6 才可进入 Verified Core；否则保留为原文直接候选",
            "是", "仅 G6 全通过后"),
}


def ro() -> sqlite3.Connection:
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    return conn


def sha_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def build() -> tuple[list[dict], dict]:
    conn = ro()
    rows: list[dict] = []
    seen: set[str] = set()
    claimed: set[str] = set()  # event_ids already assigned to L1 / L2

    # p1_source_review_import holds two overlapping import runs (3,083 rows for
    # 1,907 distinct events). Deduplicate by event_id, keeping the row with the
    # richer route_json (the later run carries the full source_excerpt fields).
    p1_rows: dict[str, sqlite3.Row] = {}
    for r in conn.execute(
        "SELECT event_id, pmid, scientific_verdict, quote_replay_status, external_support_status, "
        "route_json, route_sha256, human_verdict, imported_utc FROM p1_source_review_import"
    ):
        prev = p1_rows.get(r["event_id"])
        if prev is None:
            p1_rows[r["event_id"]] = r
            continue
        keep, drop = (r, prev) if len(r["route_json"] or "") > len(prev["route_json"] or "") else (prev, r)
        p1_rows[r["event_id"]] = keep
        if keep["human_verdict"] or drop["human_verdict"]:
            p1_rows[r["event_id"]] = keep

    def add(lane, record_id, pmid, enzyme, substrate, product, verdict, status, action, note=""):
        if record_id in seen:
            raise SystemExit(f"duplicate record id {record_id}")
        seen.add(record_id)
        handling, outcome, closure, core = LANE_POLICY[lane]
        rows.append({
            "执行顺序": EXEC_ORDER[lane],
            "lane": lane,
            "lane": lane,
            "lane_name": LANE_ID[lane],
            "record_id": record_id,
            "pmid": pmid,
            "enzyme": enzyme,
            "substrate": substrate,
            "product": product,
            "scientific_verdict": verdict,
            "current_status": status,
            "处理方式": handling,
            "正式层结果": outcome,
            "可否称原文闭环": closure,
            "可否进VerifiedCore": core,
            "next_action": action,
            "note": note,
        })

    rem = read_tsv(REMEDIATION_TSV)
    ident = read_tsv(IDENTITY_TSV)

    # ---- lane assignment is exclusive ------------------------------------
    # Precedence: a record belongs to exactly one lane.
    #   L1 (quote not replayable) wins over the verdict lanes, because whether the
    #   original evidence can be replayed decides if a closed original claim can
    #   exist at all. L2 is checked before L1/L10 because "no SQLite Event" is a
    #   structural fact that must not be lost by an evidence-lane label.
    #   L7 (external corroboration) and L3/L8/L9 (P450RDB) are separate source
    #   layers and may reference the same event_id by design; their record_id is
    #   the claim_id / source_row_id, not the event_id.
    def lane_of(event_id: str) -> str | None:
        if event_id in l2_ids:
            return "L2"
        if event_id in l1_ids:
            return "L1"
        return None

    l1_ids = {r["event_id"] for r in rem}
    l2_ids = {r["event_id"] for r in ident}
    l2_first = {r["event_id"] for r in ident}
    l1_first = {r["event_id"] for r in rem}

    # ---- L1: master-quote-not-replayed remediation queue --------------------
    # Only rows that are NOT in the identity queue stay in L1, so the 33
    # structurally distinct records are never buried in the quote-remediation lane.
    for r in rem:
        if r["event_id"] in l2_first:
            continue
        claimed.add(r["event_id"])
        add("L1", r["event_id"], r["pmid"], r["enzyme"], r["substrate"], r["product"],
            r["verdict"], r["external_support_status"], r["remediation_action"],
            f"formal_handling={r['formal_handling_after_remediation']}; locator={r['locator'][:180]}")

    # ---- L2: events with no SQLite Event ----------------------------------
    for r in ident:
        claimed.add(r["event_id"])
        add("L2", r["event_id"], r["pmid"], r["enzyme"], r["substrate"], r["product"],
            r["scientific_verdict"], r["admission_state"], r["next_action"], r["reason"])

    # ---- L4: P1 misattributed + negative, from the DB source review ---------
    # L1 and L2 records are excluded here so a record never sits in two lanes.
    for r in p1_rows.values():
        if r["scientific_verdict"] not in ("MISATTRIBUTED", "NEGATIVE"):
            continue
        if r["event_id"] in claimed:
            continue
        add("L4", r["event_id"], r["pmid"] or "", "", "", "",
            r["scientific_verdict"], r["quote_replay_status"], "FREEZE_AS_NON_POSITIVE",
            "external_support=" + (r["external_support_status"] or ""))

    # ---- L5 / L6: P1 secondary + partial -----------------------------------
    for lane, verdict in (("L5", "SECONDARY"), ("L6", "PARTIAL")):
        for r in p1_rows.values():
            if r["scientific_verdict"] != verdict or r["event_id"] in claimed:
                continue
            add(lane, r["event_id"], r["pmid"] or "", "", "", "",
                r["scientific_verdict"], r["quote_replay_status"],
                "RELINK_TO_CITED_PRIMARY" if lane == "L5" else "COMPLETE_MISSING_LINK",
                "external_support=" + (r["external_support_status"] or ""))

    # ---- L7: P450RDB strict external corroboration claims -------------------
    for r in conn.execute(
        "SELECT b.claim_id, b.event_id, c.pmid, c.reported_enzyme, c.reported_substrate, c.reported_product "
        "FROM p1_formal_claim_binding b JOIN evidence_claim c ON c.claim_id = b.claim_id "
        "WHERE b.claim_kind = 'EXTERNAL_P450RDB'"
    ):
        add("L7", r["claim_id"], r["pmid"] or "", r["reported_enzyme"] or "", r["reported_substrate"] or "",
            r["reported_product"] or "", "EXTERNAL_STRICT_MATCH", "EXTERNAL_DB_CORROBORATION",
            "KEEP_AS_INDEPENDENT_EXTERNAL_CLAIM", f"event_id={r['event_id']}")

    # ---- L3 / L8 / L9: P450RDB routing state -------------------------------
    # The authoritative P450RDB routing state lives in
    # p450rdb_route_reconciliation_history.after_json (last entry per
    # source_row_id). The three states map onto the lanes exactly:
    #   P450RDB_ORIGINAL_SOURCE_PENDING_G6            -> L3 (direct candidate)
    #   P450RDB_SOURCE_ASSOCIATION_NOT_DIRECTLY_VERIFIED -> L8 (functional/unresolved)
    #   P450RDB_ORIGINAL_CONFLICT_HOLD                 -> L9 (conflict / negative)
    p450_state: dict[str, dict] = {}
    for sid, aj in conn.execute(
        "SELECT source_row_id, after_json FROM p450rdb_route_reconciliation_history ORDER BY id"
    ):
        p450_state[sid] = json.loads(aj)

    ev_meta = {
        r[0]: {"verdict": r[1], "pdf_path": r[2], "pdf_page": r[3], "quote": r[4], "doc": r[5]}
        for r in conn.execute(
            "SELECT source_row_id, scientific_verdict, pdf_path, pdf_page, verbatim_quote, document_key "
            "FROM p450rdb_original_evidence"
        )
    }
    ev_event = {
        r[0]: r[1] for r in conn.execute(
            "SELECT source_row_id, event_id FROM p450rdb_route_reconciliation_history"
            " ORDER BY id"
        )
    }

    for sid, st in sorted(p450_state.items()):
        state = st.get("review_state", "")
        meta = ev_meta.get(sid, {})
        note = (
            f"event_id={ev_event.get(sid,'')}; dispute={st.get('dispute')}; "
            f"disposition={st.get('positive_disposition')}; grade={st.get('evidence_grade')}; "
            f"pdf={meta.get('pdf_path','')} p{meta.get('pdf_page','')}"
        )
        if state == "P450RDB_ORIGINAL_SOURCE_PENDING_G6":
            add("L3", sid, "", "", "", "", meta.get("verdict", "DIRECT_SUPPORTED"),
                "PENDING_G6", "RUN_G6", note)
        elif state == "P450RDB_ORIGINAL_CONFLICT_HOLD":
            add("L9", sid, "", "", "", "", meta.get("verdict", ""),
                "CONFLICT_HOLD", "CONFLICT_HOLD", note)
        elif state == "P450RDB_SOURCE_ASSOCIATION_NOT_DIRECTLY_VERIFIED":
            add("L8", sid, "", "", "", "", meta.get("verdict", ""),
                "SOURCE_ASSOCIATION_NOT_DIRECTLY_VERIFIED", "KEEP_NON_DIRECT", note)
        else:
            add("L8", sid, "", "", "", "", meta.get("verdict", ""), state or "UNCLASSIFIED",
                "KEEP_NON_DIRECT", note)

    # ---- L10: P1 VERIFIED with replayed original quote, eligible for G6 ------
    for r in p1_rows.values():
        if r["scientific_verdict"] != "VERIFIED" or r["quote_replay_status"] != "EXACT_TEXT_REPLAY":
            continue
        if r["event_id"] in claimed:
            continue
        add("L10", r["event_id"], r["pmid"] or "", "", "", "",
            "VERIFIED", r["quote_replay_status"], "RUN_G6",
            "external_support=" + (r["external_support_status"] or ""))

    conn.close()
    return rows, {}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows, _ = build()

    headers = ["执行顺序", "lane", "lane_name", "record_id", "pmid", "enzyme", "substrate", "product",
               "scientific_verdict", "current_status", "处理方式", "正式层结果",
               "可否称原文闭环", "可否进VerifiedCore", "next_action", "note"]
    order = list(LANE_ID.keys())
    rows.sort(key=lambda r: (order.index(r["lane"]), r["scientific_verdict"], str(r["pmid"]), r["record_id"]))
    for i, r in enumerate(rows, start=1):
        r["序号"] = i

    ordered_headers = ["序号"] + headers
    tsv_path = OUT / "P1_P450RDB_LANE_DISPATCH.tsv"
    with tsv_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ordered_headers, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({h: str(r.get(h, "")).replace("\t", " ").replace("\n", " ⏎ ") for h in ordered_headers})

    # ---- lane summary ------------------------------------------------------
    lane_counts = Counter(r["lane"] for r in rows)
    verdict_by_lane: dict[str, Counter] = {}
    for r in rows:
        verdict_by_lane.setdefault(r["lane"], Counter())[r["scientific_verdict"]] += 1

    summary = {
        "generated_utc": __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat(),
        "scope": "P1 + P450RDB formal-layer lane dispatch (read-only planning artefact)",
        "sqlite_path": str(DB),
        "sqlite_sha256": sha_file(DB),
        "sqlite_written": False,
        "gold_g6_training_written": False,
        "human_verdict_filled": 0,
        "total_dispatch_rows": len(rows),
        "lane_counts": {LANE_ID[k]: lane_counts.get(k, 0) for k in order},
        "verdict_by_lane": {
            LANE_ID[k]: dict(verdict_by_lane.get(k, {})) for k in order
        },
        "lane_policy": {
            LANE_ID[k]: {
                "处理方式": LANE_POLICY[k][0],
                "正式层结果": LANE_POLICY[k][1],
                "可否称原文闭环": LANE_POLICY[k][2],
                "可否进VerifiedCore": LANE_POLICY[k][3],
            } for k in order
        },
        "detail_tsv": str(tsv_path),
        "detail_tsv_sha256": sha_file(tsv_path),
    }
    (OUT / "P1_P450RDB_LANE_DISPATCH_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    build_xlsx(rows, ordered_headers, lane_counts, verdict_by_lane, order)

    print(json.dumps(summary, ensure_ascii=False, indent=2))


def build_xlsx(rows, headers, lane_counts, verdict_by_lane, order) -> None:
    import openpyxl
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter

    xlsx = OUT / "P1_P450RDB_LANE_DISPATCH.xlsx"
    header_fill = PatternFill("solid", fgColor="1F4E79")
    header_font = Font(color="FFFFFF", bold=True, size=11)
    thin = Side(style="thin", color="BFBFBF")
    border = Border(left=thin, right=thin, top=thin, bottom=thin)

    lane_fill = {
        "L1": "FFEB9C", "L2": "DDEBF7", "L3": "C6EFCE", "L4": "F8CBAD",
        "L5": "E4DFEC", "L6": "FFF2CC", "L7": "FCE4D6", "L8": "EDEDED",
        "L9": "FFC7CE", "L10": "A9D08E",
    }

    def style(ws, cols, widths, wrap_cols=()):
        for c, (head, w) in enumerate(zip(cols, widths), start=1):
            cell = ws.cell(row=1, column=c, value=head)
            cell.fill = header_fill
            cell.font = header_font
            cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            cell.border = border
            ws.column_dimensions[get_column_letter(c)].width = w
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = f"A1:{get_column_letter(len(cols))}{ws.max_row}"
        ws.row_dimensions[1].height = 30
        for row in ws.iter_rows(min_row=2, max_row=ws.max_row, max_col=len(cols)):
            for cell in row:
                cell.alignment = Alignment(
                    vertical="top",
                    wrap_text=cols[cell.column - 1] in wrap_cols,
                    horizontal="left",
                )
                cell.border = border

    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "分流总表"
    ws.append(headers)
    for r in rows:
        ws.append([r.get(h, "") if h in ("执行顺序",) else str(r.get(h, "")) for h in headers])
    widths = [8, 7, 30, 26, 10, 16, 26, 26, 18, 34, 52, 62, 22, 22, 28, 90]
    style(ws, headers, widths, wrap_cols={"处理方式", "正式层结果", "note", "current_status", "lane_name"})
    for r in range(2, ws.max_row + 1):
        lane = ws.cell(row=r, column=2).value
        fill = PatternFill("solid", fgColor=lane_fill.get(lane, "FFFFFF"))
        for col in (1, 2, 3):
            ws.cell(row=r, column=col).fill = fill
        for col in (1, 2, 5):
            ws.cell(row=r, column=col).alignment = Alignment(horizontal="center", vertical="top")

    # lane summary
    ws2 = wb.create_sheet("泳道汇总")
    ws2.append(["执行顺序", "泳道", "名称", "条数", "判定/状态构成", "可否称原文闭环", "可否进VerifiedCore"])
    for lane in order:
        name = LANE_ID[lane]
        p = LANE_POLICY[lane]
        comp = "；".join(f"{k} {v}" for k, v in sorted(verdict_by_lane.get(lane, {}).items()))
        ws2.append([EXEC_ORDER[lane], lane, name, lane_counts.get(lane, 0), comp, p[2], p[3]])
    ws2.append(["", "", "合计", len(rows), "", "", ""])
    style(ws2, ["执行顺序", "泳道", "名称", "条数", "判定/状态构成", "可否称原文闭环", "可否进VerifiedCore"],
          [8, 7, 30, 8, 46, 22, 22], wrap_cols={"判定/状态构成"})
    for r in range(2, ws2.max_row + 1):
        lane = ws2.cell(row=r, column=2).value
        if lane:
            ws2.cell(row=r, column=2).fill = PatternFill("solid", fgColor=lane_fill.get(lane, "FFFFFF"))
        for col in (1, 2, 4):
            ws2.cell(row=r, column=col).alignment = Alignment(horizontal="center", vertical="center")
    for c in range(1, 8):
        ws2.cell(row=ws2.max_row, column=c).font = Font(bold=True)

    # policy sheet
    ws3 = wb.create_sheet("泳道口径")
    ws3.append(["泳道", "处理方式", "正式层结果", "可否称原文闭环", "可否进VerifiedCore"])
    for lane in order:
        p = LANE_POLICY[lane]
        ws3.append([f"{lane} {LANE_ID[lane]}", p[0], p[1], p[2], p[3]])
    style(ws3, ["泳道", "处理方式", "正式层结果", "可否称原文闭环", "可否进VerifiedCore"],
          [34, 62, 72, 22, 22], wrap_cols={"处理方式", "正式层结果"})

    wb.save(xlsx)
    print("xlsx:", xlsx)


if __name__ == "__main__":
    main()
