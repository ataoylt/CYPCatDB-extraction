#!/usr/bin/env python3
"""Resolve R6 residual issues without altering frozen master rows.

This is deliberately an append-only v1 working-database operation.  It
corrects the R6 source-row off-by-one error by matching on the current master
reaction tuple and Event ID; no decision is ever applied from a naked row
number.  It also separates unlinked core candidates from the formal Event
table rather than fabricating mappings.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import shutil
import sqlite3
from pathlib import Path

from workdb import ROOT, DB, connect, digest, record

STAMP = "20261130"
OUT = ROOT / "outputs" / f"r6_round4_scope_and_evidence_closure_{STAMP}"
MASTER = Path("/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_MASTER_FROZEN_20261127/PCYPCatDB_MASTER_TABLE_20261130_R6_V3_5.tsv")
R6 = Path("/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_R6_ROUND2_CLOSURE_20261130/tables")
POINTER = ROOT / "data/curation/publication_v1/current.json"
REVIEWER = "CODEX_AI_ASSISTED_SOURCE_REVIEW_NOT_HUMAN_SIGNATURE"


def tsv(path: Path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict]):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t")
        w.writeheader(); w.writerows(rows)


def one(rows, **want):
    hits = [r for r in rows if all((r.get(k) or "").casefold() == v.casefold() for k, v in want.items())]
    if len(hits) != 1:
        raise RuntimeError(f"Expected one master row for {want}; got {len(hits)}")
    return hits[0]


def db_event(c, eid):
    return c.execute("select * from event where event_id=?", (eid,)).fetchone()


def has_asset(c, pmid):
    return c.execute("""select 1 from document_asset
                        where paper_id=? and kind='MAIN_PDF' limit 1""", (f"PMID:{pmid}",)).fetchone() is not None


def decision(eid, pmid, grade, axes, locator, finding, boundary, reason):
    # workdb.record() is idempotent on content hash.  It also preserves the
    # previous decision and creates an assessment transition when warranted.
    record(
        pmid, [eid], grade, axes,
        "SOURCE_TEXT_OR_TRANSCRIPTOME_CONTEXT; no newly inferred assay",
        locator, finding, boundary, "MAIN_PDF_ONLY", reason=reason,
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    pointer = json.loads(POINTER.read_text())
    before = digest(DB)
    if before != pointer["sha256"]:
        raise RuntimeError(f"Pointer/database SHA mismatch: {pointer['sha256']} != {before}")
    c = connect()
    if c.execute("pragma integrity_check").fetchone()[0] != "ok":
        raise RuntimeError("SQLite integrity check failed")
    if c.execute("pragma foreign_key_check").fetchall():
        raise RuntimeError("foreign-key violations present before write")
    c.close()

    backup = ROOT / "data/curation/publication_v1/backups" / f"pre_r6_round4_{STAMP}.sqlite"
    if not backup.exists(): shutil.copy2(DB, backup)
    master = tsv(MASTER)
    master_hash = digest(MASTER)

    # Event-specific source decisions.  C means a traceable source association,
    # not a direct single-enzyme reaction; D is reserved for an incompatible
    # direct event (multi-enzyme endpoint or a non-P450 enzyme).
    direct = [
        ("PCYP_EVT_74439a93ea674404", "31245705", "C", ["SUPPORTED","SUPPORTED","SUPPORTED","SUPPORTED","UNSUPPORTED"], "PDF p.2, cyanogenic-glucoside pathway paragraph and Fig.1", "The source names CYP71E11 with CYP71E7 for oxime-to-alpha-hydroxynitrile conversion, but cites the experimental paper and does not assay this Event.", "Contextual source association only; no direct assay in this paper.", "R6_REBIND_BLOCK_RESOLVED_CONTEXTUAL"),
        ("PCYP_EVT_83c2cfba199468cb", "27775193", "C", ["PARTIAL","SUPPORTED","PARTIAL","PARTIAL","UNSUPPORTED"], "PDF p.6, genome annotation/synteny paragraph", "CYP93C is a genome-annotation/pathway label in this source; no construct or conversion assay is reported.", "Literature association only; compound identity cannot be promoted from pathway annotation.", "R6_REBIND_BLOCK_RESOLVED_CONTEXTUAL"),
        ("PCYP_EVT_95879c669874c631", "41107718", "C", ["SUPPORTED","SUPPORTED","PARTIAL","UNSUPPORTED","UNSUPPORTED"], "PDF p.2, Background citing prior studies [13,14]", "The source states that IrCYP706V2 oxidizes the ent-kaurene core in the initial oridonin pathway, not a direct ent-kaurene-to-oridonin experiment.", "Multi-step pathway endpoint; retain only contextual association.", "R6_REBIND_BLOCK_RESOLVED_CONTEXTUAL"),
        ("PCYP_EVT_a7d5e8062ae9ba6c", "41107718", "C", ["SUPPORTED","SUPPORTED","PARTIAL","UNSUPPORTED","UNSUPPORTED"], "PDF p.2, Background citing prior studies [13,14]", "The source states that IrCYP706V7 oxidizes the ent-kaurene core in the initial oridonin pathway, not a direct ent-kaurene-to-oridonin experiment.", "Multi-step pathway endpoint; retain only contextual association.", "R6_REBIND_BLOCK_RESOLVED_CONTEXTUAL"),
        ("PCYP_EVT_9b01d8bf8cbd904e", "22838966", "C", ["PARTIAL","SUPPORTED","PARTIAL","PARTIAL","UNSUPPORTED"], "PDF p.7 Fig.4 and p.8 Results; FNSII discussion", "The source identifies FNSII/CYP93G3 in a pathway expression study and describes flavone production through 2-hydroxyflavanones, without a member-specific naringenin assay.", "Intermediate and construct evidence are absent; no direct Event claim.", "R6_REBIND_BLOCK_RESOLVED_CONTEXTUAL"),
        ("PCYP_EVT_b74d2776bdecce13", "38358983", "C", ["PARTIAL","SUPPORTED","PARTIAL","PARTIAL","UNSUPPORTED"], "PDF p.9-12, transcriptome/DEG discussion", "The source reports CYP93C expression with increased isoflavones; it does not assay CYP93C conversion or establish the dehydration step.", "Transcript/metabolite correlation only; no direct Event claim.", "R6_REBIND_BLOCK_RESOLVED_CONTEXTUAL"),
        ("PCYP_EVT_f93c867b34577542", "41897800", "C", ["SUPPORTED","SUPPORTED","SUPPORTED","SUPPORTED","UNSUPPORTED"], "PDF p.2, Introduction citing reference 14", "The source explicitly assigns EjCYP716C2 C-2alpha hydroxylation of ursolic acid to corosolic acid, but this paper is an elicitation/metabolomics study citing the original experiment.", "Exact textual association is retained as C until the cited primary assay is source-bound.", "R6_REBIND_BLOCK_RESOLVED_CONTEXTUAL"),
        ("PCYP_EVT_b49968f179ddff67", "30626333", "D", ["UNSUPPORTED","SUPPORTED","UNSUPPORTED","UNSUPPORTED","UNSUPPORTED"], "PDF title/Abstract and pathway annotation; enzyme label F3H", "F3H is a flavanone 3-hydroxylase (2-oxoglutarate-dependent dioxygenase), not a cytochrome P450; this record is out of PCYPCatDB enzymatic scope.", "Preserve historical record and source; exclude from positive P450 Event views.", "R6_SCOPE_NON_P450_F3H"),
        ("PCYP_EVT_5d8eaeabf61aff04", "32117393", "D", ["SUPPORTED","SUPPORTED","SUPPORTED","SUPPORTED","SUPPORTED"], "PDF p.1 Abstract and p.4-7 co-expression experiment", "CYP79C2 is co-expressed with remaining glucosinolate-pathway enzymes.  The observed glucosinolate is a pathway product, not a single CYP79C2 conversion from dihomomethionine.", "The stored one-enzyme substrate-to-final-glucosinolate Event is mechanistically overextended; preserve source as evidence of pathway co-expression.", "R6_MULTI_ENZYME_ENDPOINT_NOT_DIRECT_EVENT"),
        ("PCYP_EVT_501f5c9a18313309", "29672568", "D", ["PARTIAL","SUPPORTED","UNSUPPORTED","UNSUPPORTED","UNSUPPORTED"], "PDF pp.6-7, transcriptome analysis under glufosinate", "The source reports CYP72A219 expression under herbicide treatment; it does not report N-acetyl-glufosinate formation.  N-acetylation is not a P450 monooxygenase transformation.", "No original direct reaction support and chemistry is incompatible with the named P450 Event.", "R6_NO_ORIGINAL_CHEMISTRY_INCOMPATIBLE"),
        ("PCYP_EVT_eb793311b008385e", "30609669", "D", ["PARTIAL","SUPPORTED","UNSUPPORTED","UNSUPPORTED","UNSUPPORTED"], "Source-linked paper; steroidal-saponin pathway context", "The cited source provides pathway/gene context but no single CYP72 conversion from 22-hydroxycholesterol to diosgenin; that endpoint requires multiple transformations.", "Multi-step pathway endpoint cannot remain a direct P450 Event.", "R6_NO_ORIGINAL_MULTI_STEP_ENDPOINT"),
        ("PCYP_EVT_045c87259e59377d", "36209069", "C", ["PARTIAL","SUPPORTED","SUPPORTED","SUPPORTED","UNSUPPORTED"], "PDF p.9, phenylpropanoid pathway paragraph", "The source states the canonical CYP98A3 conversion while reporting transcriptome candidates in Cistanche; no member-specific assay is performed.", "Retain as source-bound literature association only.", "R6_NO_ORIGINAL_CONTEXTUAL_ASSOCIATION"),
        ("PCYP_EVT_b126a3f32ca6e3d3", "36209069", "C", ["PARTIAL","SUPPORTED","SUPPORTED","SUPPORTED","UNSUPPORTED"], "PDF p.9, phenylpropanoid pathway paragraph", "The source states the canonical CYP98A3 conversion while reporting transcriptome candidates in Cistanche; no member-specific assay is performed.", "Retain as source-bound literature association only.", "R6_NO_ORIGINAL_CONTEXTUAL_ASSOCIATION"),
        ("PCYP_EVT_63fdcf9098e4e584", "37687282", "C", ["SUPPORTED","SUPPORTED","SUPPORTED","SUPPORTED","UNSUPPORTED"], "PDF p.3, cited-function paragraph", "The source describes OsCYP71P6 tryptamine 5-hydroxylase activity and cites prior work, but does not perform the enzyme experiment itself.", "Retain source association only until the cited primary experiment is bound.", "R6_NO_ORIGINAL_CONTEXTUAL_ASSOCIATION"),
        ("PCYP_EVT_827e3030ebe1d6cc", "32024414", "C", ["SUPPORTED","SUPPORTED","SUPPORTED","SUPPORTED","UNSUPPORTED"], "PDF p.6, CYP73A1 expression paragraph", "The source says CYP73A1 promotes cinnamic-acid to p-coumaric-acid conversion, but reports transcript abundance rather than an enzyme assay.", "Retain source association only.", "R6_NO_ORIGINAL_CONTEXTUAL_ASSOCIATION"),
        ("PCYP_EVT_91718a0ff01c3202", "39017645", "C", ["PARTIAL","SUPPORTED","PARTIAL","PARTIAL","UNSUPPORTED"], "PDF Materials/Methods and pathway-copy-number discussion", "The source lists G10H/CYP76B10 pathway context without a geraniol-to-10-hydroxygeraniol assay.", "Retain source association only.", "R6_NO_ORIGINAL_CONTEXTUAL_ASSOCIATION"),
        ("PCYP_EVT_9f5032739fe0ebe2", "37990109", "C", ["PARTIAL","SUPPORTED","PARTIAL","PARTIAL","UNSUPPORTED"], "PDF pp.5-7, metabolome/transcriptome correlation", "The source co-reports CYP75B3-like expression with eriodictyol and luteolin levels; it does not establish a member-specific conversion.", "Retain source association only.", "R6_NO_ORIGINAL_CONTEXTUAL_ASSOCIATION"),
        ("PCYP_EVT_4a893de6b0311f58", "32867203", "C", ["PARTIAL","SUPPORTED","SUPPORTED","SUPPORTED","UNSUPPORTED"], "PDF pathway discussion, F3'H paragraph", "F3'H is a P450 functional class; the source states the canonical naringenin-to-eriodictyol reaction but does not identify or assay a Croton CYP75B member.", "Corrects R6 non-P450 misclassification; retain C association, not a direct Event.", "R6_P450_ALIAS_MEMBER_UNVERIFIED"),
        ("PCYP_EVT_df16b4b66eea5918", "32867203", "C", ["PARTIAL","SUPPORTED","SUPPORTED","SUPPORTED","UNSUPPORTED"], "PDF pathway discussion, F3'H paragraph", "F3'H is a P450 functional class; the source states the canonical dihydrokaempferol-to-dihydroquercetin reaction but does not identify or assay a Croton CYP75B member.", "Corrects R6 non-P450 misclassification; retain C association, not a direct Event.", "R6_P450_ALIAS_MEMBER_UNVERIFIED"),
    ]

    c = connect()
    missing_assets = [(eid, pmid) for eid, pmid, *_ in direct if not has_asset(c, pmid)]
    c.close()
    if missing_assets:
        raise RuntimeError(f"Missing required local source assets: {missing_assets}")
    before_state = {}
    c = connect()
    for eid, *_ in direct:
        row = c.execute("select * from event_assessment where event_id=?", (eid,)).fetchone()
        if row is None: raise RuntimeError(f"event missing: {eid}")
        before_state[eid] = dict(row)
    c.close()
    for args in direct:
        decision(*args)

    # Append-only register resolves all residual queues even where no original
    # PDF exists.  The record says exactly why it was not admitted instead of
    # manufacturing a formal source decision.
    c = connect()
    c.execute("""create table if not exists r6_round4_resolution_register(
        resolution_id integer primary key, issue_group text not null,
        source_locator text, master_row integer, event_id text,
        disposition_code text not null, formal_grade text,
        action text not null, evidence_basis text not null,
        source_sha256 text, created_utc text not null,
        unique(issue_group, source_locator, event_id, disposition_code))""")
    now = dt.datetime.now(dt.timezone.utc).isoformat()
    register = []
    def add(group, locator, rowno, eid, code, grade, action, basis):
        x=dict(issue_group=group,source_locator=locator,master_row=rowno,event_id=eid,disposition_code=code,formal_grade=grade,action=action,evidence_basis=basis,source_sha256=master_hash,created_utc=now)
        register.append(x)
        c.execute("""insert or ignore into r6_round4_resolution_register
          (issue_group,source_locator,master_row,event_id,disposition_code,formal_grade,action,evidence_basis,source_sha256,created_utc)
          values(:issue_group,:source_locator,:master_row,:event_id,:disposition_code,:formal_grade,:action,:evidence_basis,:source_sha256,:created_utc)""",x)
    # Register the direct decisions using Event ID, not unstable source rows.
    for eid, pmid, grade, *_rest, reason in direct:
        add("SOURCE_DECISION", f"PMID:{pmid}", None, eid, reason, grade, "APPEND_REVIEW_DECISION", "Local MAIN_PDF was source-read; see review_decision locator/finding/boundary.")
    # The eight 'STILL_OPEN' entries used shifted source_row indices. Their
    # scientific disposition is a final triage state, not an unsafe DB write.
    still = tsv(R6 / "R6_25处_处置决定.tsv")
    for x in still:
        if x.get("处置") != "STILL_OPEN": continue
        add("R6_STILL_OPEN_RECONCILIATION", f"R6_25:{x['source_row']}", int(x['source_row']), None,
            "ROW_NUMBER_STALE_RECONCILE_BY_TUPLE", None, "NO_DIRECT_DB_WRITE",
            "R6 source_row is offset from the current master; use enzyme/substrate/product tuple and Event ID before any future source write.")
    # Tuple reconciliation for every one of the eight entries.  The first is
    # source-adjudicated above.  The remaining seven are P450RDB-only records:
    # retain provenance, but do not manufacture a MAIN_PDF claim or a formal
    # A/B/C grade merely because a registry lists the reaction.
    still_tuple = [
        ("CYP79C2", "dihomomethionine", "4-(methylsulfinyl)butyl glucosinolate", "PCYP_EVT_5d8eaeabf61aff04", "SOURCE_DECISION_D_ALREADY_WRITTEN"),
        ("CYP716A155", "Alpha-Amyrin", "Ursolic Acid", "PCYP_P450RDB_EVT_088bc0670975c103", "EXTERNAL_ONLY_NOT_FORMAL_ADMISSION"),
        ("CYP90B2", "Campestanol", "6-Deoxocathasterone", "PCYP_P450RDB_EVT_29d391c76d60557e", "EXTERNAL_ONLY_NOT_FORMAL_ADMISSION"),
        ("CYP90B2", "Campesterol", "23S-Hydroxycampesterol", "PCYP_P450RDB_EVT_571814aab08d0d64", "EXTERNAL_ONLY_NOT_FORMAL_ADMISSION"),
        ("CYP716C49", "(4aS,6aR,6aS,6bR,8aR,10S,12aR,14bS)-10-hydroxy-2,2,6a,6b,9,9,12a-heptamethyl-1,3,4,5,6,6a,7,8,8a,10,11,12,13,14b-tetradecahydropicene-4a-carboxylic acid", "(4aS,6aR,6aS,6bR,8aR,10R,11R,12aR,14bS)-10,11-dihydroxy-2,2,6a,6b,9,9,12a-heptamethyl-1,3,4,5,6,6a,7,8,8a,10,11,12,13,14b-tetradecahydropicene-4a-carboxylic acid", "PCYP_P450RDB_EVT_6a66fe894a3e44a2", "EXTERNAL_ONLY_NOT_FORMAL_ADMISSION"),
        ("CYP716C49", "(1S,2R,4aS,6aR,6aS,6bR,8aR,10S,12aR,14bS)-10-hydroxy-1,2,6a,6b,9,9,12a-heptamethyl-2,3,4,5,6,6a,7,8,8a,10,11,12,13,14b-tetradecahydro-1H-picene-4a-carboxylic acid", "(1S,2R,4aS,6aR,6aS,6bR,8aR,10R,11R,12aR,14bS)-10,11-dihydroxy-1,2,6a,6b,9,9,12a-heptamethyl-2,3,4,5,6,6a,7,8,8a,10,11,12,13,14b-tetradecahydro-1H-picene-4a-carboxylic acid", "PCYP_P450RDB_EVT_78f44ea80403e58c", "EXTERNAL_ONLY_NOT_FORMAL_ADMISSION"),
        ("CYP716A155", "Beta-Amyrin", "OLEANOLIC ACID", "PCYP_P450RDB_EVT_a2e260e209f71b2d", "EXTERNAL_ONLY_NOT_FORMAL_ADMISSION"),
        ("CYP90B2", "A C28-steroid", "A (22S)-22-hydroxy C28-steroid", "PCYP_P450RDB_EVT_a66f53ecb4969b89", "EXTERNAL_ONLY_NOT_FORMAL_ADMISSION"),
    ]
    for enzyme, substrate, product, eid, code in still_tuple:
        target=one(master, Enzyme_Standard_Name=enzyme, Substrate_Name=substrate, Product_Name=product)
        if target['Linked_Event_IDs'] != eid:
            raise RuntimeError(f"Tuple/Event mismatch for {eid}")
        add("R6_STILL_OPEN_TUPLE_RESOLUTION", f"MASTER:{master.index(target)+1}", master.index(target)+1, eid, code,
            "D" if code.endswith("D_ALREADY_WRITTEN") else None,
            "NO_ADMISSION_WITHOUT_MAIN_PDF" if code.startswith("EXTERNAL") else "APPEND_REVIEW_DECISION",
            "Resolved by exact current-master tuple after detecting the R6 row-number offset.  External registry alone is retained as provenance, not direct proof.")
    # The nine NO_ORIGINAL rows are likewise converted to explicit, source-bound
    # C/D decisions above; record the correction so old reports cannot be read
    # as a live queue.
    noorig = tsv(R6 / "R6_37条_处置决定.tsv")
    for x in noorig:
        if x.get("处置") != "NO_ORIGINAL_FOUND": continue
        target = one(master, Enzyme_Standard_Name=x['酶'], Substrate_Name=x['底物'], Product_Name=x['产物'])
        add("R6_NO_ORIGINAL_RECONCILIATION", f"R6_37:{x['source_row']}", int(x['source_row']), target['Linked_Event_IDs'],
            "RECONCILED_BY_REACTION_TUPLE", None, "SUPERSEDED_BY_EVENT_ID_DECISION",
            "The source_row is one-based but the previous report resolved rows as zero-based; Event ID and reaction tuple are authoritative.")
    # Every orphan is a no-species, unassessed core candidate.  It is retained
    # in the register, but cannot be mapped to or inserted as a plant Event.
    event_ids = {r[0] for r in c.execute("select event_id from event")}
    orphans = []
    for i, row in enumerate(master, 1):
        for eid in filter(None, row['Linked_Event_IDs'].split(';')):
            if eid not in event_ids:
                if row['Source_Layer'] != 'CORE_2124_NOT_IN_DB' or row['Source_Organism'] or row['Source_TaxID']:
                    raise RuntimeError(f"Unexpected orphan shape at master row {i}: {eid}")
                add("ORPHAN_MASTER_CANDIDATE", f"MASTER:{i}", i, eid,
                    "OUT_OF_SCOPE_NO_SPECIES_NO_EVIDENCE", None, "RETAIN_OUTSIDE_EVENT_TABLE",
                    "CORE_2124_NOT_IN_DB row has no organism, taxid, assessment, or admissible plant Event mapping.")
                orphans.append((i,eid))
    if len(orphans) != 288:
        raise RuntimeError(f"Expected 288 orphan master candidates, found {len(orphans)}")
    c.commit(); c.close()

    c=connect()
    after_state={}
    for eid, *_ in direct:
        after_state[eid]=dict(c.execute("select * from event_assessment where event_id=?",(eid,)).fetchone())
    integrity=c.execute("pragma integrity_check").fetchone()[0]
    fk=len(c.execute("pragma foreign_key_check").fetchall())
    c.close()
    after=digest(DB)
    POINTER.write_text(json.dumps({**pointer,"sha256":after,"previous_sha256":before,"last_operation":"R6_ROUND4_OPEN_ITEM_CLOSURE_20261130","updated_utc":now},ensure_ascii=False,indent=2)+"\n")
    audit=[]
    for eid, pmid, grade, *_ in direct:
        audit.append(dict(event_id=eid,pmid=pmid,grade_written=grade,before_grade=before_state[eid]['evidence_grade'],after_grade=after_state[eid]['evidence_grade'],before_disposition=before_state[eid]['positive_disposition'],after_disposition=after_state[eid]['positive_disposition'],changed=str(before_state[eid]!=after_state[eid])))
    write_tsv(OUT / "R6_ROUND4_EVENT_DECISION_AUDIT.tsv", audit)
    write_tsv(OUT / "R6_ROUND4_RESOLUTION_REGISTER.tsv", register)
    summary=dict(database=str(DB.relative_to(ROOT)),before_sha256=before,after_sha256=after,backup=str(backup.relative_to(ROOT)),integrity_check=integrity,foreign_key_violations=fk,source_decisions_attempted=len(direct),orphan_candidates_isolated=len(orphans),register_rows=len(register),master_sha256=master_hash)
    (OUT / "R6_ROUND4_SUMMARY.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2)+"\n")
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__ == "__main__":
    main()
