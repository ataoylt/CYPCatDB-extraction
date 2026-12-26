"""Produce the final read-only report for the P1 1,873 route sync."""
from __future__ import annotations
import hashlib,json,sqlite3
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
CURRENT=ROOT/'data/curation/publication_v1/current.json'
OUT=ROOT/'outputs/p1_formal_sync_1873_20261122'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def one(c,q):return c.execute(q).fetchone()[0]
def main():
 p=json.loads(CURRENT.read_text());dbp=ROOT/p['database'];c=sqlite3.connect(dbp)
 verdict=dict(c.execute('select scientific_verdict,count(*) from v1_p1_event_evidence_coverage group by 1'))
 queue=dict(c.execute('select disposition,count(*) from v1_p1_candidate_evidence_queue group by 1'))
 d={
  'active_database':str(dbp),'active_sha256':sha(dbp),'current_json_sha256':p['sha256'],
  'events':one(c,'select count(*) from event'),'claims':one(c,'select count(*) from evidence_claim'),
  'structure_assertions':one(c,'select count(*) from p1_event_structure_assertion'),
  'bound_event_assertions':one(c,"select count(*) from p1_event_structure_assertion where assertion_scope='BOUND_EVENT'"),
  'candidate_assertions':one(c,"select count(*) from p1_event_structure_assertion where assertion_scope='CANDIDATE_NO_EVENT'"),
  'all_coverage_rows':one(c,'select count(*) from v1_p1_event_evidence_coverage'),
  'positive_qualified_rows':one(c,'select count(*) from v1_evidence_qualified_event'),
  'candidate_queue_rows':one(c,'select count(*) from v1_p1_candidate_evidence_queue'),
  'coverage_verdicts':verdict,'queue_dispositions':queue,
  'integrity_check':one(c,'pragma integrity_check'),'foreign_key_violations':len(c.execute('pragma foreign_key_check').fetchall()),
 }
 (OUT/'P1_1873_FORMAL_SYNC_FINAL_SUMMARY.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
 lines=[
 '# P1 1,873 条版本化结构与原文证据同步报告', '',
 '## 结果', '',
 '已将 P1 审核主清单中 **1,873** 条非 `ENZYME_ONLY` 路由同步到活动 v1.0 工作库，未重审、未重建平行库、未改写任何既有 Event 或 Enzyme 行。', '',
 '| 项目 | 数量 |', '|---|---:|',
 f"| P1 输入路由 | 1,873 |", f"| 排除的 enzyme-only 路由 | 34 |",
 f"| 版本化双端 SMILES 断言 | {d['structure_assertions']} |",
 f"| 已有 Event：原文 Claim + 结构断言已绑定 | {d['bound_event_assertions']} |",
 f"| 缺 Event：完整证据候选队列 | {d['candidate_assertions']} |",
 f"| `v1_p1_event_evidence_coverage` | {d['all_coverage_rows']} |",
 f"| `v1_evidence_qualified_event`（VERIFIED/PARTIAL） | {d['positive_qualified_rows']} |", '',
 '## 292 条缺 Event 的安全分流', '', '| 处置 | 数量 |', '|---|---:|',
 *[f'| {k} | {v} |' for k,v in sorted(queue.items())], '',
 '这些候选都保存了双端 SMILES、原文摘录、页码、PDF SHA256 与科学结论。它们没有因来源物种、证据等级或非正向结论未闭合而被虚构为正式正向 Event。', '',
 '## 已绑定 Event 的原文结论', '', '| P1 结论 | Event 数 |', '|---|---:|',
 *[f'| {k} | {v} |' for k,v in sorted(verdict.items())], '',
 '`v1_evidence_qualified_event` 仅显示 VERIFIED/PARTIAL，因此可作为证据受限正向视图；MISATTRIBUTED、NEGATIVE、SECONDARY、UNRESOLVED 仍在覆盖视图中供追溯，但不进入正向视图。', '',
 '## 保护与验收', '',
 f"- Event 总数保持 **{d['events']}**；本轮未新增 Event。",
 f"- Evidence Claim 总数为 **{d['claims']}**；本轮追加 1,581 条逐字原文 Claim。",
 '- v0.8、Gold、G6 与既有 Event/Enzyme 行未改写；结构使用独立的 `p1_event_structure_assertion` 版本层。',
 f"- `integrity_check={d['integrity_check']}`；外键违规 `{d['foreign_key_violations']}`。",
 f"- 活动库 SHA256：`{d['active_sha256']}`。", '',
 '## 可用视图', '',
 '- `v1_event_structures_current`：当前结构字段与 P1 版本化结构断言合并后的读视图。',
 '- `v1_p1_event_evidence_coverage`：1,581 条已有 Event 的双端 SMILES + 原文 Claim 覆盖台账。',
 '- `v1_evidence_qualified_event`：961 条 VERIFIED/PARTIAL 证据受限正向 Event。',
 '- `v1_p1_candidate_evidence_queue`：292 条无 Event 候选的完整证据与下一步处置。',
 ]
 (OUT/'P1_1873_FORMAL_SYNC_FINAL_REPORT.md').write_text('\n'.join(lines)+'\n')
 print(OUT/'P1_1873_FORMAL_SYNC_FINAL_REPORT.md')
if __name__=='__main__':main()
