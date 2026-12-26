"""Maintain query views, issue provenance and one live progress file; no duplicate release bundle."""
from workdb import ROOT,HOME,connect,status
from pathlib import Path
import json,datetime,collections
c=connect();c.executescript((ROOT/'scripts/publication_v1/schema_views.sql').read_text());now=datetime.datetime.now(datetime.timezone.utc).isoformat()
for filename,kind in [('si_index.json','SUPPLEMENT_LINK_DISCOVERY'),('supplements/retrieval_log.json','SUPPLEMENT_DOWNLOAD'),('supplements/archive_retrieval_log.json','SUPPLEMENT_ARCHIVE')]:
 p=ROOT/'work/publication_v1_review'/filename
 if p.exists():
  rs=json.loads(p.read_text())
  for r in rs:
   url=r.get('url',r.get('xml_url',''));pid='PMID:'+str(r['pmid']);state=r.get('status','UNKNOWN')
   if not c.execute('select 1 from retrieval_attempt where paper_id=? and url=? and status=?',(pid,url,state)).fetchone():c.execute('insert into retrieval_attempt(paper_id,url,status,kind,log_path,created_utc) values(?,?,?,?,?,?)',(pid,url,state,kind,str(p.relative_to(ROOT)),now))
for r in c.execute("select * from review_decision d where dispute='Y' and decision_id=(select max(z.decision_id) from review_decision z where z.event_id=d.event_id and z.paper_id=d.paper_id)").fetchall():
 c.execute('insert or ignore into curation_issue(event_id,paper_id,issue_type,finding,required_resolution,status) values(?,?,?,?,?,?)',(r['event_id'],r['paper_id'],r['reason_code'],r['finding'],r['boundary'],'HUMAN_OR_ADDITIONAL_SOURCE_REQUIRED'))
# An exact shared frozen reference is not enough to merge experimentally distinct members.
for r in c.execute("select event_id,reported_enzyme from event where reported_enzyme like 'CYP72A68-%' or reported_enzyme='CYP72A68V2'").fetchall():
 c.execute('insert or ignore into curation_issue(event_id,paper_id,issue_type,finding,required_resolution,status) values(?,?,?,?,?,?)',(r['event_id'],'PMID:26079384','FROZEN_REFERENCE_MEMBER_RECONCILIATION','The original study distinguishes -430, -470 and A68v2, while the frozen reference data may reuse one sequence.','Check paper-specific accession and actual member sequence; do not merge by the reused reference.','REFERENCE_ASSOCIATION_PENDING'))
c.commit();assert c.execute('pragma integrity_check').fetchone()[0]=='ok';assert not c.execute('pragma foreign_key_check').fetchall();c.close();S=status();c=connect()
S.update(source_papers_with_decisions=c.execute('select count(distinct paper_id) from review_decision').fetchone()[0],current_A_by_legacy_tier=dict(c.execute("select e.frozen_tier,count(*) from event e join event_assessment a using(event_id) where evidence_grade='A' group by 1").fetchall()),pending_public_events=c.execute("select count(*) from event_assessment a join event e using(event_id) where review_state in ('PENDING','PRIOR_REVIEW_REQUIRES_REASSESSMENT')").fetchone()[0],unresolved_after_source_pass=c.execute("select count(*) from event_assessment a join event e using(event_id) where review_state in ('SOURCE_REVIEWED_UNRESOLVED','HUMAN_ADJUDICATION_REQUIRED')").fetchone()[0],full_review_or_submission_complete=False,updated_utc=now)
(HOME/'progress.json').write_text(json.dumps(S,ensure_ascii=False,indent=2));c.close()
old=S['current_A_by_legacy_tier'];readme=f'''# PCYPCatDB v1.0 唯一发布工作库

数据库：`PCYPCatDB_v1.0_working.sqlite`；入口：`current.json`。当前为工作版本，尚未完成全库原文审核或最终投稿发布。后续判断持续写回本库，不再制作平行统计工作包。

## 固定范围与规则

- 公开候选2472条：旧Gold422、Silver1754、Review296。旧等级仅作历史字段。
- 另保留3条既往排除事件，`all_event`共2475个稳定ID；原v0.9输入未修改。
- 原始索引862个PMID和4个仅DOI标识，共866。通过综述追溯出的原始论文另外登记，不把它们混入原始866的统计。
- A=原文直接催化支持；B=体内/通路功能支持；C=仅文献、预测或相关性；D=所列归属或实验结果存在实质错误。未读或未决为NULL，不以C代替待审。
- A要求酶、天然来源物种、底物、产物、催化实验五项均有明确支持。产物仅推测、自由中间体未隔离、成员/物种不清的记录不能自动升A。
- 结构和完整表达构建体没有独立证据时保持未核验；`verified_core`不把原库SMILES直接暴露为已验证结构。
- 争议进入`curation_issue`，等待补充原文或团队签核。所有当前新判断明确标为AI辅助，不冒称人工签名。原184条CORE限定范围判断保存在`prior_review`，没有自动当作v1.0通过。

## 当前实际写入

已对{S['reviewed_current_events']}条不同公开候选形成{S['source_decisions']}条“Event—来源”判断，涉及{S['source_papers_with_decisions']}篇来源文献。工作库A/B/C/D分别为{S['grade_counts'].get('A',0)}/{S['grade_counts'].get('B',0)}/{S['grade_counts'].get('C',0)}/{S['grade_counts'].get('D',0)}；来源审阅后仍未决或需澄清{S['unresolved_after_source_pass']}条。争议暂停条目的级别保持NULL，正式视图同时检查处置状态。

`verified_core`当前{S['verified_plant_core']}条命名反应，其中{old.get('Silver',0)}条来自旧Silver、{old.get('Gold',0)}条来自旧Gold。这不是最终核心库规模，尚有{S['pending_public_events']}条公开候选没有充分完成本轮来源审阅。已找到全部862个原始PMID的可打开PDF；文档是否对应正确论文必须随阅读核对。SI未取得/未读的状态另行保存，没有把下载失败当作无实验支持。

## 查询入口

- `event_current`：2475个ID、旧等级、当前证据级别和处置。
- `verified_core` / `functional_support` / `literature_association`：分层视图。
- `excluded_history`：原有3条排除历史及新D级处置，保持原记录溯源。
- `review_decision`：原文定位、实验系统、5项证据、适用边界、正文PDF哈希；追加式历史，修改需新建替代判断。
- `paper` / `paper_event` / `paper_discovery` / `document_asset`：正文、SI与综述到原始论文的追溯；`paper_queue`按该论文关联Event是否已裁定计算任务量。
- `source_taxonomy`：原标签与固定映射/事件级来源恢复；不把表达宿主当作天然物种。
- `formal_reference_sequence` / `genome_event_link`：沿用432个正式参考及28个限定范围链接；它们不自动证明每条Event的实际实验构建体或定位。

例如：

```sql
SELECT event_id,reported_enzyme,substrate_name,product_name,legacy_tier FROM verified_core WHERE legacy_tier='Silver';
SELECT paper_id,title,pending_events FROM paper_queue WHERE pending_events>0 ORDER BY pending_events DESC;
SELECT * FROM curation_issue WHERE status='HUMAN_OR_ADDITIONAL_SOURCE_REQUIRED';
```

维护命令（仓库根目录）：`python3 scripts/publication_v1/workdb.py status`。来源判断脚本、视图与一致性验证位于`/scripts/publication_v1/`。本地正文、页图和SI材料在`work/publication_v1_review/`，不作为新的发布工作包分发。
'''
(HOME/'README.md').write_text(readme);print('Maintained the same work database and live README; no ZIP created.')
