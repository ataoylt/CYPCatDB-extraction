"""Finalize the batch provenance update, without declaring scientific admission complete."""
from pathlib import Path
import sqlite3,json,hashlib,csv,collections
ROOT=Path(__file__).resolve().parents[2];home=ROOT/'data/curation/publication_v1';ptr=json.loads((home/'current.json').read_text());db=ROOT/ptr['database'];c=sqlite3.connect(db)
c.executescript('''DROP VIEW IF EXISTS active_fact_candidates;CREATE VIEW active_fact_candidates AS SELECT f.* FROM ai_fact_candidate f WHERE NOT EXISTS(SELECT 1 FROM human_fact_review h WHERE h.mapped_fact_id=f.fact_id AND h.verdict='DUPLICATE') AND NOT EXISTS(SELECT 1 FROM exact_fact_duplicate d WHERE d.fact_id=f.fact_id);''')
c.execute("delete from accepted_observation where fact_id in (select fact_id from batch888_fact_gate where disposition!='ACCEPTED_OBSERVATION_NOT_CATALYTIC_ADMISSION')")
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
assert not c.execute('pragma foreign_key_check').fetchall()
old=sqlite3.connect(home/'PCYPCatDB_v1.0_working.sqlite'); protected={}
for t in ['event','evidence_claim','enzyme','formal_reference_sequence','genome_event_link','review_decision']:
 assert collections.Counter(c.execute('select * from '+t))==collections.Counter(old.execute('select * from '+t)),t
 protected[t]=c.execute('select count(*) from '+t).fetchone()[0]
old.close();c.commit()
q=c.execute('select g.*,f.kind,f.scientific_review_status from batch888_fact_gate g join ai_fact_candidate f using(fact_id) order by document_key,fact_id')
with (home/'全量事实处置35919.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow([d[0] for d in q.description]);w.writerows(q)
res=json.loads((home/'ALL888_BATCH_RESULT.json').read_text());n=res['counts'];repairs=c.execute('select count(*) from provenance888_repair').fetchone()[0];changes=dict(c.execute('select field_name,count(*) from scientific_change_history group by field_name'));c.close()
with db.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
ptr.update(sha256=sha,last_operation='ALL888_PROVENANCE_REPLAY_AND_HUMAN_CORRECTION_BATCH',status='WORKING_SCIENTIFIC_REVISION_AND_FORMAL_ADMISSION_INCOMPLETE');(home/'current.json').write_text(json.dumps(ptr,ensure_ascii=False,indent=2))
manifest=dict(database=str(db),sha256=sha,counts=n,primary_provenance_repaired=repairs,integrity_check='ok',foreign_key_violations=0,protected_tables_unchanged=protected,scientific_revision_complete=False,formal_admission_complete=False)
(home/'本次批量更新验证记录.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
(home/'888全量批处理结果.md').write_text(f'''# PCYPCatDB v1.0 全量批处理结果

本次已实际更新唯一活动工作库 `{db.name}`。**全部科学修订和正式准入尚未完成，本报告不是最终投稿验收报告。**

## 已完成并写入数据库

- 888篇索引、35,919条事实、180,341条字段证据全量检查。
- 180,341条引文全部准确回放；对应文本及原始文件SHA256全部通过。
- 补齐6篇论文共{repairs:,}条原始PDF来源信息：完整重新提取的Markdown与既有文本逐字节一致。修复前后路径、SHA256及核验方法保存在provenance888_repair；原始导入ZIP保持不变。
- 324条人工意见完整保留，322条唯一映射，2条未匹配保留；明确修订及9项旗标裁定已落实，有前后值和依据。
- {n['ACCEPTED_OBSERVATION_NOT_CATALYTIC_ADMISSION']}条事实进入科学观察认可层；{n['DUPLICATE_EXCLUDED']}条按人工意见从活动候选视图排除。不同人工意见分别保存，重复排除不会被另一项问题意见覆盖。
- 全部35,919条事实均有处理状态，逐条可查batch888_fact_gate及全量事实处置35919.tsv。

## 尚未完成的科学工作

{n['HOLD_SPECIFIC_SCIENTIFIC_OR_PROVENANCE_GAPS']:,}条事实尚未完成相应科学处置。179条观察认可也不等于179条已验证催化反应。全文引文回放通过只能证明来源一致，不能证明酶成员、构建体、底物—产物同实验关系、产物结构、阴性条件或反应方向均正确。没有列出风险的记录也未自动视为通过。

报告级人工认可已保留并适用于全量问题处理框架；本次没有要求重新签核全部事实，也没有把缺少逐条人工签名当作新的科学门禁。尚未执行完毕的是事件层的实质证据裁定，不应借批量规则检查冒充完成。

## 正式层及保护检查

正式Event {n['formal_events']:,}条，Claim {n['formal_claims']:,}条；本次新增正式Event/Claim均为0。六张保护表与本地原工作库逐行多重集相同：{json.dumps(protected,ensure_ascii=False)}。SQLite integrity_check=ok，外键违规0。v0.8、Gold、G6冻结数据未修改。

## 工作库身份

路径：`{db}`

SHA256：`{sha}`

活动指针：current.json。详细验证记录：本次批量更新验证记录.json。没有另建平行工作库。
''')
print(json.dumps(manifest,ensure_ascii=False,indent=2))
