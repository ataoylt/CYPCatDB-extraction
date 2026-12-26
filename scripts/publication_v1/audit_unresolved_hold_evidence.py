#!/usr/bin/env python3
"""Export a read-only evidence audit for all UNRESOLVED and HOLD Events."""
from __future__ import annotations
import csv,json,sqlite3
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/unresolved_hold_evidence_audit_20261201'
def main():
 OUT.mkdir(parents=True,exist_ok=True);ptr=json.loads((ROOT/'data/curation/publication_v1/current.json').read_text());db=sqlite3.connect(ROOT/ptr['database']);db.row_factory=sqlite3.Row
 rows=[]
 for r in db.execute("""SELECT a.positive_disposition,a.event_id,a.review_state,a.current_decision_ids,e.reported_enzyme,e.source_organism,e.substrate_name,e.product_name,
  GROUP_CONCAT(DISTINCT p.pmid) pmids,GROUP_CONCAT(DISTINCT c.claim_id) claims,
  SUM(CASE WHEN c.evidence_type='ORIGINAL_PDF_EXACT_QUOTE' THEN 1 ELSE 0 END) exact_pdf_claims,
  SUM(CASE WHEN c.evidence_type IN ('In vitro','In vivo') THEN 1 ELSE 0 END) legacy_primary_claims,
  SUM(CASE WHEN c.evidence_type LIKE 'EXTERNAL_DATABASE%' THEN 1 ELSE 0 END) external_claims,
  GROUP_CONCAT(DISTINCT c.v02_source_location) locations
 FROM event_assessment a JOIN event e ON e.event_id=a.event_id
 LEFT JOIN paper_event pe ON pe.event_id=e.event_id LEFT JOIN paper p ON p.paper_id=pe.paper_id
 LEFT JOIN evidence_claim c ON c.event_id=e.event_id
 WHERE a.positive_disposition IN ('UNRESOLVED','HOLD_FOR_HUMAN') GROUP BY a.event_id ORDER BY a.positive_disposition,a.event_id"""):
  d=dict(r);d['evidence_baseline']=('EXACT_PDF_PRESENT' if d['exact_pdf_claims'] else 'LEGACY_PRIMARY_PRESENT' if d['legacy_primary_claims'] else 'EXTERNAL_ONLY' if d['external_claims'] else 'NO_STORED_CLAIM');rows.append(d)
 with (OUT/'UNRESOLVED_HOLD_EVIDENCE_DETAIL.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
 queue=[r for r in rows if r['positive_disposition']=='UNRESOLVED' and r['evidence_baseline'] in ('LEGACY_PRIMARY_PRESENT','NO_STORED_CLAIM')]
 with (OUT/'UNRESOLVED_ORIGINAL_SOURCE_EXTRACTION_QUEUE.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=queue[0].keys(),delimiter='\t');w.writeheader();w.writerows(queue)
 c=Counter((r['positive_disposition'],r['evidence_baseline']) for r in rows)
 md=['# UNRESOLVED / HOLD 原文与外部证据复核基线','',f'- 活动库：`{ptr["database"]}`','- 本报告只读，不修改 Event、Claim、等级或人工裁定。','', '## 汇总','', '| 状态 | 证据基线 | Event 数 |','|---|---|---:|']
 for (group,state),n in sorted(c.items()):md.append(f'| {group} | {state} | {n} |')
 md += ['', '## 解释','', '- `EXACT_PDF_PRESENT`：已有逐字原文 PDF Claim；UNRES/HOLD 原因不是“完全没有原文”，而是成员、构建体、同实验关系、化学身份、物种或冲突未闭合。','- `LEGACY_PRIMARY_PRESENT`：已有旧版体外/体内来源 Claim，但尚未具备逐字 PDF 级定位。','- `EXTERNAL_ONLY`：只有外部数据库佐证，不能作为原文闭环。','- `NO_STORED_CLAIM`：后续原文提取的优先目标。','', '逐条证据、PMID、Claim、定位见 TSV。']
 (OUT/'UNRESOLVED_HOLD_EVIDENCE_AUDIT.md').write_text('\n'.join(md)+'\n',encoding='utf-8')
 print(json.dumps({'events':len(rows),'unresolved_original_source_queue':len(queue),'summary':{f'{a}|{b}':n for (a,b),n in c.items()}},ensure_ascii=False))
if __name__=='__main__':main()
