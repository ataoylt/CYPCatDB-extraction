#!/usr/bin/env python3
import csv,json,sqlite3
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'outputs/unresolved_hold_evidence_audit_20261201'
def main():
 OUT.mkdir(parents=True,exist_ok=True);p=json.loads((ROOT/'data/curation/publication_v1/current.json').read_text());c=sqlite3.connect(ROOT/p['database']);c.row_factory=sqlite3.Row
 rows=[dict(r) for r in c.execute("""SELECT a.event_id,e.reported_enzyme,e.source_organism,e.substrate_name,e.product_name,a.current_decision_ids,
 d.reason_code,d.finding,d.boundary,d.locator,d.construct_status,d.graph_status,
 SUM(CASE WHEN ec.evidence_type='ORIGINAL_PDF_EXACT_QUOTE' THEN 1 ELSE 0 END) exact_pdf_claims,
 SUM(CASE WHEN ec.evidence_type LIKE 'EXTERNAL_DATABASE%' THEN 1 ELSE 0 END) external_claims
 FROM event_assessment a JOIN event e ON e.event_id=a.event_id LEFT JOIN review_decision d ON ','||a.current_decision_ids||',' LIKE '%,'||d.decision_id||',%'
 LEFT JOIN evidence_claim ec ON ec.event_id=a.event_id WHERE a.positive_disposition='HOLD_FOR_HUMAN' GROUP BY a.event_id,d.decision_id ORDER BY d.reason_code,a.event_id""")]
 with (OUT/'HOLD38_SCIENTIFIC_REVIEW_DETAIL.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
 cc=Counter(r['reason_code'] or 'UNSPECIFIED' for r in rows)
 lines=['# HOLD 38 条科学审核报告','',f'- 活动库：`{p["database"]}`','- 本报告解释为何这些记录保持 HOLD；不改变任何 Event、Claim 或人工裁定。','', '## 原因分布','', '| 审核原因 | Event 数 |','|---|---:|']+[f'| {k} | {v} |' for k,v in sorted(cc.items())]+['','## 裁定原则','','- 已有原文或外部佐证不等于可自动升级。','- 来源物种错配、构建体未核实、耦合实验、推定中间体/结构、图表和正文冲突必须维持 HOLD。','- 每条的原文定位、发现、边界和所需补救见 TSV。']
 (OUT/'HOLD38_SCIENTIFIC_REVIEW_REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf-8');print(json.dumps({'hold_events':len(rows),'reason_counts':cc},ensure_ascii=False,default=dict))
if __name__=='__main__':main()
