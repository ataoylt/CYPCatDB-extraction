import sqlite3,json,csv,collections
from pathlib import Path
import openpyxl
from openpyxl.cell import WriteOnlyCell
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
from openpyxl.styles import Font,PatternFill
R=Path(__file__).resolve().parents[1];O=R/'outputs/verbatim_all_20261125';O.mkdir(exist_ok=True)
c=sqlite3.connect(f'file:{R}/data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite?immutable=1',uri=True);c.row_factory=sqlite3.Row
facts=collections.defaultdict(list)
for r in c.execute('select * from ai_fact_candidate'):facts[r['fact_id']].append(dict(r))
meta=json.loads((R/'output/文献分类整理_20261101/epmc_metadata.json').read_text())
H=['PMID','DOI','文献名称','作者','酶_AI提取','来源物种_AI提取','底物名称_AI提取','产物名称_AI提取','原文证据_逐字','证据字段','证据角色','页码','章节','段落ID','图表编号','原文匹配状态','科学审核状态','PDF目视核验状态','Fact_ID','Evidence_Row_ID','源文本文件','源文本SHA256','起始偏移','结束偏移','原始文件','原始文件SHA256','关联说明']
w=openpyxl.Workbook(write_only=True);s=w.create_sheet('逐字原文证据');s.freeze_panes=None
cells=[]
for h in H:
 x=WriteOnlyCell(s,value=h);x.font=Font(bold=True,color='FFFFFF');x.fill=PatternFill('solid',fgColor='203D59');cells.append(x)
s.append(cells)
count=0;blank=0;ambiguous=0
with (O/'CYPCatDB_全部逐字原文证据.tsv').open('w',encoding='utf-8-sig',newline='') as f:
 writer=csv.writer(f,delimiter='\t');writer.writerow(H)
 for r in c.execute('select * from original_field_evidence order by import_row'):
  if not (r['original_quote'] or '').strip():blank+=1;continue
  try:ids=json.loads(r['source_pmid_doi'])
  except (ValueError,TypeError):ids={}
  if not isinstance(ids,dict):ids={}
  pm=str(ids.get('pmid') or '');doi=ids.get('doi');md=meta.get(pm,{})
  fs=facts[r['fact_id']];signatures={tuple(x.get(k) for k in ['extracted_enzyme','extracted_source_taxon','extracted_substrate','extracted_product']) for x in fs}
  vals=list(next(iter(signatures))) if len(signatures)==1 else [None]*4
  if len(signatures)>1:ambiguous+=1
  row=[pm,doi,md.get('title'),md.get('authorString'),*vals,r['original_quote'],r['field'],r['evidence_role'],r['page_number'],r['section'],r['paragraph_id'],r['figure_table_id'],r['quote_match_status'],r['scientific_review_status'],r['original_visual_verification'],r['fact_id'],r['import_row'],r['source_path'],r['source_file_sha256'],r['start'],r['end'],r['primary_original_file_path'],r['primary_original_file_sha256'],'同Fact_ID字段候选；AI解释不等于引文' if len(signatures)==1 else 'Fact_ID候选冲突或缺失，实体留空']
  writer.writerow(row)
  cells=[]
  for v in row:
   if isinstance(v,str):v=ILLEGAL_CHARACTERS_RE.sub(lambda m:'\\u%04x'%ord(m.group()),v)
   x=WriteOnlyCell(s,value=v)
   if isinstance(v,str):x.data_type='s'
   cells.append(x)
  s.append(cells);count+=1
s.auto_filter.ref=f'A1:AA{count+1}'
w.save(O/'CYPCatDB_全部逐字原文证据.xlsx')
summary={'nonempty_quote_rows':count,'empty_quote_rows_excluded':blank,'ambiguous_entity_rows':ambiguous,'note':'TSV保留原始字符，Excel不支持的控制字符转义。每行一个字段级原文片段，不等于独立反应。'}
(O/'validation.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2));print(summary)
