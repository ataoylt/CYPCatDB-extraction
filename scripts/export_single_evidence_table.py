import json,hashlib,html,re,collections,sqlite3
from pathlib import Path
import openpyxl
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
from openpyxl.utils import get_column_letter
R=Path(__file__).resolve().parents[1];O=R/'outputs/single_evidence_20261125';O.mkdir(exist_ok=True)
d=json.loads((R/'outputs/dictionary_export_20261123/payload.json').read_text())
pointer=json.loads((R/'data/curation/publication_v1/current.json').read_text())
actual=hashlib.sha256((R/pointer['database']).read_bytes()).hexdigest()
assert actual==pointer['sha256']
assert actual==dict(d['导出说明'][1:])['数据库SHA256'],'snapshot stale'
def rows(n):return [dict(zip(d[n][0],r)) for r in d[n][1:]]
meta=json.loads((R/'output/文献分类整理_20261101/epmc_metadata.json').read_text())
doi={v.get('doi','').lower():v for v in meta.values() if v.get('doi')}
master={r['event_id']:r for r in rows('Master_Export')}
ev={r['evidence_id']:r for r in rows('EvidenceClaim')}
c=sqlite3.connect(f'file:{R/pointer["database"]}?immutable=1',uri=True);c.row_factory=sqlite3.Row
repaired=collections.Counter()
direct={r['claim_id']:dict(r) for r in c.execute('select * from evidence_claim')}
spans=collections.defaultdict(list)
for r in c.execute('select s.*,d.event_id,d.paper_id from decision_source_span s join review_decision d using(decision_id)'):
 spans[(r['event_id'],r['paper_id'])].append(dict(r))
for claim,q in ev.items():
 if q.get('evidence_quote'):continue
 raw=direct[claim];text=raw.get('v02_span_source') or ''
 if raw['evidence_type'] in ('ORIGINAL_PDF_EXACT_QUOTE','ORIGINAL_PDF_AI_SOURCE_EXTRACTION') and len(text)>100:
  q['evidence_quote']=text;q['evidence_location']=raw['v02_source_location'];q['_binding']='Claim直接保存的原文；沿用原有核验状态';repaired['claim_direct']+=1;continue
 paper='PMID:'+str(raw['pmid']) if raw['pmid'] else 'DOI:'+str(raw['doi'])
 matches=spans.get((raw['event_id'],paper),[])
 if matches:
  q['evidence_quote']='\n\n'.join(dict.fromkeys(x['original_quote'] for x in matches));q['evidence_location']='; '.join(f"{x['source_path']} [{x['start']}:{x['end']}] SHA256={x['source_sha256']}" for x in matches);q['_binding']='同一Event及文献的审核原文片段；非Claim专属绑定';repaired['event_paper_span']+=1
H=['PMID','文献名称','作者','酶','来源物种','底物名称','产物名称','底物SMILES','产物SMILES','酶序列','原文证据','原文位置','DOI','Event_ID','Evidence_ID','序列登录号','序列身份状态','底物结构状态','产物结构状态','事件审核状态','事件处置','缺失或待核问题','文献元数据来源','数据快照SHA256']
w=openpyxl.Workbook();s=w.active;s.title='文献实验原文证据';s.append(H);counts=collections.Counter();seen=set();out=[]
for r in rows('文献证据汇总_LiteratureSummary'):
 m=master.get(r['Related_Event_ID'],{});q=ev.get(r['Related_Evidence_ID'],{});pm=str(r.get('PMID') or '');dd=str(r.get('DOI') or '')
 md=meta.get(pm) or doi.get(dd.lower(),{});title=md.get('title') or r.get('Literature_Title');authors=md.get('authorString')
 if title:title=html.unescape(re.sub('<[^>]+>','',title))
 sub=r.get('Substrate_Name');prod=r.get('Product_Name');ss=m.get('substrate_smiles') if sub==m.get('substrate_original_name') else None;ps=m.get('product_smiles') if prod==m.get('product_original_name') else None
 vals=[pm,title,authors,r.get('CYP_Name_in_Paper'),r.get('Organism'),sub,prod,ss,ps,m.get('protein_sequence'),q.get('evidence_quote'),q.get('evidence_location'),dd,r['Related_Event_ID'],r['Related_Evidence_ID'],m.get('primary_accession'),m.get('sequence_status'),m.get('substrate_structure_status'),m.get('product_structure_status'),m.get('curation_status'),m.get('event_status')]
 issues=[]
 for i,label in [(0,'PMID'),(1,'文献名称'),(2,'作者'),(3,'酶'),(4,'来源物种'),(5,'底物名称'),(6,'产物名称'),(7,'底物SMILES'),(8,'产物SMILES'),(9,'酶序列'),(10,'原文证据')]:
  if not vals[i]:issues.append('缺'+label);counts['缺'+label]+=1
 if ss or ps:issues.append('SMILES沿用数据库记录，需按结构状态核对')
 if vals[9]:issues.append('参考蛋白序列；不自动等同实测构建体')
 if sub!=m.get('substrate_original_name') or prod!=m.get('product_original_name'):issues.append('证据底物/产物名称与Event不一致，未跨名称填SMILES');counts['名称不一致']+=1
 key=(pm,dd,vals[3],vals[4],sub,prod,vals[10]);
 if key in seen:issues.append('存在相同文献-酶-底物-产物-引文记录');counts['重复键后续行']+=1
 seen.add(key)
 if q.get('_binding'):issues.append(q['_binding'])
 if not vals[10]:issues.append('尚无可确定的Claim或Event-文献原文绑定；不代表全文未提取')
 vals += ['；'.join(issues),'本地Europe PMC元数据缓存' if md else '数据库原有题名；作者待补',actual]
 out.append(vals)
# Preserve events without claims explicitly.
covered={v[13] for v in out}
for eid,m in master.items():
 if eid in covered:continue
 out.append([None,None,None,m.get('cyp_name'),m.get('organism_name'),m.get('substrate_original_name'),m.get('product_original_name'),m.get('substrate_smiles'),m.get('product_smiles'),m.get('protein_sequence'),None,None,None,eid,None,m.get('primary_accession'),m.get('sequence_status'),m.get('substrate_structure_status'),m.get('product_structure_status'),m.get('curation_status'),m.get('event_status'),'该Event无EvidenceClaim关联；缺文献及原文证据',None,actual]);counts['无Claim事件']+=1
for ri,row in enumerate(out,2):
 s.append([ILLEGAL_CHARACTERS_RE.sub(lambda x:'\\u%04x'%ord(x.group()),v) if isinstance(v,str) else v for v in row])
 for ci in range(1,len(H)+1):
  cell=s.cell(ri,ci)
  if isinstance(cell.value,str):cell.data_type='s'
 s.row_dimensions[ri].height=60
s.freeze_panes=None;s.auto_filter.ref=s.dimensions;s.sheet_view.showGridLines=False
for cell in s[1]:cell.font=Font(bold=True,color='FFFFFF');cell.fill=PatternFill('solid',fgColor='203D59');cell.alignment=Alignment(wrap_text=True)
s.row_dimensions[1].height=32
for i in range(1,len(H)+1):s.column_dimensions[get_column_letter(i)].width=26
for col,width in [('B',55),('C',40),('J',55),('K',90),('V',65)]:s.column_dimensions[col].width=width
for row in s.iter_rows(min_row=2):
 for cell in row:cell.alignment=Alignment(vertical='top',wrap_text=True)
f=O/'CYPCatDB_文献酶反应原文证据总表_引文修正版.xlsx';w.save(f)
v=openpyxl.load_workbook(f,read_only=True);assert len(v.sheetnames)==1 and v.active.max_row==len(out)+1
stats=dict(rows=len(out),events=len(master),issues=dict(counts),repaired=dict(repaired),source_sha256=actual)
(O/'validation.json').write_text(json.dumps(stats,ensure_ascii=False,indent=2));print(json.dumps(stats,ensure_ascii=False))
