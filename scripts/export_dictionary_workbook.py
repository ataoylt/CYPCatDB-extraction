import sqlite3,json,hashlib
from pathlib import Path
import openpyxl
R=Path(__file__).resolve().parents[1]
O=R/'outputs/dictionary_export_20261123';O.mkdir(exist_ok=True)
D=R/'data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite'
c=sqlite3.connect(f'file:{D}?mode=ro',uri=True);c.row_factory=sqlite3.Row
def rows(t):return [dict(r) for r in c.execute('select * from '+t)]
def uid(p,s):return p+hashlib.sha256(str(s).encode()).hexdigest()[:16]
w=openpyxl.load_workbook('/Users/yangliantao/Downloads/CYPCatDB_v1_0_Formal_Data_Dictionary.xlsx',read_only=True)
data={s.title:[list(r) for r in s.values] for s in w}
headers={k:v[0] for k,v in data.items()}
for k in list(data):
 if k in ['Master_Export','文献证据汇总_LiteratureSummary'] or ('_' not in k):data[k]=[headers[k]]
def add(t,r):data[t].append([r.get(h) for h in headers[t]])
events=rows('event');enz=rows('enzyme');ass={r['event_id']:r for r in rows('event_assessment')};tax={r['event_id']:r for r in rows('source_taxonomy_current')}
refs={r['enzyme_id']:r for r in rows('formal_reference_sequence')};claims=rows('evidence_claim');papers=rows('paper');byevent={}
for r in claims:byevent.setdefault(r['event_id'],[]).append(r)
docmap={};
for p in papers:
 docmap[(p['pmid'] or '',p['doi'] or '')]=p['paper_id']
 add('SourceDocument',dict(source_document_id=p['paper_id'],pmid=p['pmid'],doi=p['doi'],title=p['title'],full_text_status=p['body_status']))
organisms={}
for e in enz:
 name=e['organism'];oid=uid('ORG_',name);organisms[oid]=name
 add('Enzyme',dict(enzyme_id=e['enzyme_id'],cyp_name=e['enzyme_name'],organism_id=oid,enzyme_identity_status=e['sequence_identity_status']))
for oid,name in organisms.items():add('Organism',dict(organism_id=oid,organism_name=name,scientific_name=name,notes='来源：enzyme.organism；保留原库标签，未重新作分类学核验'))
for eid,r in refs.items():add('ReferenceSequence',dict(reference_sequence_id=uid('SEQ_',eid),enzyme_id=eid,accession=r['sequence_accession'],protein_length=r['aa_length'],protein_sequence=r['protein_sequence'],sequence_sha256=r['sequence_sha256'],sequence_status=r['sequence_grade'],sequence_identity_level='REFERENCE_NOT_ASSAY_CONSTRUCT',is_primary_reference=True))
quotes={}
for r in rows('formal_claim_source_binding'):quotes.setdefault(r['claim_id'],[]).append(r['original_quote'])
routes={r['route_sha256']:json.loads(r['route_json']) for r in rows('p1_source_review_import')}
for r in rows('p1_formal_claim_binding'):
 q=routes.get(r['route_sha256'],{}).get('source_excerpt')
 if q:quotes.setdefault(r['claim_id'],[]).append(q)
orig={r['evidence_version_sha256']:r for r in rows('p450rdb_original_evidence')}
for r in rows('p450rdb_original_claim_bridge'):
 q=orig.get(r['evidence_version_sha256'],{}).get('verbatim_quote')
 if q:quotes.setdefault(r['claim_id'],[]).append(q)
evmap={r['event_id']:r for r in events}
for r in claims:
 eid=r['event_id'];e=evmap.get(eid,{});a=ass.get(eid,{});key=(r['pmid'] or '',r['doi'] or '')
 doc=docmap.get(key)
 if not doc:
  doc=uid('DOC_',key);docmap[key]=doc;add('SourceDocument',dict(source_document_id=doc,pmid=r['pmid'],doi=r['doi'],title=r['title']))
 q='\n\n'.join(dict.fromkeys(quotes.get(r['claim_id'],[]))) or None
 add('EvidenceClaim',dict(evidence_id=r['claim_id'],event_id=eid,source_document_id=doc,evidence_type=r['evidence_type'],evidence_quote=q,evidence_location=r['v02_source_location'],curation_notes='证据级别不从事件级自动继承；仅导出显式原文绑定'))
 add('文献证据汇总_LiteratureSummary',dict(Literature_Record_ID=r['claim_id'],PMID=r['pmid'],DOI=r['doi'],Literature_Title=r['title'],Organism=e.get('source_organism'),CYP_Name_in_Paper=r['reported_enzyme'],Enzyme_ID=e.get('enzyme_id'),Substrate_Name=r['reported_substrate'],Product_Name=r['reported_product'],Original_Evidence_Quote=q,Evidence_Location=r['v02_source_location'],Evidence_Type=r['evidence_type'],Related_Event_ID=eid,Related_Evidence_ID=r['claim_id']))
for e in events:
 eid=e['event_id'];a=ass.get(eid,{});en=e['enzyme_id'];rr=refs.get(en,{});cs=byevent.get(eid,[])
 base=dict(event_id=eid,enzyme_id=en,event_name=f"{e['reported_enzyme']}: {e['substrate_name']} → {e['product_name']}",event_status=a.get('positive_disposition'),curation_status=a.get('review_state'),reaction_type=e['reaction_type'],database_version=e['source_event_version'])
 add('CatalyticEvent',base)
 master=dict(base,cyp_name=e['reported_enzyme'],organism_name=e['source_organism'],primary_accession=rr.get('sequence_accession'),protein_sequence=rr.get('protein_sequence'),protein_length=rr.get('aa_length'),sequence_sha256=rr.get('sequence_sha256'),sequence_status=rr.get('sequence_grade'),evidence_level=a.get('evidence_grade'),evidence_review_status=a.get('review_state'))
 if rr:master['primary_reference_sequence_id']=uid('SEQ_',en)
 for role in ['substrate','product']:
  cid=uid('CMP_',eid+role);name=e[role+'_name'];sm=e[role+'_smiles'];status='LEGACY_UNRELEASED' if e['structure_released']!='Y' else 'SOURCE_RELEASED'
  add('ChemicalEntity',dict(compound_id=cid,original_name=name,smiles=sm,structure_status=status,structure_evidence_note='事件角色级标识，未按名称合并化学身份'))
  add('EventCompound',dict(event_compound_id=uid('EC_',eid+role),event_id=eid,compound_id=cid,compound_role=role,is_primary=True))
  master.update({f'primary_{role}_id':cid,f'{role}_original_name':name,f'{role}_smiles':sm,f'{role}_structure_status':status})
 add('Master_Export',master)
for r in rows('genome_event_link'):add('SequenceRecovery',dict(recovery_id=r['link_id'],enzyme_id=r['enzyme_id'],assembly_accession=r['assembly_accession'],hit_accession=r['protein_accession'],contig_or_scaffold=r['contig_accession'],start_position=r['start_1based'],end_position=r['end_1based'],strand=r['strand'],recovery_status=r['decision'],qc_notes=r['scope_limit_text']))
for r in rows('human_adjudication'):add('CurationHistory',dict(curation_id='HUMAN_'+str(r['adjudication_id']),entity_type='CatalyticEvent',entity_id=r['event_id'],action=r['decision'],reason=r['authorized_scope'],curator_id=r['reviewer'],action_date=r['reviewed_utc']))
for table in ['event_assessment','human_adjudication','document_asset','review_decision','pcyp_v4_phase2_sequence_candidate','historical_event']:
 rs=rows(table);hs=list(rs[0]) if rs else [];data[{'pcyp_v4_phase2_sequence_candidate':'Raw_SequenceCandidates'}.get(table,'Raw_'+table)]=[hs]+[[r[h] for h in hs] for r in rs]
summary=[['工作表','数据行数','填充状态']]
for k,v in data.items():
 if k in headers and (k=='Master_Export' or '_' not in k):summary.append([k,len(v)-1,'已有数据映射' if len(v)>1 else '当前库无可直接映射的结构化记录，留空待补'])
data={'导出概览':summary,**data}
data['导出说明']=[['项目','说明'],['来源数据库',str(D)],['数据库SHA256',hashlib.sha256(D.read_bytes()).hexdigest()],['范围','全部当前event及关联明细；历史事件单独保留'],['原文','只使用显式原文绑定；未将AI finding或标签视为原文'],['主证据','多条证据未任意选择primary，见EvidenceClaim'],['字段空值','当前数据库未存储或无可靠映射；不等同于论文未报告'],['化学身份','按事件角色生成导出ID，未凭名称去重；legacy SMILES保留未发布状态'],['状态词表','保留现库原始状态，尚未强制转换为模板受控词表'],['覆盖限制','本次汇总当前工作数据库，未扫描外部未入库交付包']]
(O/'payload.json').write_text(json.dumps(data,ensure_ascii=False,default=str))
print({k:len(v)-1 for k,v in data.items()})
