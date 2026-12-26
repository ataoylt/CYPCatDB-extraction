"""Line-boundary section parsing for newly recovered Wiley primary PDF.
Preserves old selection/version and withdraws abstract-only claims pending real Results coverage.
"""
from pathlib import Path
import importlib.util,json,hashlib,re,sqlite3,subprocess,sys,time,collections
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_formal_event_conversion_20261103';REC=O/'source_recovery';BASE='PMID:29476632';TAG='LINE_SECTION_V2'
def mod(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
c=mod('campaign',R/'scripts/complete_microbe_corpus.py');c.O=REC;c.RUN=REC/'extraction';pmod=c.P;oldslug=hashlib.sha256(BASE.encode()).hexdigest()[:20];old=c.read(REC/'offline'/f'{oldslug}.json');key=BASE+'@PARSE:'+TAG;slug=hashlib.sha256(key.encode()).hexdigest()[:20];raw=Path(old['document']['local_body_path']).read_text(errors='replace')
def section(line,current):
 t=line.strip().lstrip('#').strip();t=re.sub(r'^(?:\d+(?:\.\d+)*)?\s*\|\s*','',t);t=re.sub(r'^[■▪◆]+\s*','',t);return pmod.section(t,current)
# Start a new span before each genuine major heading, so a heading at the end of a block cannot reclassify all earlier text.
points=[(0,'UNKNOWN')];off=0;mode='UNKNOWN'
for line in raw.splitlines(keepends=True):
 nxt=section(line,mode)
 if nxt!=mode:
  points.append((off,nxt));mode=nxt
 off+=len(line)
points.append((len(raw),mode));spans=[];prefix=hashlib.sha256(key.encode()).hexdigest()[:10]
for (a,mode),(b,_) in zip(points,points[1:]):
 pos=a
 while pos<b:
  end=min(pos+1800,b)
  if end<b:
   nl=raw.rfind('\n',pos+550,end)
   if nl>=0:end=nl+1
  txt=raw[pos:end];role='AUDIT_ONLY';reason='NONEXPERIMENTAL_OR_REFERENCE';tag=mode
  if mode=='REFERENCES':pass
  elif mode=='INTRODUCTION':role='ENTITY_CONTEXT';reason='BACKGROUND_RETAINED_NOT_CURRENT_EXPERIMENT'
  elif mode in ['RESULTS','DISCUSSION']:role='CORE';reason='RESULTS_DISCUSSION_CURRENT_OBSERVATION_CANDIDATE'
  elif mode=='METHODS':role='METHOD_CONTEXT';reason='ACTUAL_CONSTRUCT_CONDITIONS_AND_CONTROL_CONTEXT'
  elif mode=='ABSTRACT':role='ENTITY_CONTEXT';reason='ABSTRACT_NOT_INDEPENDENT_EXPERIMENT'
  elif mode=='SUPPLEMENT':role='SI_CATALOG_CONTEXT';reason='PRIMARY_ARTICLE_SI_AVAILABILITY_NOTE_NOT_ACTUAL_SI'
  elif pmod.REACTION.search(txt):role='CORE';reason='EXPERIMENTAL_CUE_UNKNOWN_SECTION'
  elif pmod.CYP.search(txt):role='ENTITY_CONTEXT';reason='ENZYME_IDENTITY_CONTEXT'
  spans.append({'id':f'{prefix}P{len(spans)+1:05d}','source_path':old['document']['local_body_path'],'source_sha256':old['source_sha256'],'start':pos,'end':end,'line':raw.count('\n',0,pos)+1,'text':txt,'section':tag,'role':role,'reason':reason,'material_type':'PRIMARY_BODY'});pos=end
assert ''.join(p['text'] for p in spans)==raw
x=dict(old);x['document']=dict(old['document'],document_key=key,base_document_key=BASE);x['paragraphs']=spans;marks=[(m.start(),int(m[1])) for m in re.finditer(r'(?m)^## 第 (\d+) 页',raw)];sample=old['paragraphs'][0]
for p in spans:
 p.update(source_pmid_doi={'pmid':'29476632','doi':'10.1002/bit.26583'},paragraph_id=p['id'],original_language='en_UNVERIFIED',figure_table_id=';'.join(dict.fromkeys(re.findall(r'(?:Fig(?:ure)?\.?|Table)\s*S?\d+[A-Za-z]?',p['text'],re.I))),page_number=max((pg for off,pg in marks if off<=p['start']),default=None),primary_original_file_path=sample['primary_original_file_path'],primary_original_file_sha256=sample['primary_original_file_sha256'],text_origin='PDF_DERIVED_MARKDOWN',original_visual_verification='PENDING',scientific_review_status='PENDING');p['page_number_basis']='PDF_FILE_PAGE_INDEX_FROM_MD_MARKER' if p['page_number'] else 'UNKNOWN_DO_NOT_INFER'
x['core_ids']=[p['id'] for p in spans if p['role']=='CORE'];x['selected_ids']=[p['id'] for p in spans if p['role']!='AUDIT_ONLY'];x['selected_chars']=sum(len(p['text']) for p in spans if p['id'] in set(x['selected_ids']));x['processing_version']=TAG
assert len(x['core_ids'])>=10,collections.Counter(p['role'] for p in spans)
q={'document_key':key,'base_document_key':BASE,'slug':slug,'title':x['document']['title'],'core_paragraphs':len(x['core_ids']),'raw_chars':len(raw),'selected_chars':x['selected_chars'],'processing_version':TAG};c.put(REC/'offline'/f'{slug}.json',x)
old_result=c.read(REC/'paper_results'/f'{oldslug}.json');new_result=dict(old_result,paper=dict(old_result['paper'],document_key=key,base_document_key=BASE),candidate=q,processing_version=TAG);c.put(REC/'paper_results'/f'{slug}.json',new_result)
# Keep the previous source version and its observations, but prevent an abstract/reference-only selection from being admitted as a complete experiment.
db=sqlite3.connect(O/'PCYPCatDB_evidence_qualified_events_v1.sqlite3');db.row_factory=sqlite3.Row;db.execute('PRAGMA foreign_keys=ON');affected=[]
for r in db.execute('SELECT f.fact_id FROM facts f JOIN source_versions s ON f.document_key=s.versioned_document_key WHERE s.base_document_key=? AND s.versioned_document_key NOT LIKE ?', (BASE,'%@PARSE:%')).fetchall():
 fid=r['fact_id'];affected.append(fid)
 for claim in db.execute('SELECT * FROM catalytic_claims WHERE fact_id=?',(fid,)).fetchall():
  ev=dict(db.execute('SELECT * FROM catalytic_events WHERE event_id=?',(claim['event_id'],)).fetchone());db.execute('INSERT INTO withheld_conversion_history(event_id,claim_id,fact_id,reason,event_json,claim_json) VALUES (?,?,?,?,?,?)',(claim['event_id'],claim['claim_id'],fid,'PRIMARY_SELECTION_STUCK_ABSTRACT_RESULTS_NOT_COVERED',json.dumps(ev),json.dumps(dict(claim))));db.execute('DELETE FROM catalytic_claim_evidence WHERE claim_id=?',(claim['claim_id'],));db.execute('DELETE FROM catalytic_claims WHERE claim_id=?',(claim['claim_id'],))
 db.execute("UPDATE conversion_tasks SET state='HOLD',reason='PRIOR_PARSE_COVERED_ABSTRACT_AND_REFERENCES_NOT_FULL_EXPERIMENT' WHERE fact_id=?",(fid,))
for (eid,) in db.execute('SELECT event_id FROM catalytic_events WHERE event_id NOT IN (SELECT event_id FROM catalytic_claims)').fetchall():
 for table in ['structural_novelty_review','event_scope_audit']:db.execute('DELETE FROM '+table+' WHERE event_id=?',(eid,))
 db.execute('DELETE FROM catalytic_events WHERE event_id=?',(eid,))
db.commit();db.close();c.put(REC/'SELECTION_REPAIR_PROVENANCE.json',{'paper_key':BASE,'new_processing_key':key,'old_core_paragraphs':len(old['core_ids']),'new_core_paragraphs':len(x['core_ids']),'old_role_counts':dict(collections.Counter(p['role'] for p in old['paragraphs'])),'new_role_counts':dict(collections.Counter(p['role'] for p in spans)),'old_version_fact_ids_preserved_and_held':affected,'reason':'Wiley vertical-bar headings were not recognized; new line-boundary parser preserves exact source offsets and excludes abstract/reference-only admission.','original_primary_file_unchanged':True})
queue=c.read(REC/'EXTRACTION_QUEUE.json');queue=[r for r in queue if r.get('base_document_key',r['document_key'])!=BASE]+[q];c.put(REC/'EXTRACTION_QUEUE.json',queue)
m=c.M;m.O=REC/'extraction';m.BASE_OUT=REC;m.ACTIVE_SAMPLE=queue;m.TOKEN_BUDGET=None;m.eb.OUT=m.O;api=c.RecoverableAPI();m.run_doc(api,q);m.summarize()
for name in ['integrate_recovered_event_versions.py','convert_reviewed_events.py','finalize_reviewed_events.py']:subprocess.run([sys.executable,str(R/'scripts'/name)]+(['run'] if name=='convert_reviewed_events.py' else []),check=True)
