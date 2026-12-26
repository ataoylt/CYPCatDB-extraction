"""New NSF publisher-layout primary version with original figure labels; not missing SI."""
from pathlib import Path
import importlib.util,json,hashlib,subprocess,sys,re,time,sqlite3
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_formal_event_conversion_20261103';REC=O/'source_recovery';N=O/'hold_resolution_20261103/new_materials';BASE='PMID:32786740';KEY=BASE+'@LAYOUT:NSF_PUBLISHER_PDF_V2'
def module(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
c=module('campaign',R/'scripts/complete_microbe_corpus.py');v=module('finalizer',R/'scripts/finalize_reviewed_events.py');c.O=REC;c.RUN=REC/'extraction';v.C=REC
oldslug=hashlib.sha256(BASE.encode()).hexdigest()[:20];slug=hashlib.sha256(KEY.encode()).hexdigest()[:20];old=c.read(REC/'paper_results'/f'{oldslug}.json');meta=next(x for f in N.glob('*.json') if (x:=c.read(f)).get('doi')=='10.1021/jacs.0c06312' and x.get('status','').startswith('DOWNLOADED'))
pf=REC/'paper_results'/f'{slug}.json'
if not pf.exists():
 paper=dict(old['paper'],document_key=KEY,base_document_key=BASE,slug=slug)
 material=c.body_file(paper,meta['path']);assert material is not None
 original_section=c.P.section
 def primary_section(line,current):
  t=re.sub(r'^[■▪◆]+\s*','',line.strip());n=original_section(t,current)
  return current if n=='SUPPLEMENT' else n
 c.P.section=primary_section;q=c.prepare(paper,material)
 # High-recall candidate selection must not discard actual current assays under unrecognized Introduction headings.
 offline_path=REC/'offline'/f'{slug}.json';prepared=c.read(offline_path);promoted=[]
 for para in prepared['paragraphs']:
  if para['section']=='REFERENCES' or para['role']=='CORE':continue
  text=para['text']
  current_assay=bool(re.search(r'(?is)recombinant (?:proteins?|enzymes?).{0,800}(?:subjected|assay|incubat|turnover|conversion|cataly[sz])',text) or re.search(r'(?is)\b(?:we|our)\b.{0,300}(?:purified|screened|assayed|constructed|characterized|synthesized|demonstrat)',text) or re.search(r'(?is)cataly[sz]ed (?:homo|hetero)?dimerization.{0,500}resulted',text))
  if current_assay:para['role']='CORE';para['reason']='CURRENT_ASSAY_CUES_OVERRIDE_PROVISIONAL_SECTION_LABEL';promoted.append(para['id'])
 prepared['core_ids']=[p['id'] for p in prepared['paragraphs'] if p['role']=='CORE'];prepared['selected_ids']=[p['id'] for p in prepared['paragraphs'] if p['role']!='AUDIT_ONLY'];prepared['selected_chars']=sum(len(p['text']) for p in prepared['paragraphs'] if p['id'] in set(prepared['selected_ids']));prepared['processing_version']='NSF_PUBLISHER_LAYOUT_V2_CURRENT_ASSAY_CUES';c.put(offline_path,prepared)
 c.put(N/'CURRENT_ASSAY_SELECTION_REPAIR.json',{'new_processing_key':KEY,'promoted_original_paragraph_ids':promoted,'reason':'Visual inspection found current recombinant NascB/NznB assays excluded under Introduction. Promotion supplies candidates only; same-experiment/source/polarity chemistry checks still required.','source_text_and_offsets_unchanged':True,'current_core_paragraphs':len(prepared['core_ids'])})
 q.update(base_document_key=BASE,processing_version='NSF_PUBLISHER_LAYOUT_V2_CURRENT_ASSAY_CUES',core_paragraphs=len(prepared['core_ids']),selected_chars=prepared['selected_chars']);assert q['core_paragraphs']>=10,q
 result={'paper':paper,'material':material,'candidate':q,'result':{'status':'NEW_PUBLISHER_LAYOUT_FROM_NSF','path':meta['path'],'resolved_url':meta['url'],'role':'Primary article with text-accessible figure compound labels, not SI'},'processing_version':'NSF_PUBLISHER_LAYOUT_V2_CURRENT_ASSAY_CUES'};c.put(pf,result);identity=v.source_identity(KEY);assert not identity['status'].startswith('HOLD_');result['strict_primary_identity']=identity;c.put(pf,result)
else:result=c.read(pf);q=result['candidate']
# Explicit curator guard from inspected original Figures1B/2 and current primary text; does not pose as human signoff.
db=sqlite3.connect(O/'PCYPCatDB_evidence_qualified_events_v1.sqlite3');db.execute('CREATE TABLE IF NOT EXISTS auxiliary_source_constraints(base_document_key TEXT PRIMARY KEY,constraint_text TEXT NOT NULL,origin TEXT NOT NULL,source_path TEXT NOT NULL,source_sha256 TEXT NOT NULL)');db.execute('INSERT OR REPLACE INTO auxiliary_source_constraints VALUES (?,?,?,?,?)',(BASE,'Primary Figure1B explicitly labels substrate6 brevianamide F and products2 (+)-naseseazine B,4 (-)-naseseazine C,5 (-)-aspergilazine A. Figure2/current adjacent text reports recombinant NascB6->4 and NznB6->2. The CMB-MQ030 isolate in the inspected text is linked to nasc/nzn; do not transfer that native isolate to NzeB merely by adjacency. The inspected pages do not alone establish the NzeB native isolate. Number-name mapping is not a new reaction or raw NMR certification; all member/assay/native-source and structure limitations still apply.','ASSISTANT_PRIMARY_FIGURE_INSPECTION_NOT_HUMAN_FACT_SIGNOFF',meta['path'],meta['sha256']));db.commit();db.close()
queue=c.read(REC/'EXTRACTION_QUEUE.json');queue=[r for r in queue if r['document_key']!=q['document_key']]+[q];c.put(REC/'EXTRACTION_QUEUE.json',queue)
m=c.M;m.O=REC/'extraction';m.BASE_OUT=REC;m.ACTIVE_SAMPLE=queue;m.TOKEN_BUDGET=None;m.eb.OUT=m.O;api=c.RecoverableAPI();m.run_doc(api,q);m.summarize()
for script in ['integrate_recovered_event_versions.py','convert_reviewed_events.py','finalize_reviewed_events.py']:subprocess.run([sys.executable,str(R/'scripts'/script)]+(['run'] if script=='convert_reviewed_events.py' else []),check=True)
c.put(N/'NSF_LAYOUT_PROCESSING_PROGRESS.json',{'state':'NSF_PRIMARY_LAYOUT_CURRENT_ASSAY_VERSION_EXTRACTED_INTEGRATED_AND_REVIEWED','base_paper':BASE,'layout_processing_key':KEY,'not_SI':True,'missing_SI_not_automatically_resolved':True,'updated_at_unix':time.time()})
