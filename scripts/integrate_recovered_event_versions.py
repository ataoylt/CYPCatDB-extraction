"""Append verified corrected-source versions; never overwrite old wrong-source audit/facts."""
from pathlib import Path
import json,sqlite3,hashlib,time,collections
R=Path(__file__).resolve().parents[1];O=R/'outputs/PCYPCatDB_formal_event_conversion_20261103';REC=O/'source_recovery';DB=O/'PCYPCatDB_evidence_qualified_events_v1.sqlite3'
def read(p):return json.loads(p.read_text())
def put(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 c=sqlite3.connect(DB);c.row_factory=sqlite3.Row;c.execute('PRAGMA foreign_keys=ON')
 old_ids={x[0] for x in c.execute('SELECT fact_id FROM facts')};old_quarantined={x[0] for x in c.execute('SELECT fact_id FROM facts WHERE source_identity_hold=1')}
 snap=O/'snapshots/phase1_before_source_versions.sqlite3';snap.parent.mkdir(exist_ok=True)
 if not snap.exists():s=sqlite3.connect(snap);c.backup(s);s.close()
 c.executescript('''CREATE TABLE IF NOT EXISTS source_versions(versioned_document_key TEXT PRIMARY KEY REFERENCES documents(document_key),base_document_key TEXT NOT NULL REFERENCES documents(document_key),original_artifact_sha256 TEXT NOT NULL,derived_text_sha256 TEXT NOT NULL,recovery_paper_result_path TEXT NOT NULL,strict_identity_status TEXT NOT NULL,details_json TEXT NOT NULL);CREATE TABLE IF NOT EXISTS recovered_fact_lineage(fact_id TEXT PRIMARY KEY REFERENCES facts(fact_id),versioned_document_key TEXT NOT NULL REFERENCES source_versions(versioned_document_key),original_recovered_fact_id TEXT NOT NULL,source_extraction_path TEXT NOT NULL,raw_fact_sha256 TEXT NOT NULL);''')
 added_docs=added_facts=added_evidence=0;source_cache={}
 for q in read(REC/'EXTRACTION_QUEUE.json'):
  base=q.get('base_document_key',q['document_key']);slug=q['slug'];pf=REC/'paper_results'/f'{slug}.json';pr=read(pf);d=read(REC/'extraction/documents'/f'{slug}.json');assert d['extraction_complete']
  identity=pr['strict_primary_identity'];assert identity['status']=='EXACT_PRIMARY_XML_IDENTIFIER' or identity['status'].startswith('PRIMARY_')
  mat=pr['material'];assert sha(mat['original_path'])==mat['original_sha256'];assert sha(mat['path'])==mat['derived_text_sha256']
  h=mat['original_sha256'];vk=base+'@SOURCE:'+h[:16]+('@PARSE:'+q['processing_version'] if q.get('processing_version') else '');vslug=hashlib.sha256(vk.encode()).hexdigest()[:20]
  if c.execute('SELECT 1 FROM source_versions WHERE versioned_document_key=?',(vk,)).fetchone():continue
  c.execute('INSERT INTO documents VALUES (?,?,?,?,?,?,?,?,?,?,?)',(vk,'NEW_SOURCE_VERSION_USER_AUTHORIZED_PROCESSING_NOT_INDIVIDUAL_HUMAN_SIGNOFF','NOT_SUPPLIED_FOR_NEW_SOURCE_VERSION','2026-11-03','NEW_CORRECTED_SOURCE_REQUIRES_FACT_REVIEW','CORRECTED_PRIMARY_IDENTITY_CLOSED',0,'NEW_VERSION_NO_INHERITED_FACT_SIGNOFF',len(d['facts']),'NO',json.dumps({'base_document_key':base,'source_identity':identity,'source_artifact':mat,'original_human_decision_retained':True},ensure_ascii=False)))
  c.execute('INSERT INTO source_versions VALUES (?,?,?,?,?,?,?)',(vk,base,h,mat['derived_text_sha256'],str(pf),identity['status'],json.dumps(pr,ensure_ascii=False)));added_docs+=1
  offline=read(REC/'offline'/f'{slug}.json');offline['document']['document_key']=vk;offline['document']['base_document_key']=base;offline['source_version_id']=vk;put(O/'versioned_offline'/f'{vslug}.json',offline)
  for f in d['facts']:
   origin=hashlib.sha256((q['document_key']+f['signature']).encode()).hexdigest()[:24];fid=hashlib.sha256((vk+f['signature']).encode()).hexdigest()[:24]
   evs=[e for field in f.get('field_evidence',{}).values() for e in field];raw=json.dumps(f,ensure_ascii=False)
   c.execute('INSERT INTO facts VALUES (?,?,?,?,?,?,?,?,?,?,?,?)',(fid,vk,f['kind'],f['enzyme_type'],f['machine_status'],'PENDING','NOT_ESTABLISHED_BY_THESE_FILES','N',0,len(evs),'NEW_VERIFIED_SOURCE_VERSION_PENDING_EVENT_REVIEW',raw));added_facts+=1
   c.execute('INSERT INTO recovered_fact_lineage VALUES (?,?,?,?,?)',(fid,vk,origin,str(REC/'extraction/documents'/f'{slug}.json'),hashlib.sha256(raw.encode()).hexdigest()))
   for name,pair in f['f'].items():
    if isinstance(pair,list) and len(pair)==2 and pair[0]:c.execute('INSERT INTO fact_fields VALUES (?,?,?,?)',(fid,name,pair[0],'AI_EXTRACTION_NOT_VERBATIM_EVIDENCE'))
   for e in evs:
    path=Path(e['source_path'])
    if str(path) not in source_cache:source_cache[str(path)]=(path.read_text(errors='replace'),sha(path))
    txt,actual=source_cache[str(path)];assert actual==e['source_file_sha256'] and txt[e['start']:e['end']]==e['original_quote']
    rowno=c.execute('SELECT coalesce(max(import_row_number),0)+1 FROM verbatim_evidence').fetchone()[0]
    cur=c.execute('INSERT INTO verbatim_evidence(import_row_number,fact_id,document_key,field_name,paragraph_id,original_quote_imported,source_path,source_sha256,start_offset,end_offset,curator_interpretation,source_identity_hold,integrated_disposition,raw_json) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)',(rowno,fid,vk,e['field'],e['paragraph_id'],e['original_quote'],e['source_path'],e['source_file_sha256'],e['start'],e['end'],e['curator_interpretation'],0,'NEW_VERIFIED_SOURCE_VERSION_NOT_INHERITED_HUMAN_SIGNOFF',json.dumps(e,ensure_ascii=False)));added_evidence+=1
    c.execute('INSERT INTO evidence_replay_audit VALUES (?,?,?,?,1,?)',(cur.lastrowid,'EXACT_SOURCE_SPAN_AND_HASH',actual,e['original_quote'],'NOT_PERFORMED_BY_IMPORT'))
 c.commit();assert old_ids<={r[0] for r in c.execute('SELECT fact_id FROM facts')};assert old_quarantined=={r[0] for r in c.execute('SELECT fact_id FROM facts WHERE source_identity_hold=1')};assert not c.execute('PRAGMA foreign_key_check').fetchall();assert c.execute('PRAGMA integrity_check').fetchone()[0]=='ok'
 result={'new_source_versions_added':added_docs,'new_observations_added':added_facts,'new_field_evidence_added':added_evidence,'all_versioned_documents':c.execute('SELECT COUNT(*) FROM source_versions').fetchone()[0],'all_versioned_observations':c.execute('SELECT COUNT(*) FROM recovered_fact_lineage').fetchone()[0],'original_quarantined_observations_unchanged':len(old_quarantined),'old_fact_ids_retained':True,'old_human_audit_overwritten':False,'formal_application_at_import':False,'updated_at_unix':time.time()};put(O/'SOURCE_VERSION_INTEGRATION.json',result);print(json.dumps(result,ensure_ascii=False));c.close()
if __name__=='__main__':main()
