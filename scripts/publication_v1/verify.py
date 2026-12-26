"""Checks admission boundaries and immutable provenance; does not validate scientific truth."""
from workdb import ROOT,SRC,connect,digest,record
from pathlib import Path
import sqlite3,json,collections
c=connect();original=sqlite3.connect(SRC.resolve().as_uri()+'?mode=ro',uri=True);original.row_factory=sqlite3.Row
assert c.execute('pragma integrity_check').fetchone()[0]=='ok';assert not c.execute('pragma foreign_key_check').fetchall()
assert c.execute('select count(distinct event_id) from all_event').fetchone()[0]==c.execute('select count(*) from event').fetchone()[0]+3
assert c.execute('select count(*) from event').fetchone()[0]>=2472
assert c.execute('select count(*) from historical_event').fetchone()[0]==3
for table in ['event','enzyme','evidence_claim','formal_reference_sequence','genome_event_link']:
 fields=[r[1] for r in original.execute('pragma table_info('+table+')')]
 # Compare frozen values as multisets, avoiding dependency on row order or added curation columns.
 frozen=collections.Counter(tuple(r) for r in original.execute('select '+','.join(fields)+' from '+table))
 current=collections.Counter(tuple(r) for r in c.execute('select '+','.join(fields)+' from '+table))
 assert not (frozen-current),table+' frozen row changed or removed'
 pk=[r[1] for r in original.execute('pragma table_info('+table+')') if r[5]]
 assert pk,table+' requires stable primary key'
 frozen_ids={tuple(r) for r in original.execute('select '+','.join(pk)+' from '+table)}
 indexed=collections.Counter(tuple(r[k] for k in pk) for r in c.execute('select '+','.join(pk)+' from '+table))
 assert all(indexed[k]==1 for k in frozen_ids),table+' frozen ID altered or duplicated'
assert digest(SRC)==c.execute("select value from curation_metadata where key='source_v09_sha256'").fetchone()[0]
assert c.execute('select count(*) from event_assessment').fetchone()[0]==c.execute('select count(*) from all_event').fetchone()[0]
assert c.execute("select count(*) from event_assessment where review_state in ('PENDING','PRIOR_REVIEW_REQUIRES_REASSESSMENT') and evidence_grade is not null").fetchone()[0]==0
assert c.execute("select count(*) from verified_core where dispute!='N' or evidence_grade!='A'").fetchone()[0]==0
assert c.execute("select count(*) from verified_core where verified_substrate_smiles is not null or verified_product_smiles is not null").fetchone()[0]==0
assert c.execute('select count(*) from verified_core join excluded_history using(event_id)').fetchone()[0]==0
assert c.execute("select count(*) from verified_core where legacy_tier='Silver'").fetchone()[0]>0
for r in c.execute("select a.event_id,a.current_decision_ids from event_assessment a join event e using(event_id) where a.evidence_grade='A'"):
 ids=[int(v) for v in r['current_decision_ids'].split(';')];ds=[c.execute('select * from review_decision where decision_id=?',(i,)).fetchone() for i in ids];assert any(d['evidence_grade']=='A' and all(d[k]=='SUPPORTED' for k in ['enzyme_identity','source_species','substrate_support','product_support','experiment_support']) for d in ds)
for r in c.execute('select distinct d.body_asset_sha256,a.path from review_decision d join document_asset a on d.paper_id=a.paper_id and d.body_asset_sha256=a.sha256'):
 p=ROOT/r['path'];assert p.exists() and digest(p)==r['body_asset_sha256']
assert c.execute('select count(*) from review_decision d where not exists(select 1 from document_asset a where a.paper_id=d.paper_id and a.sha256=d.body_asset_sha256)').fetchone()[0]==0
# Prior notes may inform review but cannot admit unreviewed candidates by old tier or annotation flags.
assert c.execute("select count(*) from verified_core v where not exists(select 1 from review_decision d where d.event_id=v.event_id and d.evidence_grade='A')").fetchone()[0]==0
count=c.execute('select count(*) from review_decision').fetchone()[0]
try:
 record('28165039',['PCYP_EVT_549018336273a5f9'],'A',['SUPPORTED','SUPPORTED','UNRESOLVED','SUPPORTED','SUPPORTED'],'dummy','dummy','dummy','dummy','dummy')
 raise AssertionError('A admission with unresolved substrate was incorrectly allowed')
except AssertionError as e:
 assert 'A requires' in str(e)
assert c.execute('select count(*) from review_decision').fetchone()[0]==count
try:
 c.execute('update review_decision set finding=finding where decision_id=(select min(decision_id) from review_decision)')
 raise AssertionError('Ledger update was incorrectly allowed')
except sqlite3.IntegrityError:pass
c.rollback()
public_original=set()
for r in original.execute('select pmid,doi from evidence_claim'):
 pm=(r['pmid'] or '').strip();doi=(r['doi'] or '').strip().lower();public_original.add('PMID:'+pm if pm else 'DOI:'+doi)
assert len(public_original)==866
assert all(c.execute('select 1 from paper where paper_id=?',(p,)).fetchone() for p in public_original)
# Human approvals are allowed only when explicitly scoped.  The three
# historical assessments are intentionally part of all_event, rather than
# current event; therefore validate against all_event in both directions.
assert c.execute('select count(*) from all_event e left join event_assessment a using(event_id) where a.event_id is null').fetchone()[0]==0
human=c.execute('select event_id,decision_ids,decision,reviewer,authorized_scope from human_adjudication').fetchall()
if human:
    scope='P1 restricted EXTENDED admission only; no VERIFIED_CORE, Gold/G6 signature, structural release, chemical-graph release, training-set, or public A/B promotion'
    assert len(human)==11
    assert all(r['decision']=='APPROVE_RESTRICTED_EXTENDED_ADMISSION' and r['reviewer']=='啊涛' and r['authorized_scope']==scope for r in human)
    signed={r['event_id'] for r in human}
    p1={r['event_id'] for r in c.execute("select event_id from event where source_event_version='v1.0_P1_PRIMARY_PLANT_SOURCE'")}
    assert signed==p1
    assert c.execute("select count(*) from event where event_id in (select event_id from human_adjudication) and (release_collection!='EXTENDED' or experimental_support_g6!='false' or claim_support_g2!='false' or structure_released!='N')").fetchone()[0]==0
assert c.execute("select value from curation_metadata where key='status'").fetchone()[0]=='WORKING_NOT_FINAL_SUBMISSION_RELEASE'
result={'status':'PASS','checks':['2472 frozen candidate IDs retained; additional v1 rows permitted','Every frozen row and primary key preserved; appended rows do not fail frozen-subset verification','New A decisions require five supported evidence axes','Unreviewed candidates not assigned C or promoted from old tier','D and disputed rows absent from Verified Core','Unverified frozen graphs absent from verified-chemistry view','Every source decision links an available matching PDF hash','Prior AI notes cannot independently admit an Event','Append-only judgment ledger enforced','Scoped human approval is limited to the 11 P1 EXTENDED events and does not promote G6/Gold/core status'],'limitations':'Scientific judgments and document identity still require source reading; SI and full publication acceptance remain incomplete.'}
(ROOT/'data/curation/publication_v1/consistency_checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2));print(json.dumps(result,ensure_ascii=False,indent=2))
c.close();original.close()
