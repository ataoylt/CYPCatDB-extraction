import importlib.util, unittest, tempfile, json
from pathlib import Path
spec=importlib.util.spec_from_file_location('eb',Path(__file__).resolve().parents[1]/'scripts/evidence_bound_extractor.py');eb=importlib.util.module_from_spec(spec);spec.loader.exec_module(eb)
class EvidenceBoundRegression(unittest.TestCase):
 def test_exact_partition_and_dynamic_chunks(self):
  raw=('alpha\n\nbeta\n'*1500)+'±\ufb01\x02END';ss=eb.segments(raw,500)
  self.assertEqual(''.join(s['text'] for s in ss),raw)
  self.assertEqual([s['id'] for c in eb.chunks(ss,1200) for s in c],[s['id'] for s in ss])
  for s in ss:self.assertEqual(raw[s['start']:s['end']],s['text'])
 def test_evidence_ids_not_free_quotes(self):
  f={'kind':'CATALYTIC_POSITIVE','enzyme_type':'CYP','fields':{'enzyme':{'v':'CYP1','e':['P1']}}}
  self.assertEqual(eb.bound_fields(f,{'P1'}),[])
  self.assertTrue(eb.bound_fields(f,{'P2'}));f['fields']['enzyme']['e']=[];self.assertTrue(eb.bound_fields(f,{'P1'}))
 def test_non_CYP_never_core(self):
  self.assertEqual(eb.route({'enzyme_type':'NON_CYP','kind':'CATALYTIC_POSITIVE'}),'NON_CYP_CONTEXT')
 def test_interaction_and_expression_not_catalytic(self):
  for k in ['INTERACTION_CONTEXT','EXPRESSION_CONTEXT','METHOD_ONLY','PRIOR_CITED']:
   self.assertNotEqual(eb.route({'enzyme_type':'CYP','kind':k}),'CYP_EVENT_OR_EXISTING_CLAIM_DEDUP_REQUIRED')
 def test_distinct_strains_not_deduplicated(self):
  a={'kind':'CATALYTIC_POSITIVE','enzyme_type':'CYP','fields':{'strain':{'v':'AP','e':['P1']}}};b={'kind':'CATALYTIC_POSITIVE','enzyme_type':'CYP','fields':{'strain':{'v':'PTA','e':['P1']}}}
  self.assertNotEqual(eb.experiment_signature(a),eb.experiment_signature(b))
 def test_negative_is_conditional(self):
  self.assertEqual(eb.route({'enzyme_type':'CYP','kind':'CATALYTIC_NEGATIVE'}),'CONDITION_SPECIFIC_NEGATIVE_NOT_GLOBAL_INACTIVITY')
 def test_fusion_not_single_domain(self):
  self.assertEqual(eb.route({'enzyme_type':'FUSION_CYP_OTHER','kind':'CATALYTIC_POSITIVE'}),'IDENTITY_OR_DOMAIN_HOLD')
class ExtractionControlTests(unittest.TestCase):
 def test_truncated_chunk_splits_without_marking_partial_complete(self):
  class FakeAPI:
   def __init__(self):self.truncated=False
   def call(self,folder,stage,system,payload):
    if stage=='classify':return {'paper_class':'UNCERTAIN','evidence_ids':[payload['evidence'][0]['id']]}
    if stage=='extract':
     if not self.truncated:self.truncated=True;raise eb.Truncated('synthetic truncation')
     return {'facts':[],'coverage':{'core_ids':[x['id'] for x in payload['CORE']],'no_fact_ids':[]}}
    raise AssertionError(stage)
  with tempfile.TemporaryDirectory() as td:
   root=Path(td);src=root/'paper.md';src.write_text(('paragraph text. '*80+'\n\n')*8)
   folder=root/'case';key='TEST:1';slug=eb.digest(key)[:16]
   ev={'document_key':key,'path':str(src),'source_sha256':eb.digest(src.read_bytes()),'segments':eb.segments(src.read_text()),'chars':len(src.read_text())}
   eb.put(folder/'evidence'/f'{slug}.json',ev);api=FakeAPI();eb.run_doc(api,folder,{'document_key':key,'title':'test'})
   result=eb.read(folder/'documents'/f'{slug}.json')
   self.assertTrue(api.truncated);self.assertTrue(result['complete']);self.assertEqual(len(result['covered_segments']),len(ev['segments']));self.assertEqual(result['errors'],[])
class CoverageRepairTests(unittest.TestCase):
 def test_missing_coverage_has_one_explicit_repair(self):
  class FakeAPI:
   def __init__(self):self.repairs=0
   def call(self,folder,stage,system,payload):
    if stage=='classify':return {'paper_class':'UNCERTAIN','evidence_ids':[payload['evidence'][0]['id']]}
    if stage=='extract':return {'facts':[],'coverage':{}}
    if stage=='extract_coverage_repair':
     self.repairs+=1;return {'facts':[],'coverage':{'core_ids':payload['required_core_ids'],'no_fact_ids':[]}}
    raise AssertionError(stage)
  with tempfile.TemporaryDirectory() as td:
   root=Path(td);src=root/'p.md';src.write_text('Plain front matter and blank observation context.\n'*30)
   folder=root/'case';key='TEST:COVERAGE';slug=eb.digest(key)[:16]
   eb.put(folder/'evidence'/f'{slug}.json',{'document_key':key,'path':str(src),'source_sha256':eb.digest(src.read_bytes()),'segments':eb.segments(src.read_text()),'chars':len(src.read_text())})
   api=FakeAPI();eb.run_doc(api,folder,{'document_key':key,'title':'test'})
   result=eb.read(folder/'documents'/f'{slug}.json');self.assertTrue(result['complete']);self.assertEqual(api.repairs,1);self.assertEqual(result['facts'],[])
if __name__=='__main__':unittest.main()
