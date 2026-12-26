import unittest,importlib.util,tempfile,hashlib
from pathlib import Path
S=Path(__file__).resolve().parents[1]/'scripts/run_final35_extraction.py'
spec=importlib.util.spec_from_file_location('f35',S);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
class VerbatimTests(unittest.TestCase):
 def test_model_quote_is_forbidden(self):
  f={'kind':'CATALYTIC_POSITIVE','enzyme_type':'CYP','f':{},'original_quote':'AI-made'}
  self.assertIn('MODEL_QUOTE_GENERATION_FORBIDDEN',m.validate(f,set()))
 def test_each_field_needs_its_own_ids(self):
  f={'kind':'CATALYTIC_POSITIVE','enzyme_type':'CYP','f':{'enzyme':['CYP1',['P1']],'substrate':['A',[]]}}
  self.assertIn('UNBOUND:substrate',m.validate(f,{'P1'}))
 def test_quote_is_source_span_and_interpretation_separate(self):
  with tempfile.TemporaryDirectory() as td:
   p=Path(td)/'raw.md';p.write_text('Original: the latter gave A.\n±\x02END')
   raw=p.read_text();s={'source_path':str(p),'source_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'start':10,'end':len(raw)-3,'text':raw[10:-3],'original_language':'en_UNVERIFIED_LANGUAGE_HEURISTIC','source_pmid_doi':{'pmid':'1','doi':''},'primary_original_file_path':'','primary_original_file_sha256':'','section':'Results','page_number':None,'page_number_basis':'UNKNOWN_DO_NOT_INFER','id':'P1','figure_table_id':'','text_origin':'PDF_DERIVED_MARKDOWN'}
   r=m.quote({},'strain','PTA',s)
   self.assertEqual(r['original_quote'],raw[10:-3]);self.assertNotIn('PTA',r['original_quote']);self.assertEqual(r['curator_interpretation'],'PTA');self.assertEqual(r['original_visual_verification'],'PENDING')
 def test_source_mismatch_is_rejected(self):
  with tempfile.TemporaryDirectory() as td:
   p=Path(td)/'raw';p.write_text('actual')
   with self.assertRaises(ValueError):m.quote({},'enzyme','CYP1',{'source_path':str(p),'start':0,'end':6,'text':'invent','source_sha256':'bad'})
 def test_no_nonCYP_core_routing(self):
  self.assertEqual(m.eb.route({'kind':'CATALYTIC_POSITIVE','enzyme_type':'NON_CYP'}),'NON_CYP_CONTEXT')
if __name__=='__main__':unittest.main()
