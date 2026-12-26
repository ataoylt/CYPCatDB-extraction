import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from pcyp_extraction.fact_matcher import verdict,one_to_one,FIELDS
from pcyp_extraction.paper_classifier import experiments_conflict
from pcyp_extraction.acceptance_gate import evaluate
class ScientificGuards(unittest.TestCase):
 def test_shared_ID_is_not_match(self):self.assertEqual(verdict({'shared_evidence':'PASS'}),'UNRESOLVED')
 def test_wrong_product_cannot_be_compensated(self):
  x={k:'PASS' for k in FIELDS};x['direct_product']='FAIL';self.assertEqual(verdict(x),'MISMATCH')
 def test_unknown_structure_is_not_match(self):
  x={k:'PASS' for k in FIELDS};x['direct_product']='UNKNOWN';self.assertEqual(verdict(x),'PARTIAL')
 def test_one_to_one_ambiguity_held(self):
  x={k:'PASS' for k in FIELDS};rs=one_to_one([{'gold_id':'G','prediction_id':'A','field_assessment':x},{'gold_id':'G','prediction_id':'B','field_assessment':x}]);self.assertTrue(all(r['decision']=='UNRESOLVED' for r in rs))
 def test_different_assays_not_conflict(self):
  self.assertFalse(experiments_conflict({'experimental_identity':('cell',),'outcome':'POSITIVE'},{'experimental_identity':('microsome',),'outcome':'NEGATIVE'}))
 def test_simulated_cost_and_missing_gold_cannot_release(self):
  self.assertFalse(evaluate({'precision':1,'recall':1},{'precision':None,'recall':None},None,1,1,None)['allow_full888'])
if __name__=='__main__':unittest.main()

class CandidateNotAdmission(unittest.TestCase):
 def test_multi_label_direct_and_genetic_coexist(self):
  from pcyp_extraction.paper_classifier import classify_screening
  v={'fields':{'enzyme':{'value':'CYP71A1'},'conditions':{'value':'purified enzyme incubated with substrate'}},'quotes':[]}
  r=classify_screening('EXPRESSION_CONTEXT',[({'kind':'CATALYTIC_POSITIVE','enzyme_type':'CYP','signature':'S'},v),({'kind':'GENETIC_CONTEXT','enzyme_type':'CYP'},v)])
  self.assertTrue(r['catalytic_screen_positive']);self.assertIn('CYP_GENETIC_PATHWAY',r['paper_labels']);self.assertEqual(r['event_admission'],'HOLD_UNTIL_STAGE_C')
 def test_candidate_does_not_require_closed_ESP(self):
  from pcyp_extraction.paper_classifier import screening_candidate
  v={'fields':{'enzyme':{'value':'PikC'},'conditions':{'value':'purified enzyme assay'}},'quotes':[]}
  self.assertTrue(screening_candidate({'kind':'CATALYTIC_POSITIVE','enzyme_type':'CYP'},v)['candidate'])
