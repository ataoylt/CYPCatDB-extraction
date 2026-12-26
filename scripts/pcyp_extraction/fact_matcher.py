FIELDS=['document','enzyme','construct','substrate','direct_product','directness','assay','polarity','linkage','verbatim_support']
def verdict(assessment):
 states=[assessment.get(k,'UNKNOWN') for k in FIELDS]
 if 'FAIL' in states:return 'MISMATCH'
 if any(str(x).startswith('UNKNOWN_SI') for x in states):return 'UNRESOLVED'
 if all(x=='PASS' for x in states):return 'MATCH'
 if any(x=='PASS' for x in states):return 'PARTIAL'
 return 'UNRESOLVED'
def one_to_one(pair_assessments):
 # The field assessments must come from evidence-based semantic review, never ID intersection.
 proposed=[dict(p,decision=verdict(p.get('field_assessment',{}))) for p in pair_assessments]
 gc={};pc={}
 for p in proposed:
  if p['decision']=='MATCH':
   gc[p['gold_id']]=gc.get(p['gold_id'],0)+1;pc[p['prediction_id']]=pc.get(p['prediction_id'],0)+1
 for p in proposed:
  if p['decision']=='MATCH' and (gc[p['gold_id']]!=1 or pc[p['prediction_id']]!=1):
   p['decision']='UNRESOLVED';p['reason']='NON_UNIQUE_ONE_TO_ONE_ASSIGNMENT'
 return proposed
