"""Experimental evidence gate over cached facts, no PMID exceptions and no admission."""
import re
def classify(scope,facts):
 supporting=[]
 for f in facts:
  if f.get('kind')!='CATALYTIC_POSITIVE' or f.get('enzyme_type') not in ['CYP','FUSION_CYP_OTHER']:continue
  if f.get('machine_status')!='AI_TEXT_BOUND_CANDIDATE':continue
  fs=f.get('f',{})
  def v(k):
   x=fs.get(k,[]);return x[0] if isinstance(x,list) and x else ''
  if not all(v(k) for k in ['enzyme','substrate','product','linkage']):continue
  if re.search(r'transformation system|CYP450 implicated|unidentified|candidate|unspecified',v('enzyme'),re.I):continue
  proof=f.get('field_evidence',{})
  if not all(proof.get(k) for k in ['enzyme','substrate','product','linkage']):continue
  # Paper-level detection does not certify direct product, construct or specific reaction.
  supporting.append(f['signature'])
 if supporting:return 'P450_EXPERIMENT_DETECTED',supporting
 return 'NO_CACHED_EXPERIMENT_CONFIRMED_REQUIRES_REVIEW',[]
