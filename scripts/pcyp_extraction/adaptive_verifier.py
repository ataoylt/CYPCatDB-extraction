import re
def risk(fact,validated,paper_member_count=1):
 reasons=[]
 text=' '.join(x['value'] for x in validated['fields'].values())
 if paper_member_count>1:reasons.append('MULTIPLE_CYP_MEMBERS')
 if fact.get('kind') in ['CATALYTIC_POSITIVE','CATALYTIC_NEGATIVE','TENTATIVE_PRODUCT','PATHWAY_COMBINATION','NONENZYMATIC_OR_HOST']:reasons.append('CATALYTIC_POLARITY_OR_ATTRIBUTION')
 if fact.get('enzyme_type') in ['FUSION_CYP_OTHER','UNKNOWN']:reasons.append('DOMAIN_OR_MEMBER_UNRESOLVED')
 if fact.get('ambiguities') or validated['local_errors']:reasons.append('AMBIGUOUS_OR_INVALID_LOCAL_BINDING')
 for p,r in [(r'spontaneous|non.enzym|dehydrat|multi.step','DIRECT_VS_DOWNSTREAM'),(r'compound \d|product \d|substrate \d','NUMBERED_STRUCTURE_REQUIRES_SI'),(r'microsom.*(?:in vivo|whole.cell)|whole.cell.*microsom','ASSAY_TYPES_MUST_REMAIN_SEPARATE'),(r'overexpress|knockout|metabolite level','GENETIC_NOT_DIRECT')]:
  if re.search(p,text,re.I):reasons.append(r)
 return {'requires_AI_semantic_review':bool(reasons),'risk_reasons':reasons,'local_only_if_no_risk':'INTEGRITY_CHECK_NOT_SCIENTIFIC_APPROVAL'}
def group_key(document,validated,layer):
 v=lambda k:validated['fields'].get(k,{}).get('value','')
 # Unknown identities never merge experiments solely because their empty strings match.
 return (document,v('enzyme'),v('strain'),v('construct'),layer['assay_type'],v('substrate'),v('conditions'))
