import re
PAPER_TYPES=['DIRECT_CYP_CATALYSIS','ENGINEERED_P450','CYP_WHOLE_CELL','CYP_DEGRADATION_CANDIDATE','CYP_GENETIC_PATHWAY','CYP_REGULATION','NON_CYP','IDENTITY_HOLD']
ASSAYS=['PURIFIED_ENZYME','RECONSTITUTED','MICROSOME','WHOLE_CELL','IN_VIVO','PATHWAY_RECONSTRUCTION','GENETIC_PERTURBATION','EXPRESSION_ONLY','UNKNOWN']
OUTCOMES=['POSITIVE','NEGATIVE','WEAK_ACTIVITY','NOT_DETECTED','CONFLICTING','NOT_TESTED']
ATTRIBUTIONS=['SINGLE_ENZYME','MULTI_ENZYME','PATHWAY_LEVEL','NON_ENZYMATIC','UNRESOLVED']
def layers(fact,validated):
 fields=validated['fields'];v=lambda k:fields.get(k,{}).get('value','')
 text=' '.join(v(k) for k in ['conditions','assay_system','construct','linkage','result']).lower()
 kinds=fact.get('kind','');typ=fact.get('enzyme_type','UNKNOWN')
 assay='UNKNOWN'
 for pat,name in [(r'microsom','MICROSOME'),(r'purified|isolated enzyme','PURIFIED_ENZYME'),(r'reconstitut','RECONSTITUTED'),(r'whole.cell|fed to|feeding|in vivo yeast','WHOLE_CELL'),(r'pathway|co.integrat|co.express','PATHWAY_RECONSTRUCTION'),(r'overexpress|knockout|rnai|antisense','GENETIC_PERTURBATION'),(r'expression|qpcr','EXPRESSION_ONLY')]:
  if re.search(pat,text):assay=name;break
 outcome={'CATALYTIC_POSITIVE':'POSITIVE','CATALYTIC_NEGATIVE':'NEGATIVE','TENTATIVE_PRODUCT':'CONFLICTING'}.get(kinds,'NOT_TESTED')
 if re.search(r'not detected|undetect|no peak',v('result'),re.I):outcome='NOT_DETECTED'
 elif re.search(r'weak activity|trace amount|low conversion',v('result'),re.I):outcome='WEAK_ACTIVITY'
 attribution='UNRESOLVED'
 if kinds=='NONENZYMATIC_OR_HOST':attribution='NON_ENZYMATIC'
 elif kinds=='PATHWAY_COMBINATION':attribution='MULTI_ENZYME'
 elif assay in ['PATHWAY_RECONSTRUCTION','GENETIC_PERTURBATION']:attribution='PATHWAY_LEVEL'
 elif typ=='CYP' and validated['ESP_linkage_bound']:attribution='SINGLE_ENZYME'
 # Engineered fusion can be catalytically tested, but its CYP domain cannot inherit the net step.
 direct=validated['local_integrity_pass'] and validated['ESP_linkage_bound'] and outcome in ['POSITIVE','WEAK_ACTIVITY'] and assay in ['PURIFIED_ENZYME','MICROSOME','RECONSTITUTED','WHOLE_CELL'] and attribution not in ['NON_ENZYMATIC','MULTI_ENZYME','PATHWAY_LEVEL'] and typ in ['CYP','FUSION_CYP_OTHER']
 if re.search(r'implicated|unidentified|transformation system|candidate',v('enzyme'),re.I):direct=False
 return {'assay_type':assay,'outcome':outcome,'reaction_attribution':attribution,'direct_experiment_candidate':direct,'enzyme_type':typ,'experimental_identity':(v('strain'),v('construct'),assay,v('conditions'))}
def classify(scope,observations):
 positive=[x for x in observations if x['direct_experiment_candidate']]
 if positive:
  if any(x['enzyme_type']=='FUSION_CYP_OTHER' for x in positive):return 'ENGINEERED_P450'
  if all(x['assay_type']=='WHOLE_CELL' for x in positive):return 'CYP_WHOLE_CELL'
  return 'DIRECT_CYP_CATALYSIS'
 # Provisional metadata route only. No false claim of negative activity.
 return {'NON_CYP':'NON_CYP','EXPRESSION_CONTEXT':'CYP_REGULATION','INTERACTION_CONTEXT':'CYP_REGULATION','PATHWAY_ENGINEERING':'CYP_GENETIC_PATHWAY'}.get(scope,'IDENTITY_HOLD')
def experiments_conflict(a,b):
 # Different assays, constructs, strains or conditions do not negate each other.
 return a['experimental_identity']==b['experimental_identity'] and {a['outcome'],b['outcome']}=={'POSITIVE','NEGATIVE'}

def screening_candidate(fact,validated):
 """Stage A: high-recall experiment screening; no requirement of closed ESP/chemistry."""
 v=lambda k:validated['fields'].get(k,{}).get('value','')
 name=v('enzyme');typ=fact.get('enzyme_type','UNKNOWN');kind=fact.get('kind','')
 if typ not in ['CYP','FUSION_CYP_OTHER'] or not name:return {'candidate':False,'reason':'MEMBER_TYPE_OR_NAME_UNKNOWN'}
 if re.search(r'implicated|unidentified|transformation system|candidate|CYP450s?$',name,re.I):return {'candidate':False,'reason':'NO_SPECIFIC_MEMBER'}
 interpreted=' '.join(v(k) for k in ['conditions','assay_system','construct','linkage','result'])
 # Keep source paragraphs distinct in stored evidence; joining here is search-only, never original_quote.
 raw=[q['original_quote'] for q in validated['quotes'] if q['field'] in ['conditions','assay_system','construct','linkage','result','enzyme']]
 assay=re.search(r'purified|isolated protein|in vitro|microsom|incubat|reconstitut|whole.cell|feeding|fed with|fed to|substrate conversion|biocatalytic|reaction mixture|enzymatic assay|infiltrat|transient expression',interpreted+' '+' '.join(raw),re.I)
 if kind in ['CATALYTIC_POSITIVE','CATALYTIC_NEGATIVE'] and assay:return {'candidate':True,'reason':'MEMBER_SPECIFIC_ASSAY_SIGNAL_ESP_MAY_BE_INCOMPLETE','positive_or_negative_assay':True}
 if kind=='PATHWAY_COMBINATION' and re.search(r'CYP\d',name,re.I) and re.search(r'co.integrat|co.express|reconstruct|strain|ferment',interpreted,re.I):return {'candidate':True,'reason':'ENGINEERED_PATHWAY_EXPERIMENT_NOT_SINGLE_ENZYME','pathway_only':True}
 return {'candidate':False,'reason':'NO_CREDIBLE_ASSAY_SIGNAL_IN_BOUND_SOURCE'}

def classify_screening(scope,facts_and_validation,study_title=''):
 candidates=[(f,screening_candidate(f,v)) for f,v in facts_and_validation]
 detected=[(f,r) for f,r in candidates if r['candidate']]
 labels=set()
 supporting_redox_control=bool(re.search(r'reductase',study_title,re.I))
 for f,r in detected:
  if r.get('pathway_only') or f.get('enzyme_type')=='FUSION_CYP_OTHER':labels.add('ENGINEERED_P450')
  else:labels.add('DIRECT_CYP_CATALYSIS')
 if any(f.get('kind')=='GENETIC_CONTEXT' for f,v in facts_and_validation):labels.add('CYP_GENETIC_PATHWAY')
 if any(f.get('kind') in ['EXPRESSION_CONTEXT','INTERACTION_CONTEXT'] for f,v in facts_and_validation):labels.add('CYP_REGULATION')
 if not labels:labels.add('IDENTITY_HOLD')
 if supporting_redox_control:labels.add('NON_CYP')
 return {'paper_labels':sorted(labels),'catalytic_screen_positive':bool(detected) and not supporting_redox_control,'supporting_P450_assay_in_redox_partner_study':supporting_redox_control and bool(detected),'candidate_signatures':[f.get('signature','') for f,r in detected],'event_admission':'HOLD_UNTIL_STAGE_C','scope':'SCREENING_NOT_EVENT_APPROVAL'}
