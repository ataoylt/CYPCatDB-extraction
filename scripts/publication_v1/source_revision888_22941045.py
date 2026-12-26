from source_decision_store import Store
s=Store()
with s.paper('22941045'):
 rows=s.c.execute("select * from ai_fact_candidate where document_key='PMID:22941045'").fetchall()
 for r in rows:
  if s.c.execute('select 1 from scientific_fact_current where fact_id=?',(r['fact_id'],)).fetchone():continue
  changes={};state='LITERATURE_ASSOCIATION';anchors=[('Peroxidases and globins can catalyze','unknown; it is unclear whether nitration is anything more than an adventitious side reaction.')]
  reason='Original manuscript PDF pp1–8 text read; Fig2 p7 rendered and visually inspected. This observation is cited background, not an experiment performed here. No plant CYP Event admitted.'
  if r['kind']=='CATALYTIC_POSITIVE':
   state='NON_PLANT_CYP_ASSAY_SI_PENDING';changes={'extracted_source_taxon':'Streptomyces scabies 87-22','extracted_expression_host':'Escherichia coli','extracted_construct':'N-terminal His6-tagged TxtE; full construct sequence pending SI','extracted_conditions':'spinach Fd/Fr, NADPH, DEANO; air, room temperature, 90 min; boiled TxtE negative control'}
   anchors=[('To directly examine the role of TxtE','not detected in the enzymatic reaction.')]
   reason='Bacterial TxtE purified assay; S. turgidiscabies overproduction failed, measured ortholog is S. scabies 87-22. Fig2a visually confirms product peak versus boiled control; Fig2b isotope spectra read. Product 4-position supported in text by synthetic DL standard, MS/MS and aromatic 1H NMR, but actual SI Figs6–10 not acquired/read; absolute stereochemistry and full construct remain bounded. No plant CYP Event. SI Nature legacy URL returned HTML HTTP200, actual publisher static-content URL curl failed without file; full SI and assay replicates pending.'
  elif r['kind']=='GENETIC_CONTEXT':
   state='CONTEXT_RETAINED';anchors=[('To determine if TxtE is required','(Fig. 1b)5.')];reason='S. turgidiscabies Car8 deletion/complementation and precursor rescue are pathway genetic support, with polar effect on txtD, not purified S. turgidiscabies catalysis. Table1 text reports mean±SD n=6; table image not inspected. SI Table1 pending.'
  elif r['fact_id']=='22de5c4596f4dfbc2782b416':anchors=[('The txtD gene within this gene cluster','biosynthesis of L-4-nitrotryptophan remains to be elucidated.')]
  elif r['kind']=='OTHER_CONTEXT':state='CONTEXT_RETAINED';anchors=[('TxtE may prove to be a useful nitration biocatalyst,','lacks regioselectivity17-19.')];reason='Prospective application statement, not measured conversion or catalytic scope.'
  s.decide(r['fact_id'],'22941045',changes,state,reason,anchors)
s.finish()
