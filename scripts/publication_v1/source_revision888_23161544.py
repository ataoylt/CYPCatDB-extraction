from source_decision_store import Store
s=Store()
with s.paper('23161544'):
 for fid in ['58946d2cc4f2a16886506c92','101fd90f7ee62cabb483b9ae']:
  if s.c.execute('select 1 from scientific_fact_current where fact_id=?',(fid,)).fetchone():continue
  s.decide(fid,'23161544',{'extracted_substrate':'(+)-pinoresinol (6a) and (+)-piperitol (37a)'},'CONDITION_SPECIFIC_NEGATIVE','Original PDF p475 first paragraph read and page rendered/visually inspected: CYP81B57 showed no detected activity under the reported assays; data not shown. Correct erroneous negative optical signs to positive as printed. This is assay-specific negative evidence, not proof of universal inactivity; no Event admitted. SI Tables S1/S2 and Figs S1–S3 not read; publisher legacy SI HTTPS curl failed with error 6 Could not resolve host www.jbc.org. Full construct and SI remain pending.',[('The first candidate evaluated was the homolog','(data not shown).')])
s.finish()
