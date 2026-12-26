from source_decision_store import Store
s=Store()
with s.paper('22513258'):
 for fid in ['a468c15ca12fc24d7479fa85','8891e2653573beb8a2329346','3125c49a876742d1a970eaf4','be96920073a9699991b55d26']:
  if s.c.execute('select 1 from scientific_fact_current where fact_id=?',(fid,)).fetchone(): continue
  s.decide(fid,'22513258',{},'TRANSCRIPT_RESULT_TEXT_SUPPORTED_VISUAL_REVIEWED','Original PDF p4 Fig2 visually read: native Arabidopsis mutant leaf transcript abundance, normalized to TUBULIN and WT; n=3, SD. This is not catalytic-rate measurement. SI primers and genotype confirmation remain unread.',[('We measured the LUT1, LUT5, CHY1 and CHY2','xanthophylls is 28-fold.')])
 for fid in ['3011b4d2e0853e7ef0cbd4ca','6cd215a1118b2ba1c491bb3b']:
  if s.c.execute('select 1 from scientific_fact_current where fact_id=?',(fid,)).fetchone(): continue
  s.decide(fid,'22513258',{'kind':'GENETIC_CONTEXT'},'FUNCTIONAL_SUPPORT','Original PDF pp3-4 Table2 visually inspected: native Arabidopsis Columbia chy1chy2lut2lut5 leaf pigment pools vs WT/lut2/triple controls, LC-DAD-MS, n=4 SD; beta,beta-xanthophylls 33.9 vs 1.2 microgram/g FW. Supports inferred LUT1 beta-ring activity in altered substrate background; downstream neoxanthin/violaxanthin/antheraxanthin are pathway outputs, not single-enzyme products. No isolated enzyme assay or measured kinetics. SI S1/S2 genotype and Table S2 mass/standard evidence not yet read; no formal reaction admitted.',[('We analyzed by HPLC-DAD-MS','resulting in 28-fold higher levels of b-b-xanthophylls.')])
s.finish()
