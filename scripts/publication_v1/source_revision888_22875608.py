from source_decision_store import Store
s=Store()
with s.paper('22875608'):
 for fid in ['6c6927b5261682ba36c93382','78c9b61c004519f14563d904','7961204200dec9731d697d31','a52c9d991bad9c260e3632d4','5f17dbd8852ce55465ba5b8e']:
  if s.c.execute('select 1 from scientific_fact_current where fact_id=?',(fid,)).fetchone():continue
  s.decide(fid,'22875608',{'extracted_conditions':'10 µM MeJA; adventitious roots; 0, 12, 24, 48, 72 h; RT-PCR normalized to beta-actin; mean ± SE, three independent experiments each in triplicate'},'TRANSCRIPT_RESULT_TEXT_SUPPORTED_VISUAL_REVIEWED','Original PDF p5 Fig4 actually visually read. Printed concentration is 10 µM, whereas extracted markdown corrupts micro to m (10 mM); correct by original figure. Native Panax ginseng transcript response is not catalysis. Figure shows 72 h also; Results text lists only 12/24/48 h. CYP716A47 strongest signal at 12/24 h; no measured catalytic rate. SI and other figures not reviewed in this partial pass.',[('Fig. 4 RT–PCR analysis','in control roots.')])
s.finish()
