from source_decision_store import Store
s=Store()
with s.paper('19383676'):
 s.decide('28575cbb74d8639f23479f8e','19383676',dict(extracted_enzyme='CYP619C3',extracted_result='CYP619C3 converts m-cresol to m-hydroxybenzyl alcohol; discussion collective product summary does not assign this reaction to CYP619C2.'),'MEMBER_ASSIGNMENT_CORRECTED','Original PDF pp1742–1744 and Fig5(i,b) assign methyl hydroxylation to CYP619C3. Collective discussion summary was incorrectly bound to CYP619C2. Fungal source NRRL1980; not a plant CYP admission.',[('conversion of m-cresol to both the hydroxylated products','alcohol (Murphy et al., 1974), has been confirmed.')])
 for fid in ['c25138679847aa7b4aa96b83','4637dcf20c3833693800634f']:
  s.decide(fid,'19383676',dict(extracted_product='toluquinol (chromatographic assignment; independent spectral confirmation not reported in Results)'),'PRODUCT_IDENTITY_UNRESOLVED','PDF p1742 limits identification to shared chromatographic features; Fig5(iii) visually inspected. Do not transfer authentic-standard UV/MS identification of gentisyl alcohol to this product.',[('When m-','toluquinol.')])
s.finish()
