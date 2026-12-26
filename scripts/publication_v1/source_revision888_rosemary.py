"""Explicit review of 27703160 observations; original figures separate variants, member numbers and units."""
from source_decision_store import Store
s=Store();D=s.decide;pm='27703160'
hfs=[('Identiﬁcation of HFSs.','(Supplementary Figs 6 and 7).')]
c20=[('C20 oxidation by CYP76AK6-8 leads to CA.','non-enzymatic (Supplementary Fig. 7).')]
side=[('To\ninvestigate\nwhether\nC20Ox','11-hydroxyferruginol as substrate.')]
table=[('Table 1 | Quantiﬁcation by NMR','The ratios product/miltiradiene or product/ferruginol were calculated with the molar concentrations.')]
mut=[('All reciprocal single mutations','by in vitro enzyme assays (Supplementary Figs 6 and 7).')]
clone=[('Isolation and cloning of genes.','CYP76AH1 was synthesized by Euroﬁns\nGenomics GmbH as a codon-optimized sequence for yeast expression.')]
D('a84d18c8390b4c10f0b82871',pm,dict(kind='ENGINEERED_CHIMERA_PATHWAY_COMPARISON',extracted_enzyme='CYP76AH22 N-terminal253aa / CYP76AH4 C-terminal243aa chimeric protein',extracted_construct='Chimera used because native CYP76AH4 N terminus could not be amplified; core-module coexpression'),'TESTED_CONSTRUCT_DIFFERS_FROM_NATIVE_MEMBER','Actual methods override shorthand AH4 in Results; do not admit a native full-length AH4 reaction from the chimera.',clone+hfs)
for fid in ['98cef27d8f04494297f2e820','41e518df1d1dd611f70e6734']:
 D(fid,pm,dict(kind='PATHWAY_COMBINATION',extracted_linkage='CM plus CYP76AH22 yields ferruginol and11-hydroxyferruginol; representative product purified from this yeast strain and NMR assigned.'),'FUNCTIONAL_SUPPORT','Keep the in-vivo coexpression observation distinct from separately referenced SI microsomal assays.',hfs+table,'B')
for fid in ['e51bbdfb3f117d06b4afdb25','1897c12dca280c2f4e7d9f12']:
 D(fid,pm,dict(kind='PATHWAY_COMBINATION',extracted_source_taxon='Individual native source not yet closed from inspected main text'),'MEMBER_SPECIFIC_SOURCE_AND_SI_PENDING','HFS group activity is reported; individual AH23/AH24 source and plotted profile require original sequence/SI verification. Do not inherit rosemary for every member.',hfs)
D('11f6b21984ff3b4622d7caa1',pm,dict(kind='PATHWAY_COMBINATION',extracted_polarity='POSITIVE_FERRUGINOL_PRODUCTION_WITH_TRACE_HYDROXYFERRUGINOL',extracted_result='WT CYP76AH1+CM produces ferruginol;11-hydroxyferruginol only in traces. This is not a negative abietatriene→ferruginol result.'),'FUNCTIONAL_SUPPORT','Separate the primary FS product from weak HFS side product and the triple-mutant experiment.',hfs+table,'B')
for fid in ['f116a8e4cf0dca0162e55d97','d0f4c312262ba6d4bdf04f86','adc0dd7f7545a1750d091680','7b95adaddd3d14ae82b2a0c5','b9fe4d26ea1817aabe701fe9']:
 D(fid,pm,dict(kind='PATHWAY_COMBINATION',extracted_linkage='C20Ox plus diterpene core module gives miltiradien-20-al; representative isolated product identified by NMR, member-specific chromatograms partly in SI.'),'FUNCTIONAL_SUPPORT','Original Fig3B/C and Results support C20 oxidation in heterologous modules. Do not claim separate NMR determinations or isolated substrate feeding for every member.',c20,'B')
for fid in ['fcfd47968de6564227087533','d2fa95b1e725b063aa892e71','36278ba85b637c49d560c2f1','84692f6e181672ad36e70751','4683fe8fdecd7ee63377bfce']:
 D(fid,pm,dict(kind='PATHWAY_COMBINATION',extracted_linkage='CM plus HFS/C20Ox forms carnosaldehyde and carnosic acid; carnosol can form nonenzymatically from the acid.'),'FUNCTIONAL_SUPPORT','Retain multigene pathway support and representative product identification; do not assign carnosol as a direct CYP product or imply independent aldehyde feeding.',c20,'B')
for fid in ['b34a59230c03a7f46bc4ace8','942a109cf5bca1340e8f6818','91530ec6adfdb2bf11dabc10']:
 D(fid,pm,dict(kind='PATHWAY_COMBINATION',extracted_linkage='CM plus FS and C20Ox produces pisiferal and pisiferic acid; intermediate feeding to each exact CYP is not established by these endpoint profiles.'),'FUNCTIONAL_SUPPORT','Original Fig3 FS/C20Ox positive profile differs from HFS/C20Ox; product absence in one module is not universal inactivity.',side,'B')
D('e62108fb2d98d7b950c6c65f',pm,dict(extracted_linkage='CYP76AK8 coupled with CYP76AH22 microsomes; decisive original SI Figs6/7.'),'DIRECT_ASSAY_TEXT_SUPPORTED_SI_PENDING','Actual coupled in-vitro claim is reported but original SI not inspected; main Fig3 representative C20Ox is CYP76AK6.',c20)
D('e87ceda5a99efce08d26ce75',pm,{},'DIRECT_ASSAY_TEXT_SUPPORTED_SI_PENDING','Preserve the explicitly coupled AH22/AK8 microsomal assay and do not substitute the Fig3 representative6 trace for it.',c20)
for fid in ['a06c881949d92c524d2587a3','d5d3241b4fd7bd27528ded13','bc665e00bbca76dc7af3427f']:
 D(fid,pm,dict(kind='NONENZYMATIC_PRODUCT_FORMATION',enzyme_type='NON_CYP',extracted_enzyme='',extracted_substrate='11-hydroxyferruginol',extracted_product='hydroxyferruginol quinone'),'NONENZYMATIC_OBSERVATION_RETAINED','Original storage/reanalysis shows spontaneous auto-oxidation. Do not create a CYP event for this quinone.',[('During NMR analysis, we noticed','spontaneously auto-oxidized to the corresponding quinone18.')])
D('132115add3bfb70053b02804',pm,dict(kind='NONENZYMATIC_PRODUCT_FORMATION',enzyme_type='NON_CYP',extracted_enzyme='',extracted_substrate='carnosic acid',extracted_product='carnosol'),'NONENZYMATIC_OBSERVATION_RETAINED','Carnosol formation is supported as nonenzymatic in the original control comparison; not a direct CYP76AK6 product.',c20)
D('494bc760524544215b79d4ec',pm,dict(kind='NONENZYMATIC_CONTROL_COMPARISON',extracted_polarity='NO_CYP_DEPENDENT_INCREASE_OF_CARNOSOL'),'NONENZYMATIC_OBSERVATION_RETAINED','No increased carnosol in single-CYP/empty-vector controls supports spontaneous conversion, not inactive C20Ox across substrates.',c20)
D('b6b854bf776e8d6d14ce586e',pm,dict(kind='PATHWAY_PRODUCT_PREFERENCE',extracted_polarity='NO_PISIFERAL_OR_PA_IN_HFS_C20OX_MODULE'),'CONDITIONAL_PATHWAY_OUTPUT_RETAINED','Absence of these side products in HFS/C20Ox coexpression is a pathway-preference observation; the FS/C20Ox comparison is positive.',side)
D('463a120fcecce9e76b812b04',pm,dict(kind='PATHWAY_PRODUCT_PREFERENCE',extracted_polarity='LOWER_FERRUGINOL_CONVERSION_NOT_TOTAL_NEGATIVE'),'FUNCTIONAL_SUPPORT','Inefficient ferruginol conversion is not absence of activity; lower product amounts remain observed.',side,'B')
D('2c3be5a9ef40b16439158bd8',pm,dict(kind='PATHWAY_COMBINATION',extracted_substrate='abietatriene generated from miltiradiene upstream; not direct CYP oxidation of miltiradiene'),'FUNCTIONAL_SUPPORT','Miltiradiene aromatization can occur spontaneously; Table1 product production is not an isolated miltiradiene substrate test.',table+[('The oxidation\nof\nmiltiradiene','exposure to ultraviolet irradiation13,14.')],'B')
for fid in ['9bd6ca21f2a09e5f72984b57','7097cb9840f24f91ee94c2d8','fe7946a5060c8c90281709f5','2b69cd2aae62fb7009ee7758']:
 D(fid,pm,dict(kind='ENGINEERED_VARIANT_PATHWAY_COMPARISON'),'FUNCTIONAL_SUPPORT','Preserve the exact named mutations and separate their profiles from native WT enzymes. In-vitro confirmation is referenced to SI, not fully rechecked here.',mut+table,'B')
D('a6bb0d5e5b2989b411e6e7e4',pm,dict(kind='MIXED_RECIPROCAL_MUTANT_SCREEN',extracted_enzyme='HFS117/118 substitutions and reciprocal FS117/118 substitutions (separate constructs)',extracted_polarity='CONSTRUCT_SPECIFIC_HFS_LOSS_AND_RECIPROCAL_FS_NON_GAIN'),'CONDITIONAL_MUTANT_SCREEN_RETAINED','Original paragraph compares loss of HFS oxidation and absence of reciprocal FS gain; do not attribute both observations to a single AH1 construct.',mut)
# Correct numeric units and enzyme membership against the visually inspected ORIGINAL Table1.
corrections={
 '7e2e902cee1d973405a4ed63':('CYP76AH22 with core module','11-hydroxyferruginol4.18±0.48 micromol/L; ratio to ferruginol18.17'),
 '71f7bbfd71792ca4af087f3a':('CYP76AH1 with core module','Ferruginol6.37±0.55 micromol/L'),
 '45f85d8afab7ba4c1fe06345':('CYP76AH22 plus CYP76AK8 with core module','Carnosic acid8.26±1.64 micromol/L; Table1 member is AK8'),
 'f09563ba0d094e26bee3d303':('CYP76AH22 alone with core module','11-hydroxyferruginol4.18±0.48 micromol/L; ratio to ferruginol18.17; no C20Ox in this Table1 row'),
 '209b0672d2646408847534ba':('CYP76AH22 plus CYP76AK8 with core module','Carnosic-acid quantified Table1 strain contains CYP76AK8, not AK6; precursor/intermediate pools below NMR detection'),
 '1ba6d1360f5ca5e1138fa993':('CYP76AH1 plus CYP76AK8 with core module','Pisiferal3.03±0.84 micromol/L; pisiferic acid1.82±0.75 micromol/L; Table1 member is AK8'),
 '8f7cc10e71b113f6742449c8':('CYP76AH1 plus CYP76AK8 with core module','Pisiferic acid1.82±0.75 micromol/L; low pathway endpoint does not prove independent pisiferal feeding'),
 'f54f176f48613f01991d7059':('CYP76AH22 plus CYP76AK8 with core module','Carnosic acid8.26±1.64 micromol/L; ratio to ferruginol21.18'),
 'f3a6b0bf9c536b9f622ab0b0':('CYP76AH1 D301E,N303S,V479F triple mutant with core module','11-hydroxyferruginol7.43±1.20 micromol/L; ratio to ferruginol18.12; mutant is AH1, not AH22')}
for fid,(enzyme,result) in corrections.items():
 D(fid,pm,dict(kind='PATHWAY_QUANTIFICATION',extracted_enzyme=enzyme,extracted_result=result,extracted_conditions='Original Table1 NMR concentrations normalized to cell density OD600; reported means and SD, n=3; not isolated-enzyme turnover rates'),'FUNCTIONAL_SUPPORT','Original PDF p4 Table1 visually inspected: micromol/L, exact construct rows and member AK8. PDF-derived m glyph is not millimol. Correct membership rather than transferring a yield to AK6.',table,'B')
for fid in ['04cf62d04e0b158a3963cca9','f07dd173700ba9255f380d71']:
 D(fid,pm,dict(kind='PATHWAY_QUANTIFICATION',extracted_conditions='Original Table1 NMR concentrations normalized to cell density OD600; means and SD, n=3'),'FUNCTIONAL_SUPPORT','Named combinations match original Table1. Retain observed coexpression yields, not independent single-substrate turnover constants.',table,'B')
# Noncatalytic context was read in its own section, rather than promoted by generic reaction words.
contexts={
 'f4ba04c96cd13752453cad36':hfs,
 '82eb71736a93c392fa3642c5':[('CYP genes from R. ofﬁcinalis','speciﬁcally in trichomes (Fig. 3a).')],
 '89116fada64719f41c6630b8':[('CYP genes from R. ofﬁcinalis','speciﬁcally in trichomes (Fig. 3a).')],
 'f48e6f32758f5fe1bbbd58fb':[('CYP genes from R. ofﬁcinalis','speciﬁcally in trichomes (Fig. 3a).')],
 '3e7bf08dbe342acc1c846780':[('CYP genes from R. ofﬁcinalis','speciﬁcally in trichomes (Fig. 3a).')],
 '47e104bfc29f035fa97e6b67':[('In vitro\ncharacterization of one of these enzymes','is the substrate14.')],
 'd783d5446aedc4e93aee80a0':[('Several cytochrome P450','enzymes are collectively called ferruginol synthases (FSs).')],
 '47f5690734fd58807dc9ede2':[('Figure 4 | Overview of the engineered CA pathway.','preferred substrate.')],
 '4e400a3cf3d3f573e4d9b099':[('Figure 4 | Overview of the engineered CA pathway.','preferred substrate.')],
 '903b92753846a1406e1d6483':[('Figure 4 | Overview of the engineered CA pathway.','preferred substrate.')],
 '89e60efe62dc68c63a7c7620':[('In this conﬁguration, the hydrogen atom','large to support oxidation (Supplementary Fig. 10c).')],
 '014d1823f1f523ade0bfe848':[('Altogether, our results point','HFS identiﬁed here24.')],
 '8c865fa1d79dd04ff19bd613':[('The HFSs (CYP76AH4, 22–24)','CYP76AK7.')],
 '691e64627d48a3cc19f77dbf':[('We note that almost identical genes','also lead to production of CA28.')],
 'cd2cb9aef75d9bbceb1b5d73':[('Quantitative real-time PCR analysis.','reference gene.')],
 '202fe64e60907a01928377b6':[('Quantitative real-time PCR analysis.','reference gene.')],
 '4bdbadd6addd662810da5dfa':[('Transient expression in N. benthamiana.','growth conditions for 5 days.')],
 'f6feb9646c2077a101fa6fcb':[('Site-directed mutagenesis.','cloned as described above in yeast expression vectors.')],
 '8ee1162b23f4d5151ea2d2dc':[('Site-directed mutagenesis.','cloned as described above in yeast expression vectors.')],
 '2a7db48129cd4fec94a47a00':[('Site-directed mutagenesis.','cloned as described above in yeast expression vectors.')],
 '2872a61e08e7e88739b957c8':clone}
for fid,anchors in contexts.items():
 D(fid,pm,{},'CONTEXT_RETAINED','Retain expression, cloning/method, model, pathway summary or prior-study context as such; no independent new CYP reaction or experimental structure inferred.',anchors)
D('da8430f888d091729d233da2',pm,dict(kind='NONENZYMATIC_PRODUCT_FORMATION',enzyme_type='NON_CYP'),'NONENZYMATIC_OBSERVATION_RETAINED','Spontaneous miltiradiene→abietatriene belongs to the nonenzymatic context, not a CYP reaction.',[('The oxidation\nof\nmiltiradiene','exposure to ultraviolet irradiation13,14.')])
s.finish()
