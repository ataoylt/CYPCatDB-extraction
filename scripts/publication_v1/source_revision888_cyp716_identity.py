"""26801524: full native CDS correction and tentative products remain separate."""
from source_decision_store import Store
s=Store();D=s.decide
D('99fc5a3b8ecda5108c89c0d7','26801524',dict(extracted_construct='Reported native full-length cDNA spans two misannotated genome fragments At5g36140/At5g36130; sequenced LC106013,473aa. This is not evidence of an engineered fusion between two independently functional CYP enzymes.',extracted_result='Recovered complete native CYP716A2 cDNA; naming follows this paper. CYP716A1 NM_123002.1 is477aa; authors explicitly note reversed external naming annotations.'),'METHOD_CONTEXT_RETAINED','Do not use truncated318aa/140aa annotation fragments as full tested enzymes or call the recovered native transcript an artificial chimera. Exact independently replayed CDS remains pending.',[('superfamily protein (At5g36130) is located','we decided to use CYP716A1 and')])
acid=[('Betulin (12) was detected in both','However, betulinic acid (13) was not detected in either\nstrain.')]
for fid in ['cd8f124d6c9bd056627d9b6c','b6ae9068c6e9a6ab88ba3528']:
 D(fid,'26801524',dict(extracted_polarity='BETULINIC_ACID_NOT_DETECTED_IN_TESTED_COEXPRESSION'),'CONDITIONAL_NEGATIVE_RETAINED','Both respective LUS/CYP716A strains lack detected betulinic acid; this does not negate the observed positive betulin product or prove all-condition inactivity.',acid)
for fid in ['1dcbdf053f53513263933c06','0b67b126b1b84de3887b749f']:
 D(fid,'26801524',dict(extracted_result='Betulin detected in the respective LUS/CYP716A yeast strain; betulinic acid not detected. Unknown neighboring peaks must not be assigned as acid solely by retention similarity.'),'DIRECT_ASSAY_TEXT_SUPPORTED_VISUAL_PENDING','Main text explicitly separates positive betulin from absent acid. Original Fig2C and authentic-standard spectra still require visual inspection for this fact source pass; no full structural/Gold admission.',acid)
beta=[('In bAS/CYP716A1 co-expressing yeast','be 22a-hydroxy-b-amyrin.')]
for fid in ['bda4177eae4af936a33b9188','deb1c1a44c7401a268cbdaa9','8a195128853315107f2f399e']:
 D(fid,'26801524',dict(kind='TENTATIVE_PRODUCT',extracted_polarity='MASS_BASED_ASSIGNMENT_NOT_FULL_ISOMER_CERTIFICATION'),'PRODUCT_IDENTITY_UNRESOLVED','Peak9 assignment uses fragmentation resemblance; peak10 is explicitly predicted using m/z216 plus analogy to alpha-amyrin. NMR of alpha-amyrin product4 must not certify beta-amyrin products9/10 or exact stereochemistry.',beta)
s.finish()
