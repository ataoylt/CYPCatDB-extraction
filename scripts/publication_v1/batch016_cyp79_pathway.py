"""32117393: CYP79 inference via multi-enzyme GLS endpoints, not direct GLS catalysis."""
from workdb import connect,record,reading,ROOT,digest
from source_decision_store import Store
pm='32117393';s=Store();c=s.c
core=s.span(pm,'GLS Production by Co-Expression of','aliphatic core pathway.')
chain=s.span(pm,'As chain elongation of isoleucine was not detected','that the in vivo activity of CYP79C2 depends on the presence or')
method=s.span(pm,'All constructs were separately transformed into Agrobacterium','the presence of the constructs in the strain.')
rows=c.execute("select e.* from event e join paper_event p using(event_id) where paper_id='PMID:32117393'").fetchall();c.close();assert len(rows)==15
for r in rows:
 inferred=r['substrate_name'] in ['homoleucine','dihomoleucine'];trace=r['substrate_name']=='dihomomethionine'
 grade=None if inferred or trace else 'B'
 axes=['SUPPORTED','SUPPORTED','INFERRED_CHAIN_PRECURSOR' if inferred else 'SUPPORTED','TRACE_ENDPOINT_ONLY' if trace else 'INFERRED_ISOMER_IDENTITY' if inferred else 'SUPPORTED','MULTIENZYME_PATHWAY_SUPPORT']
 finding='CYP79C1/C2 from Arabidopsis are coexpressed with multiple glucosinolate-core enzymes in N.benthamiana. Measured products are final pathway glucosinolates; the CYP79 step is amino-acid-to-oxime, not single-enzyme conversion of amino acid directly to final glucosinolate. Host background BGLS/2MP is reported and not subtracted. Native Arabidopsis source must not be replaced by tobacco expression host.'
 if inferred:finding+=' 3MB/4MP branch identities are explicitly deduced from mass and prior chain-elongation specificity rather than unambiguously resolved isomer standards; retain tentative identities.'
 if trace:finding+=' CYP79C2 methionine-derived4MTB/4MSB are traces in only a few replicates, and authors say may occasionally accept the precursor. Do not upgrade this to universally reproducible direct catalysis.'
 record(pm,[r['event_id']],grade,axes,'Agrobacterium-mediated transient multigene glucosinolate pathway in Nicotiana benthamiana; optional chain elongation/BAT5; endpoint LC-MS GLS profiling','Main pathway Results and Fig1-4 captions; chain-elongation Results; Methods constructs',finding,'Functional pathway support only for legacy amino-acid→GLS pairs, not direct CYP products. Exact oxime identity and a direct member-specific assay require separate evidence. No Gold/G6 admission. Original figures/SI not independently visually inspected in this pass.','Original SI S1/S3-S8 not inspected; explicit text and figure captions reviewed.','CYP79_MULTIENZYME_GLS_ENDPOINT_NOT_DIRECT_CYP_PRODUCT')
 c=connect();did=c.execute('select max(decision_id) from review_decision where event_id=? and paper_id=?',(r['event_id'],'PMID:'+pm)).fetchone()[0]
 for role,sp in [('PATHWAY_VS_DIRECT_PRODUCT',core),('TRANSFORMATION_METHOD',method)]+([('CHAIN_PRECURSOR_AND_TRACE_LIMITS',chain)] if inferred or trace else []):
  c.execute('insert or ignore into decision_source_span(decision_id,role,source_path,source_sha256,start,end,original_quote,pdf_path,pdf_sha256,scope) values(?,?,?,?,?,?,?,?,?,?)',(did,role,sp['source_path'],sp['source_sha256'],sp['start'],sp['end'],sp['original_quote'],str(ROOT/'output/pdfs'/f'{pm}.pdf'),digest(ROOT/'output/pdfs'/f'{pm}.pdf'),'Exact contiguous primary text; figure captions only, no visual completion claim'))
 c.execute('insert or ignore into curation_issue(event_id,paper_id,issue_type,finding,required_resolution,status) values(?,?,?,?,?,?)',(r['event_id'],'PMID:'+pm,'CYP79_OXIME_STEP_VS_FINAL_GLS_ENDPOINT','Frozen candidate pairs associate CYP79 alone with a final multienzyme GLS product.','Retain pathway endpoint observation separately; inspect original member-specific oxime evidence and construct/chemical identity before a direct enzyme Event/Claim.','OPEN_DIRECT_STEP_AND_CHEMISTRY'))
 c.commit();c.close()
reading(pm,'Relevant core/chain-elongation pathway Results; Fig1-4 captions; construct transformation Methods','Not independently inspected','No original panels visually inspected in this pass','15 legacy candidates qualified as pathway support or specific precursor/trace unresolved; final GLS products not silently assigned as direct CYP products. Imported facts still require individual review.')
print('CYP79 pathway-specific decisions saved')
