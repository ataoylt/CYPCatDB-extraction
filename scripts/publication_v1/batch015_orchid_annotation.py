"""37828920 gene-family/expression study: do not import prior examples as orchid reactions."""
from workdb import connect,record,reading
from source_decision_store import Store
pm='37828920';s=Store()
methods=s.span(pm,'For transcriptome analysis, RSEM','method (Wang et al., 2021; Zhao et al., 2023).')
prior=s.span(pm,'In Solanum lycopersicum, CYP75A31','and F3’H (Seitz et al., 2007).')
c=s.c;rows=c.execute("select e.* from event e join paper_event p using(event_id) where p.paper_id='PMID:37828920'").fetchall();assert len(rows)==15;c.close()
for r in rows:
 named=r['reported_enzyme'] in ['CYP75A31',"CYP75A31（F3'5'H）",'CYP75B17','CYP75B18']
 finding='This primary study performs genome-family identification, motif/phylogenetic/GO analysis, transcriptome profiling and qRT-PCR of CgCYP75A1/B1. Expression and sequence association do not demonstrate a member-specific substrate-to-product conversion. Blank substrate/product candidates are gene/expression records, not defined catalytic reactions.'
 if named:finding+=' Its Introduction assigns CYP75A31 to Solanum lycopersicum, CYP75B17 to Osteospermum hybrida and CYP75B18 to Pericallis cruenta as prior literature examples, not C.goeringii enzymes. The legacy shared orchid source label is unsupported for those examples.'
 record(pm,[r['event_id']],'C',['MEMBER_OR_FAMILY_ASSOCIATION','NATIVE_SPECIES_NOT_CONFIRMED_FOR_CITED_EXAMPLES','NO_INDIVIDUAL_SUBSTRATE_ASSAY','NO_DIRECT_PRODUCT_IDENTIFICATION','GENOME_AND_EXPRESSION_STUDY'],'Orchid genome/transcriptome bioinformatics and floral qRT-PCR; not isolated-enzyme conversion','Main Introduction pp2-3; transcriptome/qRT-PCR Methods; Results expression patterns/Fig7-8 descriptions',finding,'Retain gene-family/expression observations and background references; do not admit as direct orchid catalytic events. Original source also mistakenly describes CYP75A/B as encoding DFR in one introduction sentence; do not propagate this annotation. No original supplementary gene/accession/primer tables independently inspected.','SI S1/S3/S7 not independently inspected; no claim of original Fig7/8 visual review.','ORCHID_GENE_FAMILY_EXPRESSION_NOT_DIRECT_CATALYSIS')
 c=connect();did=c.execute('select max(decision_id) from review_decision where event_id=? and paper_id=?',(r['event_id'],'PMID:'+pm)).fetchone()[0]
 from workdb import ROOT,digest
 for role,sp in [('STUDY_METHOD_SCOPE',methods)]+([('PRIOR_NON_ORCHID_MEMBER_EXAMPLES',prior)] if named else []):
  c.execute('insert or ignore into decision_source_span(decision_id,role,source_path,source_sha256,start,end,original_quote,pdf_path,pdf_sha256,scope) values(?,?,?,?,?,?,?,?,?,?)',(did,role,sp['source_path'],sp['source_sha256'],sp['start'],sp['end'],sp['original_quote'],str(ROOT/'output/pdfs'/f'{pm}.pdf'),digest(ROOT/'output/pdfs'/f'{pm}.pdf'),'Exact primary text; no figure/SI visual completion asserted'))
 if named:c.execute('insert or ignore into curation_issue(event_id,paper_id,issue_type,finding,required_resolution,status) values(?,?,?,?,?,?)',(r['event_id'],'PMID:'+pm,'BACKGROUND_MEMBER_MISASSIGNED_ORCHID_SOURCE','Introduction names non-orchid members; inherited C.goeringii source unsupported.','Trace Olsen2010/Seitz2006 original assays and accession/member identity before canonical source/sequence/chemistry admission.','OPEN_PRIOR_PRIMARY_AND_CANONICAL_IDENTITY'))
 c.commit();c.close()
reading(pm,'Abstract; Introduction named-function examples; Materials/Methods genome and expression/GO; Results floral expression/qRT-PCR text','Not independently inspected','No original figures visually inspected in this pass','15 linked candidates source-qualified as literature association, not direct orchid reactions. Genomic/expression AI facts remain to be individually source-reviewed; full888 work incomplete.')
print('15 orchid candidates source-qualified with exact evidence scope')
