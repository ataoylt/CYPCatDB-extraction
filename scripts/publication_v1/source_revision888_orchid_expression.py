"""Original Fig8 expression evidence, retaining scope of significance annotations."""
from source_decision_store import Store
from workdb import ROOT,connect,digest
import shutil,datetime
s=Store();D=s.decide
method=[('For transcriptome analysis, RSEM','method (Wang et al., 2021; Zhao et al., 2023).')]
result=[('To further investigate the speciﬁc roles of CYP75 gene','pollinators to promote reproduction (Samanta et al., 2011).')]
b=['33a3487307a31b2ff8f66d03','923860a6a5c9e4d68ff23723','4f45ea1ee2f55c2c214a26cc','8c10db0e6f3332f203a3fc9e','d7ca90905a049a2891aa42eb','96cf768989f6365ccbae9bdb']
a=['bc0ae71e5e5a5eeb2536e063','2e07efd2be658e3bae824803','d6b0b60f07c00295c5f2e92a','c673c28af78d1530a3176a11','70bcdb4ef7ad92375513a9be','bb98a2023685f66082d62b9e']
for fid in b+a:
 isb=fid in b
 D(fid,'37828920',dict(kind='TRANSCRIPT_EXPRESSION_OBSERVATION',extracted_source_taxon='Cymbidium goeringii',extracted_expression_host='Native floral tissues of purple-red and green/yellow C.goeringii varieties; not heterologous enzyme expression',extracted_result=('CgCYP75B1 expression higher in PR, especially petals, as authors report. Fig8B shows relative qRT-PCR values with separate PR/GY panels; its displayed significance brackets compare organs within each panel, not a demonstrated PR-versus-GY statistical contrast.' if isb else 'CgCYP75A1 relatively low in both varieties; authors abstract says no significant difference between varieties. Fig8B displayed brackets compare organs within each variety, so they do not independently establish a between-variety null test.'),extracted_polarity='TRANSCRIPT_ABUNDANCE_NOT_CATALYTIC_POLARITY'),'TRANSCRIPT_RESULT_TEXT_SUPPORTED_VISUAL_REVIEWED','Original p12 Fig8A/B visually inspected. Method reports three tissue replicates plus technical triplicates; expression association and photographs do not establish direct substrate/product chemistry or causality. Preserve authors description separately from the actual plotted significance scope; no direct Event admission.',method+result)
s.finish()
c=connect();dest=ROOT/'data/curation/publication_v1/source_reviews/37828920_p12.png'
if not dest.exists():shutil.copy2('/tmp/pcyp_37828920_fig8.png',dest)
c.execute('insert or ignore into scientific_visual_review(document_key,pdf_path,pdf_sha256,page,render_path,render_sha256,finding,reviewer,created_utc) values(?,?,?,?,?,?,?,?,?)',('PMID:37828920',str(ROOT/'output/pdfs/37828920.pdf'),digest(ROOT/'output/pdfs/37828920.pdf'),12,str(dest),digest(dest),'Fig8 floral photographs and native-tissue qRT-PCR; separate PR/GY panels; displayed brackets compare organs within each panel, not explicit between-variety tests. No substrate/product assay.','CODEX_AI_VISUAL_SOURCE_REVIEW',datetime.datetime.now(datetime.timezone.utc).isoformat()));c.commit();c.close()
