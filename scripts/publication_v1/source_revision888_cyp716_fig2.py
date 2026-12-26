"""Original Fig2 controlled yeast profiles; avoid upgrading tentative structures."""
from source_decision_store import Store
from workdb import ROOT,connect,digest
import shutil,datetime
s=Store();D=s.decide
alpha=[('In both aAS/CYP716A1 and aAS/CYP716A2','well with a previous report [18] (Table S3).')]
beta=[('In bAS/CYP716A1 co-expressing yeast','be 22a-hydroxy-b-amyrin.')]
for fid in ['4eb7c8eeb753a5f668e66123','809d8566148bef9e1d501983','c169f4219502371c32b8e74b','0b7136de05de02d7846c00c1']:
 D(fid,'26801524',dict(extracted_source_taxon='Arabidopsis thaliana',extracted_polarity='POSITIVE_NAMED_PRODUCT_YEAST_PROFILE'),'DIRECT_NAMED_CONVERSION_SOURCE_SUPPORTED','Original p5 Fig2A profiles compare authentic standards and empty-vector controls with individual CYP716A1/A2 coexpression; uvaol occurs in both, ursolic acid onlyA1. Sequential endpoint accumulation does not independently prove separately fed free intermediates. Exact complete graphs/construct records remain separately qualified.',alpha,'A')
for fid in ['fa09a5433f4dad1a32357ca2','cc12a452bdecc55e73ae0407','6af177fcd7e9b3e2ea76a9b5','5d44fb6e9888cf82516d5663']:
 D(fid,'26801524',dict(extracted_source_taxon='Arabidopsis thaliana',extracted_polarity='POSITIVE_NAMED_PRODUCT_YEAST_PROFILE'),'DIRECT_NAMED_CONVERSION_SOURCE_SUPPORTED','Original p5 Fig2B standards/control/member traces support erythrodiol from both members, oleanolic acid fromA1 only. Distinguish named standard-supported peaks from tentative9/10; no inference of exact isolated intermediate-feeding assays.',beta,'A')
for fid in ['c128571ad850cbe28ae31a65','0fd1dcfc6ad55397f46f0054']:
 D(fid,'26801524',dict(extracted_product='ursolic acid',extracted_polarity='URSOLIC_ACID_NOT_DETECTED_WITH_CYP716A2'),'CONDITIONAL_NEGATIVE_RETAINED','Fig2A and Results support acid nondetection in A2 under this yeast setup, while uvaol and22alpha-hydroxy-alpha-amyrin are positive products. Do not label the enzyme inactive.',alpha)
for fid in ['a338be93982bde82fe584689','e0009eac20159477f8ec7938']:
 D(fid,'26801524',dict(extracted_product='oleanolic acid',extracted_polarity='OLEANOLIC_ACID_NOT_DETECTED_WITH_CYP716A2'),'CONDITIONAL_NEGATIVE_RETAINED','Fig2B and Results support acid nondetection inA2, not absence of erythrodiol or other oxidized beta-amyrin products.',beta)
for fid in ['f4052fc0ab0a7e88c1c9e6e2','706285314e303adf58c6d572']:
 D(fid,'26801524',dict(extracted_product='22alpha-hydroxy-alpha-amyrin (compound4; main source reports NMR identification)',extracted_polarity='POSITIVE_PRODUCT4; ORIGINAL_NMR_SI_REVIEW_PENDING'),'DIRECT_ASSAY_TEXT_SUPPORTED_SI_PENDING','Original main Fig2A confirms compound4 peak, and text reports NMR/13C comparison. Original SI S3/TableS3/NMR not independently inspected here, so stereochemical graph certification remains pending. Do not transfer this NMR identity to beta-amyrin products9/10.',alpha)
s.finish()
c=connect();dest=ROOT/'data/curation/publication_v1/source_reviews/26801524_p5.png'
if not dest.exists():shutil.copy2('/tmp/pcyp_26801524_fig2.png',dest)
c.execute('insert or ignore into scientific_visual_review(document_key,pdf_path,pdf_sha256,page,render_path,render_sha256,finding,reviewer,created_utc) values(?,?,?,?,?,?,?,?,?)',('PMID:26801524',str(ROOT/'output/pdfs/26801524.pdf'),digest(ROOT/'output/pdfs/26801524.pdf'),5,str(dest),digest(dest),'Fig2A/B/C standards, CYPA1/A2 and empty-vector profiles; named alcohols versus acid nondetection; uncertain beta-amyrin9/10; no betulinic acid in either member. Original SI spectra not inspected.','CODEX_AI_VISUAL_SOURCE_REVIEW',datetime.datetime.now(datetime.timezone.utc).isoformat()));c.commit();c.close()
