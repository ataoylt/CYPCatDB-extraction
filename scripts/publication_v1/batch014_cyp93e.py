"""Primary 25453910: native sources and named diol activity versus tentative acid."""
from workdb import connect,record,reading,ROOT,digest
from source_decision_store import Store
import json,hashlib,datetime,shutil
pm='25453910';s=Store();c=s.c
source=s.span(pm,'Overview of CYP93E orthologs used in this study.','KF906540')
assay=s.span(pm,'To verify if all the CYP93E orthologs obtained through our P450','and therefore conﬁrmed their identity')
construct=s.span(pm,'The full-length CYP93E sequences were ampliﬁed by PCR','as described by Moses et al. (2014).')
limit=s.span(pm,'The absence of a peak corresponding to probable','is lost in the basal signal intensity of the instrument.')
standard=s.span(pm,'Fig. 2. CYP93E2 hydroxylates','TMSiOH, trimethylsilanol.')
natives={'CYP93E1':'Glycine max','CYP93E2':'Medicago truncatula','CYP93E4':'Arachis hypogaea','CYP93E5':'Cicer arietinum','CYP93E6':'Glycyrrhiza glabra','CYP93E7':'Lens culinaris','CYP93E8':'Pisum sativum','CYP93E9':'Phaseolus vulgaris'}
rows=c.execute("select e.* from event e join paper_event p using(event_id) where p.paper_id='PMID:25453910'").fetchall();assert len(rows)==16
for r in rows:
 species=natives[r['reported_enzyme']]
 if species==r['source_organism']:continue
 taxids={x[0] for x in c.execute('select distinct species_taxid from source_taxonomy where accepted_name=? and species_taxid is not null',(species,)) if x[0]}
 taxid=next(iter(taxids)) if len(taxids)==1 else None
 prior=c.execute('select corrected_source,species_taxid,plant_status from event_source_revision where event_id=? order by revision_id desc limit 1',(r['event_id'],)).fetchone()
 if prior and prior['corrected_source']==species:continue
 old=dict(prior) if prior else dict(source_organism=r['source_organism'],taxonomy=dict(c.execute('select * from source_taxonomy where event_id=?',(r['event_id'],)).fetchone()))
 new=dict(corrected_source=species,species_taxid=taxid,plant_status='PLANT');b=json.dumps(old,ensure_ascii=False,sort_keys=True);a=json.dumps(new,ensure_ascii=False,sort_keys=True);proof=json.dumps([source],ensure_ascii=False)
 key=hashlib.sha256(json.dumps([r['event_id'],new,[source]],ensure_ascii=False,sort_keys=True).encode()).hexdigest()
 c.execute('insert or ignore into event_source_revision(event_id,corrected_source,species_taxid,plant_status,reason,before_json,after_json,evidence_json,before_sha256,after_sha256,created_utc,revision_sha256) values(?,?,?,?,?,?,?,?,?,?,?,?)',(r['event_id'],species,taxid,'PLANT','Original Table2 visually inspected: individual CYP93E member/source/GenBank; Medicago is not the source of every ortholog. TaxID reused only from unique existing exact-name mapping.',b,a,proof,hashlib.sha256(b.encode()).hexdigest(),hashlib.sha256(a.encode()).hexdigest(),datetime.datetime.now(datetime.timezone.utc).isoformat(),key))
c.commit();c.close()
for r in rows:
 diol=r['product_name']=='olean-12-ene-3beta,24-diol';low=r['reported_enzyme'] in ['CYP93E2','CYP93E7']
 grade='A' if diol else None
 axes=['SUPPORTED']*5 if diol else ['SUPPORTED','SUPPORTED','SUPPORTED','TENTATIVE_ACID_IDENTITY','ACID_NOT_DETECTED_IN_THIS_PLATFORM' if low else 'SUPPORTED']
 finding=('Each of eight individual CYP93E/ATR1 strains produces the named24-hydroxy beta-amyrin diol, absent in ATR1-only TM27. Original Fig4A traces inspected, Fig2 authentic-standard spectral comparison described. Full-length sequence-verified native cDNA expression is reported. Table2 identifies the member-specific source.' if diol else 'The six non-E2/non-E7 strains show the extra acid-like peak in Fig4; the article explicitly calls this probable3beta-hydroxyolean12en24oic acid. EI fragments and E9 accurate mass support an oxidation product, without independently closing exact acid identity for every member. E2/E7 show no detectable acid in this host, with authors explicitly acknowledging detection-limit/poor-expression explanations.')
 record(pm,[r['event_id']],grade,axes,'Individual full-length CYP93E plus AtATR1 in beta-amyrin-producing S.cerevisiae TM3; ATR1-only TM27 comparator;72h induced culture with methyl-beta-cyclodextrin; GC-MS; E9 LC-APCI-MS','Original PDF p4 Table2 and functional Results; p5 Fig4A/B visually read; p3 Fig2 standard comparison; p8 section4.3 cloning',finding,'Named diol source qualification only. Whole-cell apparent productivity is not purified-enzyme kcat or native flux. Exact graphs and complete expressed insert sequence not independently certified; no Gold/G6 promotion. Acid is tentative; E2/E7 lack of detection is conditional and does not negate prior work.','SI S1/S2 and primer/CDS details not independently inspected in this pass.','CYP93E_NAMED_DIOL_DIRECT_HOST_COMPARISON' if diol else 'CYP93E_PROBABLE_ACID_IDENTITY_AND_MEMBER_DETECTION_LIMIT')
 c=connect();did=c.execute('select max(decision_id) from review_decision where event_id=? and paper_id=?',(r['event_id'],'PMID:'+pm)).fetchone()[0]
 for role,sp in [('NATIVE_MEMBER_TABLE2',source),('SAME_HOST_EXPERIMENT',assay),('FULL_LENGTH_CLONING',construct),('DIOL_STANDARD_COMPARISON',standard)]+([] if diol else [('CONDITIONAL_DETECTION_LIMIT',limit)]):
  c.execute('insert or ignore into decision_source_span(decision_id,role,source_path,source_sha256,start,end,original_quote,pdf_path,pdf_sha256,scope) values(?,?,?,?,?,?,?,?,?,?)',(did,role,sp['source_path'],sp['source_sha256'],sp['start'],sp['end'],sp['original_quote'],str(ROOT/'output/pdfs'/f'{pm}.pdf'),digest(ROOT/'output/pdfs'/f'{pm}.pdf'),'Exact contiguous source; visual Table2 and Fig4; no human signature'))
 if not diol:c.execute('insert or ignore into curation_issue(event_id,paper_id,issue_type,finding,required_resolution,status) values(?,?,?,?,?,?)',(r['event_id'],'PMID:'+pm,'CYP93E_PROBABLE_ACID_AND_PLATFORM_DEPENDENCE','Probable acid EI/accurate-mass identity; E2/E7 acid not detected in this platform; prior Fukushima study is a separate source.','Inspect original SI/reference compound evidence and prior primary study before exact acid identity or cross-platform contradiction closure.','OPEN_CHEMICAL_IDENTITY_AND_ASSAY_CONTEXT'))
 c.commit();c.close()
c=connect()
for page,path in [(4,'/tmp/pcyp_25453910_p4.png'),(5,'/tmp/pcyp_25453910_fig4.png')]:
 dest=ROOT/'data/curation/publication_v1/source_reviews'/f'{pm}_p{page}.png'
 if not dest.exists():shutil.copy2(path,dest)
 c.execute('insert or ignore into scientific_visual_review(document_key,pdf_path,pdf_sha256,page,render_path,render_sha256,finding,reviewer,created_utc) values(?,?,?,?,?,?,?,?,?)',('PMID:'+pm,str(ROOT/'output/pdfs'/f'{pm}.pdf'),digest(ROOT/'output/pdfs'/f'{pm}.pdf'),page,str(dest),digest(dest),'Table2 individual native-source/accession mapping' if page==4 else 'Fig4A individual strain traces and Fig4B probable-acid EI fragmentation; diol all8, acid absentE2/E7 and control','CODEX_AI_VISUAL_SOURCE_REVIEW',datetime.datetime.now(datetime.timezone.utc).isoformat()))
c.commit();c.close()
reading(pm,'Relevant Results2.1/2.2/2.4, Table2, Fig2 caption/authentic-standard comparison, acid LC-APCI-MS limitations, methods4.3/4.5','SI not independently read','4 Table2;5 Fig4A/B','16 legacy events source-reviewed;14 native-source corrections;8 named-diol source qualifications;8 acid identity/context followups.64 imported AI observations remain to be individually adjudicated; no full-paper/SI or full888 completion claim.')
print('CYP93E native corrections and source decisions saved')
