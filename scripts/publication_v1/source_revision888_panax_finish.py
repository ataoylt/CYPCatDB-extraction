"""Complete remaining 34615481 source pass without treating predicted function as enzyme activity."""
from source_decision_store import Store
s=Store();D=s.decide;pm='34615481'
evolution=[('Phylogenetic analyses and selective pressure analyses','had Ka/Ks ratios greater than 1.')]
structure=[('We analyzed the gene structure of the PnCYP genes','contained the maximum number of 15 introns.')]
chrom=[('A total of 136 (72.7%) PnCYP450 genes','And 11 segmental duplication events were detected in total.')]
prom=[('The 136 gene promoters contained two kinds of','repeats related to defense.')]
mir=[('Three pairs of miRNA-target interactions were found,','nitrogen treatment in this study.')]
go=[('A total of 187 PnCYP450s were annotated','regulator.')]
kegg=[('A total of 77 PnCYP450s were annotated','pathway.')]
diverge=[('Functional divergence analysis of the CYP51, CYP74','respectively.')]
nitrogen=[('Expression analyses of PnCYP450 genes treated','only responded to one treatment.')]
for fid,kind,anchors in [
 ('92d1d45d295bad5a6c793489','PHYLOGENETIC_SELECTION_CONTEXT',evolution),
 ('aa292389e9dd44880d463349','SEQUENCE_MOTIF_GENE_STRUCTURE_CONTEXT',structure),
 ('c58153590613929a32a6a30c','CHROMOSOMAL_DUPLICATION_CONTEXT',chrom),
 ('9185696b5d5f1d2a4c9c36ae','CHROMOSOMAL_DUPLICATION_CONTEXT',chrom),
 ('c36fc2dc9c445aeb2599c3e5','PREDICTED_PROMOTER_CONTEXT',prom),
 ('a18c905c335da3605f9cbacc','PREDICTED_PROMOTER_CONTEXT',prom),
 ('046b1a91d1ebdf275151e88c','COMPUTATIONAL_FUNCTIONAL_ANNOTATION',go),
 ('5de3bb2d45ed7c6005b2c4c4','COMPUTATIONAL_FUNCTIONAL_ANNOTATION',go),
 ('d01091c499a0b8516d5ebd25','COMPUTATIONAL_FUNCTIONAL_ANNOTATION',go),
 ('351ce90de0bf321822c0c761','COMPUTATIONAL_PATHWAY_ANNOTATION',kegg),
 ('7dfa3719ef8aa5972363cc67','STATISTICAL_FUNCTIONAL_DIVERGENCE_CONTEXT',diverge),
 ('e426ee69e3d38bc0d97cde1e','STATISTICAL_FUNCTIONAL_DIVERGENCE_CONTEXT',diverge)]:
 D(fid,pm,dict(kind=kind),'GENOMIC_ANNOTATION_TEXT_SUPPORTED_SI_PENDING','Primary section read: this is a sequence/prediction/statistical family analysis, not expression perturbation or catalytic experiment. Detailed gene tables and plotted counts not independently re-enumerated; source census/caption inconsistencies remain explicit.',anchors)
for fid in ['95245e048803d43f71228666','e87bb2675dc67ebf9441bdda']:
 D(fid,pm,dict(kind='PREDICTED_MIRNA_TARGET_CONTEXT',extracted_linkage='psRNATarget-predicted miRNA binding; nitrogen-associated transcript changes are separate observational results, not direct validation of miRNA targeting.'),'PREDICTED_REGULATION_NOT_GENETIC_VALIDATION','Original methods identify targets with psRNATarget and SI TableS6 is explicitly predicted interactions. Do not reinterpret this as miRNA perturbation or direct RNA-binding evidence.',mir+[('Targets of miRNA were','target site (UPE) = 25.')])
for fid in ['0c699f19fe83dac46934af44','7dcbe52e87b645fb1027b8e1','52707911ce11552340a37f78','2f492b0d9519628aaaee5e71','375a7edc9422a50e67e74ff6','e889b914f74c4cb5625d7cbf','8e993a0bd19654d094c44b49','96f8b2354f0e17138400818f','550c5cdc55e1d8500e912f04','47a5ae41716247981cffabf7','46ab987b497d2b6e28a6f84c','d78789f8a4d4cb5b5fac5e0a']:
 D(fid,pm,dict(kind='TRANSCRIPT_RESPONSE_CONTEXT',extracted_conditions='Nitrogen transcriptomics:15mM NH4+ (15A),15mM NO3- (15N), or both at15mM (15AN); reported FC>1.5 and p<0.05'),'TRANSCRIPT_RESULT_TEXT_SUPPORTED_VISUAL_PENDING','Primary Results distinguish each nitrogen combination and the reported gene groups. Fold change/transcript association does not establish a chemical reaction or inhibition of the encoded enzyme; SI expression matrices/plots remain unverified here.',nitrogen)
for fid in ['41cc70bac624f12982152d46','1cfb07a51b9220b8a3145272','db487aeb10ab7ef4f26f4cc5','6a7d5b7bac06536edfc22a37']:
 D(fid,pm,dict(kind='TRANSCRIPT_AND_INFERRED_PATHWAY_CONTEXT'),'TRANSCRIPT_RESULT_TEXT_SUPPORTED_VISUAL_PENDING','PnCYP701A1 and PnCYP716A1/A6 transcript changes are measured; assigning GA/saponin pathway roles relies on annotation/coexpression rather than the corresponding single-enzyme turnover experiment.',[('Its downstream gene,','down-regulated expression levels in three treatments.')])
D('d9d5788b86baebc9e9d0489b',pm,dict(kind='COMPARATIVE_GENOME_FAMILY_CONTEXT'),'GENOMIC_ANNOTATION_TEXT_SUPPORTED_SI_PENDING','Phylogeny/molecular weight/pI are sequence descriptors, not experimentally demonstrated substrate/product specificity.',[('The sequence length of','(Table S1).'),('To investigate the evolutionary relationships','only present in rice.')])
D('88e11c1b380dde46f2b3100c',pm,{},'LITERATURE_ASSOCIATION','CYP716A processing protopanaxadiol is a cited background role, not a directly assayed reaction for the five named Panax candidates in this study.',[('CYP716A, which plays roles','responded to nitrogen treatment.')],'C')
for fid in ['0de780bf51a6d9b973d745e1','02cb52299012b2131d8fb418','5ad7a71320efc7c835100b4f']:
 D(fid,pm,dict(kind='GENOMIC_OR_TRANSCRIPT_MEASUREMENT_METHOD'),'METHOD_CONTEXT_RETAINED','Genome annotation and qPCR method details do not describe a heterologous catalytic expression construct. Preserve the26S reference and original primer/assay scope.',[('Identification and characterization of PnCYP450s','The P. notoginseng sequences were downloaded'),('First-strand cDNA was synthesized','GraphPad 8.0 software was used for data analysis.')])
s.finish()
