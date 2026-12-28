# CYPCatDB plant genome annotation and candidate retrieval

Supplementary Methods S4 and Figure S3. Candidate identities and catalytic functions are unconfirmed. These links do not add records to the curated collection or the model inputs.

## Inputs

The original search used HMMER 3.4, hmmsearch with the Pfam PF00067.17 profile and its gathering thresholds (--cut_ga) on annotated protein FASTAs. Of 71 submitted assemblies, 63 completed. This package starts at the archived hits, not at genome assembly or gene prediction. The input metadata records the assembly, taxon, protein accession, source header, HMM coverage and sequence SHA-256. Both FASTA files are needed, including sequence-only hits. There are 24,647 records and 23,662 distinct sequence hashes. Source proteins are identified by NCBI accessions. See the original providers for data terms.

input/records.csv contains the nine fields used for the 2,894 source records. 参考ID holds a target sequence hash for evaluation only. The script masks it and the accession in the evaluation arm. Historical grading and disposition fields reproduce the original inclusion criteria.

## Reproduction

From the genome_annotation directory on Linux, run bash run.sh (Python 3.10+, standard library, no network). Outputs are created in the current directory. Use a fresh copy. The script verifies the archived candidate tables in expected/ and the corrected evaluation in results/. The original state field is retained for audit in masked_checked.csv. Old state labels on returned candidates were stale. Hit flags and ranking are unchanged.

The retrieval procedure matches source species and accession or full CYP member, filters conflicts and incomplete annotations, and uses single-domain hits with length 350–650 and HMM coverage at least 0.8. Ranking uses matched evidence, accession, model coverage and descending accession for ties. A maximum of five per record is displayed. This is not a probability score.

80 of 1,887 unlinked records have 108 provisional links to 69 distinct proteins. For 1,007 linked records the numbers recovered at ranks 1/3/5 are 32/36/36. The same-species target subset contains 354 records. The 36 recovered records represent 18 sequences. This measures retrieval of stored sequences, not independent experimental identification.

## Optional upstream screening

screen.sh is a portable reconstruction of the recorded HMMER invocation for one assembly. Supply the specified profile and original annotated protein FASTA separately. It produces raw tables, not the archived metadata. Example command

    bash screen.sh PF00067.hmm protein.faa new_output_directory

The upstream scan was not repeated for this release. The published replay starts from the input files. Use results/unique_candidates.faa.gz to browse the deduplicated candidate resource by SHA-256. Join to sequence_sha256 in input/CANDIDATE_PROTEIN_METADATA.tsv for all accessions and species.
