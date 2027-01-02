# CYPCatDB adjudication replay

Download CYPCatDB.csv from [the database](https://cypcatdb.biomedagent.top/downloads/). The frozen file has SHA-256 ce47ed39ca476b09073375ea6d0b35ac1e94efbb44b86868c1861da914046b3e. Run from the repository root with Python 3.8 or later. No installation or training is required.

```sh
python3 frozen_audit/replay.py /path/to/CYPCatDB.csv --out audit_output
```

The code reconstructs the consequences of **existing signed review decisions**. It uses the Chinese adjudication codes and reason text in grade_reason, the relationship annotation, endpoint validity and chemical QC. It checks the absence of an original-source conflict flag for GOLD. It does not read quality_grade or literature_evidence_status to assign grades. These targets are compared only after assignment. The code cannot recreate a curator's assessment from a paper or serve as a classifier for new records. A truncated evidence excerpt is not proof by itself.

## Decision order for this snapshot

1. Apply the four explicit decisions for PMID 37839274 (one rejected attribution and three assay-level conversions). Resolve duplicate links as MERGED and signed rejection codes as EXCLUDED. REFUTED is the export code for this disposition, including invalid records. It does not always mean a paper refuted an experiment.
2. Respect signed case-specific findings. Archive insufficient or conflicting evidence as EVIDENCE_ARCHIVE, including four chemical passes. Limited but usable contextual evidence remains BRONZE. Two family-level introductions are BRONZE despite passing and two experimental records without paired structures are BRONZE. Retain six single-step annotations with failed checks alongside the three assay conversions as SILVER. Preserve FAIL throughout.
3. For the rule-engine decisions left after dispositions, partial support with two valid endpoints and PASS gives SILVER. Route A with one endpoint or REVIEW gives SILVER. The remaining limited SKIP or REVIEW cases give BRONZE. External annotation alone cannot confer GOLD.
4. In the dedicated review cohort, both valid endpoints and PASS are required. A includes the signed truncated-excerpt decisions (349 total). B requires corroborated partial evidence (6). Only C decisions documenting an explicit author statement of conversion qualify here (2). Other qualified or ambiguous annotations remain SILVER except for the two family-level BRONZE cases above. A and qualifying C map to SUPPORTED, B to PARTIAL_EXTERNAL. These are frozen review codes, not a count of independent validations.
5. Admit only GOLD, SILVER or BRONZE with PASS. Compare the calculated set against the tier and qc fields of model/data/input/events_lock.tsv, whose SHA-256 is checked against the training manifest. This verifies the selection rule against the training input, not an independent experimental dataset.

## Outputs and limitations

The expected output is 2,894 rows with zero mismatches in replay.tsv and 1,506 IDs in candidate_ids.tsv. The process also checks the Table S4 cross-tabulation and the 22 decisions in CYPCatDB_Audit22_EN.csv (Supplementary Data S1). The latter includes nine SILVER exceptions and 13 excluded records from seven publications. No audit ID is eligible. The standalone check_frozen_audit.py tests the supplied counts and membership only.

The decision parser is specific to the recorded vocabulary of this frozen export. Human evidence review, the earlier extraction pipeline, chemistry calculations and model fitting are outside its scope. A revised export requires a separate review of the rules and training manifest.
