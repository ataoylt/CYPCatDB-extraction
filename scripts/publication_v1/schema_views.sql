-- Canonical v1 views expose only independently asserted scientific fields.
CREATE VIEW IF NOT EXISTS event_with_source_correction AS SELECT * FROM event;
CREATE VIEW IF NOT EXISTS source_taxonomy_current AS SELECT * FROM source_taxonomy;
DROP VIEW IF EXISTS verified_core;
CREATE VIEW verified_core AS
SELECT e.event_id,e.enzyme_id,e.reported_enzyme,e.source_organism,e.substrate_name,e.product_name,
       t.species_taxid,t.accepted_name AS mapped_source_name,
       a.evidence_grade,a.review_state,a.dispute,e.frozen_tier AS legacy_tier,
       NULL AS verified_substrate_smiles,NULL AS verified_product_smiles,
       'NOT_INDEPENDENTLY_VERIFIED' AS complete_molecular_graph_status,
       'NOT_INDEPENDENTLY_VERIFIED' AS complete_expression_construct_status,
       a.current_decision_ids
FROM event_with_source_correction e JOIN event_assessment a USING(event_id) JOIN source_taxonomy_current t USING(event_id)
WHERE a.evidence_grade='A' AND a.positive_disposition='VERIFIED_CORE' AND a.dispute='N' AND t.plant_status='PLANT';
DROP VIEW IF EXISTS public_verified_chemistry;
CREATE VIEW public_verified_chemistry AS SELECT event_id,verified_substrate_smiles,verified_product_smiles,complete_molecular_graph_status FROM verified_core;
DROP VIEW IF EXISTS paper_queue;
CREATE VIEW paper_queue AS
SELECT p.*,count(DISTINCT pe.event_id) AS event_count,
 sum(CASE WHEN NOT EXISTS(SELECT 1 FROM review_decision d WHERE d.paper_id=p.paper_id AND d.event_id=pe.event_id) THEN 1 ELSE 0 END) AS pending_events
FROM paper p JOIN paper_event pe USING(paper_id) GROUP BY p.paper_id;
DROP VIEW IF EXISTS event_current;
CREATE VIEW event_current AS
SELECT e.event_id,e.enzyme_id,e.reported_enzyme,COALESCE(ec.source_organism,e.source_organism) AS source_organism,
 e.substrate_name,e.product_name,e.legacy_tier,e.public_candidate,
 a.evidence_grade,a.review_state,a.positive_disposition,a.dispute,a.current_decision_ids,
 t.accepted_name AS mapped_source_name,t.species_taxid,t.plant_status
FROM all_event e JOIN event_assessment a USING(event_id)
LEFT JOIN event_with_source_correction ec USING(event_id)
LEFT JOIN source_taxonomy_current t USING(event_id);
DROP VIEW IF EXISTS functional_support;
CREATE VIEW functional_support AS SELECT e.*,a.evidence_grade,a.review_state FROM event_with_source_correction e JOIN event_assessment a USING(event_id) WHERE a.evidence_grade='B' AND a.positive_disposition='FUNCTIONAL_SUPPORT';
DROP VIEW IF EXISTS literature_association;
CREATE VIEW literature_association AS SELECT e.*,a.evidence_grade,a.review_state FROM event_with_source_correction e JOIN event_assessment a USING(event_id) WHERE a.evidence_grade='C' AND a.positive_disposition='LITERATURE_ASSOCIATION';
CREATE VIEW IF NOT EXISTS reference_and_genome_scope AS
SELECT e.event_id,e.enzyme_id,r.sequence_accession,r.sequence_grade,
 'FORMAL_REFERENCE_IDENTITY_NOT_ACTUAL_ASSAY_CONSTRUCT' AS reference_scope,
 (SELECT count(*) FROM genome_event_link g WHERE g.event_id=e.event_id) AS legacy_genome_link_count
FROM event e LEFT JOIN formal_reference_sequence r USING(enzyme_id);
CREATE TABLE IF NOT EXISTS retrieval_attempt(
 attempt_id INTEGER PRIMARY KEY,paper_id TEXT,url TEXT NOT NULL,status TEXT NOT NULL,
 kind TEXT NOT NULL,log_path TEXT NOT NULL,created_utc TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS curation_issue(
 issue_id INTEGER PRIMARY KEY,event_id TEXT,paper_id TEXT,issue_type TEXT NOT NULL,
 finding TEXT NOT NULL,required_resolution TEXT NOT NULL,status TEXT NOT NULL,
 UNIQUE(event_id,paper_id,issue_type));
CREATE TABLE IF NOT EXISTS human_adjudication(
 adjudication_id INTEGER PRIMARY KEY,event_id TEXT NOT NULL,decision_ids TEXT NOT NULL,
 decision TEXT NOT NULL,reviewer TEXT NOT NULL,reviewed_utc TEXT NOT NULL,
 authorized_scope TEXT NOT NULL,signature_provenance TEXT NOT NULL);
CREATE TRIGGER IF NOT EXISTS immutable_review_update BEFORE UPDATE ON review_decision
BEGIN SELECT RAISE(ABORT,'Review decisions are append-only; insert a superseding decision instead'); END;
CREATE TRIGGER IF NOT EXISTS immutable_review_delete BEFORE DELETE ON review_decision
BEGIN SELECT RAISE(ABORT,'Review decisions are append-only; preserve history'); END;
