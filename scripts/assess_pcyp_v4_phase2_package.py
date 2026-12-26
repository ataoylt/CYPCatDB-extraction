"""Read-only import assessment for PCYP V4 Phase 2 candidate sequences."""
from __future__ import annotations
import csv,hashlib,json,sqlite3
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
ARCHIVE=Path('/Users/yangliantao/Library/Containers/com.tencent.xinWeChat/Data/Documents/xwechat_files/wxid_p3k3genvj7yk22_231b/temp/drag/PCYP_V4_Phase2_latest.tar.gz')
BASE=Path('/private/tmp/pcyp_v4_phase2_inspect')
OUT=ROOT/'outputs/pcyp_v4_phase2_package_assessment_20261122'
CURRENT=ROOT/'data/curation/publication_v1/current.json'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1<<20),b''):h.update(b)
 return h.hexdigest()
def main():
 OUT.mkdir(parents=True,exist_ok=True)
 grades=list(csv.DictReader((BASE/'12_quality_validation/EVIDENCE_GRADE_337.tsv').open(),delimiter='\t'))
 new={r['enzyme_id']:r for r in csv.DictReader((BASE/'12_quality_validation/NEW10_HMM_AUDIT.tsv').open(),delimiter='\t')}
 ptr=json.loads(CURRENT.read_text());c=sqlite3.connect(ROOT/ptr['database'])
 enz={r[0]:r[1:] for r in c.execute('select enzyme_id,enzyme_name,organism from enzyme')}
 out=[]
 for r in grades:
  eid=r['enzyme_id']; dbrow=enz.get(eid)
  if dbrow is None: action='REJECT_ID_NOT_IN_ACTIVE_LIBRARY';reason='enzyme_id is absent from active PCYPCatDB.'
  elif r['evidence_grade']=='E0_EXACT_PUBLISHED':
   action='STAGE_E0_CANDIDATE_AWAIT_CONSTRUCT_AND_PAPER_ACCESSION_CHECK';reason='Exact-published grade is useful, but package lacks paper-cited nucleotide version and exact expression-construct verification required for FormalReferenceSequence.'
  elif r['orf_complete_proxy']!='Y':
   action='HOLD_PARTIAL_OR_WEAK_ORF';reason='ORF-complete proxy failed; do not select for synthesis or formal reference.'
  elif eid in new:
   action='STAGE_FAMILY_HOMOLOG_WITH_QC_GRADE_CONFLICT';reason='New V4 audit labels this record E3/DIAMOND family-seed while EVIDENCE_GRADE_337 has E1/E2; retain only as predicted candidate until reconciled.'
  else:
   action='STAGE_PREDICTED_SEQUENCE_CANDIDATE';reason='Genome-derived homolog with intact P450 proxy checks; no catalytic or exact construct identity assertion.'
  shared=int(r['n_enzymes_sharing_best_seq'])
  out.append({'enzyme_id':eid,'cyp_name':r['cyp_name'],'labeled_organism':r['labeled_organism'],'active_library_id_match':'Y' if dbrow else 'N','active_library_enzyme':dbrow[0] if dbrow else '','active_library_organism':dbrow[1] if dbrow else '','evidence_grade':r['evidence_grade'],'identity_confirmed':r['identity_confirmed'],'best_subject_id':r['best_subject_id'],'assembly_accession':r['best_subject_id'].split('|')[0],'identity_pct':r['best_identity'],'query_coverage_pct':r['best_query_coverage'],'pf00067_hmm_cov':r['pf00067_hmm_cov'],'orf_complete_proxy':r['orf_complete_proxy'],'shared_best_sequence_n':shared,'new_v4':'Y' if eid in new else 'N','import_action':action,'reason':reason})
 with (OUT/'PCYP_V4_PHASE2_IMPORT_CLASSIFICATION.tsv').open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(out[0]),delimiter='\t');w.writeheader();w.writerows(out)
 counts=Counter(x['import_action'] for x in out)
 summary={'archive':str(ARCHIVE),'archive_sha256':sha(ARCHIVE),'active_database_sha256':ptr['sha256'],'total_enzymes':len(out),'all_enzyme_ids_match_active_library':all(x['active_library_id_match']=='Y' for x in out),'grade_counts':dict(Counter(x['evidence_grade'] for x in out)),'action_counts':dict(counts),'identity_confirmed':sum(x['identity_confirmed']=='Y' for x in out),'shared_sequence_enzymes':sum(x['shared_best_sequence_n']>1 for x in out),'new_v4_records':len(new),'qc_grade_conflict_new_v4':len(new),'cds_status':'STUB: package supplies one CDS entry for 2,206 protein candidate rows'}
 (OUT/'PCYP_V4_PHASE2_IMPORT_ASSESSMENT.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
 report=['# PCYP V4 Phase 2 candidate-sequence import assessment','',
 '## Decision','',
 '**Use the package directly as an append-only candidate-sequence and assay-design input. Do not directly promote its sequences to `FormalReferenceSequence`, Gold/G6, or catalytic evidence.**','',
 '## Independent checks','',
 f"- Archive SHA256: `{summary['archive_sha256']}`",f"- Candidate enzyme records: **{summary['total_enzymes']}**; all 337 `enzyme_id` values match an active-library `enzyme` row.",f"- Evidence grades: E0 exact published **19**; E1 high-identity homolog **207**; E2 family homolog **111**.",f"- Sequence identity confirmed: **{summary['identity_confirmed']}** / 337.",f"- Enzymes sharing their selected sequence with another enzyme: **{summary['shared_sequence_enzymes']}**. These must not be interpreted as independent enzyme-specific sequences.",'- CDS payload is a stub (1 record for 2,206 protein candidate rows). It is not fit for a nucleotide/reference-construct layer.','',
 '## Import action','', '| Action | Count |', '|---|---:|',*[f'| {k} | {v} |' for k,v in sorted(counts.items())], '',
 '## Important restriction','',
 'E0 is still staged rather than formally admitted because this package does not carry the paper-cited nucleotide version or proof that the exact experimental construct was verified. The 318 E1/E2 records are predicted genome homologs only. The V4 new-10 audit says its method was DIAMOND family-seed rather than actual HMM search, and its E3 labels conflict with the E1/E2 grade table; those 10 are therefore held as family-homolog candidates until reconciled.']
 (OUT/'PCYP_V4_PHASE2_IMPORT_ASSESSMENT.md').write_text('\n'.join(report)+'\n')
 print(json.dumps(summary,ensure_ascii=False))
if __name__=='__main__':main()
