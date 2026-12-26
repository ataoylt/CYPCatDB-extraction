"""Compute final production gate from independently completed HUMAN gold, never AI reviews."""
from pathlib import Path
import csv,json,collections,hashlib
ROOT=Path(__file__).resolve().parents[1];O=ROOT/'outputs/PCYPCatDB_final_validation35_20261102'
def read(p):return json.loads(p.read_text())
def rows(p):return list(csv.DictReader(p.open(),delimiter='\t')) if p.exists() else []
def evaluate():
 reference_path=ROOT/'outputs/final35_human_signoff_reconciliation_20261102/HUMAN_SIGNOFF_PROVENANCE.json'
 reference=read(reference_path) if reference_path.exists() else {}
 signed_scope=reference.get('scope',{})
 signed_papers=signed_scope.get('original_paper_scientific_classifications',0);signed_facts=signed_scope.get('original_experimental_facts',0)
 criteria=read(O/'ACCEPTANCE_CRITERIA_LOCKED.json');sample=read(O/'FINAL35_SAMPLE_LOCKED.json');wanted={r['document_key'] for r in sample};errors=[]
 gold=[r for r in rows(O/'HUMAN_GOLD_BLIND/HUMAN_GOLD_FACTS.tsv') if r.get('gold_fact_id')]
 completion=rows(O/'HUMAN_GOLD_BLIND/HUMAN_DOCUMENT_COMPLETENESS.tsv')
 completed={r['document_key'] for r in completion if r.get('whole_document_annotation_complete')=='Y' and r.get('excluded_passages_also_checked')=='Y' and r.get('reviewer') and r.get('review_date')}
 if completed!=wanted:errors.append('INDEPENDENT_HUMAN_COMPLETENESS_NOT_35_OF_35')
 ids=[r['gold_fact_id'] for r in gold]
 if len(ids)!=len(set(ids)):errors.append('DUPLICATE_GOLD_FACT_IDS')
 if any(r.get('annotation_status')!='COMPLETE' or not r.get('reviewer') or not r.get('review_date') for r in gold):errors.append('GOLD_FACTS_NOT_HUMAN_SIGNED')
 if any(r.get('reviewer','').strip().casefold() in ['chatgpt','deepseek','ai','codex'] for r in gold+completion):errors.append('AI_NOT_INDEPENDENT_HUMAN_REVIEWER')
 source_ids=collections.defaultdict(set)
 for r in rows(O/'HUMAN_GOLD_BLIND/ALL_ORIGINAL_EVIDENCE.tsv'):source_ids[r['document_key']].add(r.get('id') or r.get('evidence_id'))
 for g in gold:
  try:
   ev=json.loads(g.get('field_evidence_ids',''))
   if not isinstance(ev,dict):raise ValueError()
   for field in ['enzyme','substrate','product']:
    if g.get(field) and (not ev.get(field) or any(i not in source_ids[g['document_key']] for i in ev[field])):raise ValueError()
  except (ValueError,KeyError,TypeError):errors.append('GOLD_FIELD_EVIDENCE_INVALID:'+g['gold_fact_id'])
 predictions=rows(O/'EFFECTIVE_FACTS_NOT_ADMITTED.tsv') if (O/'EFFECTIVE_FACTS_NOT_ADMITTED.tsv').exists() else rows(O/'EXPERIMENT_FACTS_AI_INTERPRETATIONS_NOT_ADMITTED.tsv');eligible={r['fact_id'] for r in predictions if r.get('machine_status')=='AI_TEXT_BOUND_CANDIDATE'}
 adjud=[r for r in rows(O/'ADJUDICATED_FACT_MATCHES_PENDING.tsv') if r.get('predicted_fact_id') and r.get('reviewer') and r.get('review_date')]
 checked={r['predicted_fact_id'] for r in adjud}
 if not eligible.issubset(checked):errors.append('NOT_ALL_ELIGIBLE_PREDICTIONS_HUMAN_ADJUDICATED')
 if len([r['predicted_fact_id'] for r in adjud])!=len(checked):errors.append('DUPLICATE_PREDICTION_ADJUDICATION')
 valid_gold=set(ids);matched={r['gold_fact_id'] for r in adjud if r.get('decision')=='MATCH' and r['predicted_fact_id'] in eligible and r['gold_fact_id'] in valid_gold}
 matched_rows=[r for r in adjud if r.get('decision')=='MATCH' and r['predicted_fact_id'] in eligible and r['gold_fact_id'] in valid_gold]
 if len(matched_rows)!=len(matched):errors.append('DUPLICATE_EXPERIMENT_PREDICTIONS_FOR_SAME_GOLD')
 critical=[r for r in adjud if r.get('critical_error_type') not in ['', 'NONE'] and r['predicted_fact_id'] in eligible]
 if critical:errors.append('CRITICAL_MEMBER_STRAIN_DIRECTION_OR_POLARITY_ERRORS')
 # No invented zero recall / perfect precision while the gold is absent.
 ready=completed==wanted and bool(gold) and eligible.issubset(checked)
 precision=len(matched)/len(eligible) if ready and eligible else None
 recall=len(matched)/len(valid_gold) if ready and valid_gold else None
 if precision is None or precision<criteria['human_precision_min']:errors.append('HUMAN_PRECISION_UNMEASURED_OR_BELOW_THRESHOLD')
 if recall is None or recall<criteria['human_recall_min']:errors.append('HUMAN_RECALL_UNMEASURED_OR_BELOW_THRESHOLD')
 run=read(O/'PILOT_RUN_SUMMARY.json') if (O/'PILOT_RUN_SUMMARY.json').exists() else {}
 if run.get('extraction_complete')!=35:errors.append('35_PAPER_EXTRACTION_NOT_COMPLETE')
 if run.get('mean_tokens_per_expected_paper',float('inf'))>criteria['mean_new_tokens_per_paper_max']:errors.append('MEAN_TOKEN_COST_ABOVE_PREDEFINED_THRESHOLD')
 if run.get('returned_tokens',0)>criteria['pilot_returned_token_budget_max']:errors.append('PILOT_TOKEN_BUDGET_EXCEEDED')
 attpath=O/'HUMAN_GOLD_SIGNOFF.json';att=read(attpath) if attpath.exists() else {}
 if not (att.get('independence_attested') is True and att.get('reviewer') and att.get('review_date') and att.get('all35_and_adjudication_complete') is True):errors.append('FULL_EXPERIMENT_LEVEL_GOLD_AND_ADJUDICATION_SIGNOFF_PENDING') if signed_facts else errors.append('HUMAN_GOLD_INDEPENDENCE_SIGNOFF_MISSING')
 local=read(O/'VERBATIM_VALIDATION.json') if (O/'VERBATIM_VALIDATION.json').exists() else {}
 if not local.get('all_passed'):errors.append('VERBATIM_POLICY_OR_LOCAL_VALIDATION_NOT_COMPLETE')
 result={'human_precision':precision,'human_recall':recall,'critical_errors':len(critical) if ready else None,'critical_error_review_complete':ready,'gold_facts':signed_facts if signed_facts else len(gold),'signed_paper_reference_count':signed_papers,'signed_original_fact_reference_count':signed_facts,'exhaustive_scoring_gold_facts':len(gold),'original_signoff_provenance':str(reference_path),'independently_complete_papers':len(completed),'eligible_predictions':len(eligible),'blocked_reasons':sorted(set(errors)),'allow_full888':not errors,'formal_release_allowed':False,'AI_verification_used_as_gold':False}
 (O/'FULL_EXECUTION_GATE.json').write_text(json.dumps(result,ensure_ascii=False,indent=2));return result
if __name__=='__main__':print(json.dumps(evaluate(),ensure_ascii=False,indent=2))
