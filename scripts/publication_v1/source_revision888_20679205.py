from source_decision_store import Store
s=Store()
with s.paper('20679205'):
 rows=s.c.execute("select fact_id from ai_fact_candidate where document_key='PMID:20679205' and fact_id not in (select fact_id from scientific_fact_decision)").fetchall()
 for row in rows:
  fid=row[0]
  if fid=='0a1e6ce20783c1701e823ee7':
   changes=dict(extracted_expression_host='Glycine max suspension cells, variety Davis (native transcript assay; no heterologous expression)',extracted_source_taxon='Glycine max',extracted_accession='D83968',extracted_locator='Results p14923; Fig.5 p14924; PCR Analysis p14925')
   state='TRANSCRIPT_RESULT_TEXT_SUPPORTED_VISUAL_REVIEWED';reason='Fig5 original PDF visually read: CYP93A1 transcript increases at 2–4 h after 25 nM GmSubPep versus systemin; ELF1B normalization and three biological replicates. Elicitor is not a catalytic substrate. No CYP construct, substrate-product conversion or enzyme assay; no formal reaction admission. Primer Table S1 remains unread.';anchors=[('To elucidate the possible involvement','began to decline at 8 h.')]
  elif fid=='abeba49405afc5ec0a43209c':
   changes=dict(kind='EXPRESSION_CONTEXT');state='CONTEXT_RETAINED';reason='Abstract summarizes the transcript experiment, not a separate catalytic reaction. Phytoalexin functional attribution cites Suzuki1996; no substrate/product identified here.';anchors=[('Although transcription of Glyma18g48580','plant defense mechanisms.')]
  elif fid=='663beffdd47b120a474883e2':
   changes=dict(kind='EXPRESSION_CONTEXT',extracted_locator='p14923 Fig S6 reference; hormone methods p14924');state='TRANSCRIPT_RESULT_TEXT_SUPPORTED_SI_PENDING';reason='Hormone/wounding comparator expression, not genetic perturbation or catalysis. Fig S6 and primer Table S1 not obtained; do not assign individual CYP93A1 hormone responses from the collective statement.';anchors=[('Hormones that are known regulators','defense responses (Fig. S6).')]
  else:
   changes={};state='NON_CYP_OBSERVATION_RETAINED';reason='Subtilase sequence/domain annotation and peptide precursor, not CYP catalysis. Text alternates Glyma18g48480/48580; full sequence Fig S2 remains unread; preserve unresolved construct identity rather than infer a CYP reaction.';anchors=[('The peptide sequence identiﬁed','(Fig. 3A). The sequence')]
  s.decide(fid,'20679205',changes,state,reason,anchors)
s.finish()
