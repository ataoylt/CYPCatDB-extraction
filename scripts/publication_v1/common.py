from workdb import record,reading,connect
Y='SUPPORTED';U='UNRESOLVED';N='CONTRADICTED'
limit='Named reaction only. Frozen isomeric graphs and complete tagged/truncated assay construct have not been independently verified. AI-assisted decision, not human signoff.'
si='Main-text experimental evidence checked; SI not independently reviewed yet. No SI-only structure/construct assertion.'
def put(pm,ids,g,axes,assay,loc,finding,boundary=limit,reason='',dispute='N'):
 record(pm,['PCYP_EVT_'+x for x in ids.split()],g,axes,assay,loc,finding,boundary,si,reason,dispute)
