#!/usr/bin/env python3
"""Pairwise sequence/structure/chemistry associations with bootstrap CIs."""
from __future__ import annotations
import argparse,csv,itertools,math,re
from pathlib import Path
from common import read_tsv,write_json,write_tsv

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,required=True);ap.add_argument('--chemical',type=Path,required=True)
 ap.add_argument('--sequence',type=Path,required=True);ap.add_argument('--structure',type=Path);ap.add_argument('--out',type=Path,required=True)
 ap.add_argument('--bootstrap',type=int,default=2000);ap.add_argument('--permutations',type=int,default=2000);ap.add_argument('--seed',type=int,default=20261201)
 a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
 try:
  import numpy as np
  from scipy.stats import spearmanr
  from rdkit import Chem,DataStructs
  from rdkit.Chem import rdFingerprintGenerator, Descriptors
 except ImportError as e: raise SystemExit('numpy, scipy and RDKit are required') from e
 ev=[r for r in read_tsv(a.input/'events.tsv') if r['joint_eligible']=='Y']; byseq={r['sequence_sha256']:r for r in ev}
 seq_of_event={r['event_id']:r['sequence_sha256'] for r in ev}; events_by_seq={}
 for r in ev: events_by_seq.setdefault(r['sequence_sha256'],[]).append(r)
 seqsim={}
 with (a.sequence/'mmseqs_all_vs_all.tsv').open() as f:
  for r in csv.reader(f,delimiter='\t'):
   if len(r)<3: continue
   q=r[0].split('|')[0];t=r[1].split('|')[0]
   try:
    value=float(r[2]); value=value/100.0 if value>1.0 else value
    seqsim[tuple(sorted((q,t)))]=max(seqsim.get(tuple(sorted((q,t))),0),value)
   except ValueError: pass
 gen=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=True)
 fps={r['event_id']:gen.GetFingerprint(Chem.MolFromSmiles(r['substrate_smiles'])) for r in ev if Chem.MolFromSmiles(r['substrate_smiles'])}
 tmsim={}
 if a.structure and (a.structure/'tmalign_pairs.tsv').exists():
  structures={r['structure_id']:r for r in read_tsv(a.input/'structures.tsv')}
  for r in read_tsv(a.structure/'tmalign_pairs.tsv'):
   s1=structures.get(r['structure_id_1'],{}).get('sequence_id');s2=structures.get(r['structure_id_2'],{}).get('sequence_id')
   if s1 and s2 and r.get('tm_score_max'):
    tmsim[tuple(sorted((s1,s2)))]=float(r['tm_score_max'])
 pairs=[]
 for x,y in itertools.combinations(ev,2):
  if x['event_id'] not in fps or y['event_id'] not in fps: continue
  si=seqsim.get(tuple(sorted((x['sequence_sha256'],y['sequence_sha256']))))
  if si is None: continue
  cs=float(DataStructs.TanimotoSimilarity(fps[x['event_id']],fps[y['event_id']]))
  tm=tmsim.get(tuple(sorted((x['sequence_sha256'],y['sequence_sha256']))))
  pairs.append({'event_id_1':x['event_id'],'event_id_2':y['event_id'],'sequence_identity':si,'structure_tm_score':tm if tm is not None else '',
   'substrate_tanimoto':cs,'same_reaction_type':int(x['reaction_type']==y['reaction_type']),
   'same_kingdom':int(x['kingdom_group']==y['kingdom_group'])})
 write_tsv(a.out/'event_pair_features.tsv',pairs)
 rng=np.random.default_rng(a.seed)
 def test(rows,xname,yname):
  x=np.array([float(r[xname]) for r in rows if r.get(xname) not in {'',None} and r.get(yname) not in {'',None}]);
  y=np.array([float(r[yname]) for r in rows if r.get(xname) not in {'',None} and r.get(yname) not in {'',None}])
  if len(x)<10:
   return {'x':xname,'y':yname,'n_pairs':len(x),'status':'INSUFFICIENT_N'}
  if len(np.unique(x))<2 or len(np.unique(y))<2:
   return {'x':xname,'y':yname,'n_pairs':len(x),'status':'INSUFFICIENT_VARIATION'}
  obs=float(spearmanr(x,y).statistic)
  boots=[]
  for _ in range(a.bootstrap):
   idx=rng.integers(0,len(x),len(x));z=spearmanr(x[idx],y[idx]).statistic
   if not math.isnan(z):boots.append(float(z))
  perm=sum(abs(float(spearmanr(x,rng.permutation(y)).statistic))>=abs(obs) for _ in range(a.permutations))
  if not boots:
   return {'x':xname,'y':yname,'n_pairs':len(x),'status':'BOOTSTRAP_UNDEFINED','spearman_rho':obs}
  return {'x':xname,'y':yname,'n_pairs':len(x),'status':'OK','spearman_rho':obs,'bootstrap_ci_low':float(np.quantile(boots,.025)),
   'bootstrap_ci_high':float(np.quantile(boots,.975)),'permutation_p':(perm+1)/(a.permutations+1),'bootstrap_n':a.bootstrap,'permutations':a.permutations}
 results=[]
 if len(pairs)>=10:
  results=[test(pairs,'sequence_identity','substrate_tanimoto'),test(pairs,'sequence_identity','same_reaction_type')]
  struct_pairs=[r for r in pairs if r.get('structure_tm_score') not in {'',None}]
  if len(struct_pairs)>=10: results.append(test(struct_pairs,'structure_tm_score','substrate_tanimoto'))

 # P2Rank top-pocket descriptors are parsed defensively because column names vary by release.
 pocket_rows=[]
 if a.structure and (a.structure/'p2rank').exists():
  structures=read_tsv(a.input/'structures.tsv')
  for s in structures:
   files=[p for p in (a.structure/'p2rank').rglob('*predictions.csv') if s['structure_id'] in str(p)]
   if not files: continue
   with files[0].open() as f:
    rr=list(csv.DictReader(f,skipinitialspace=True))
   if not rr: continue
   top=rr[0]; norm={re.sub(r'[^a-z0-9]+','_',k.lower()).strip('_'):v for k,v in top.items() if k}
   def num(*names):
    for n in names:
     if norm.get(n) not in {'',None}:
      try:return float(norm[n])
      except ValueError:pass
    return ''
   pocket_rows.append({'structure_id':s['structure_id'],'sequence_id':s['sequence_id'],'enzyme_id':s['enzyme_id'],
     'top_pocket_score':num('score'),'top_pocket_probability':num('probability','prob'),
     'top_pocket_sas_points':num('sas_points','saspoint_count'),'top_pocket_surface_atoms':num('surf_atoms','surface_atoms'),
     'source_file':str(files[0])})
 write_tsv(a.out/'pocket_features.tsv',pocket_rows,
  ['structure_id','sequence_id','enzyme_id','top_pocket_score','top_pocket_probability','top_pocket_sas_points','top_pocket_surface_atoms','source_file'])
 pocket_by_seq={r['sequence_id']:r for r in pocket_rows}
 event_pockets=[]
 for r in ev:
  p=pocket_by_seq.get(r['sequence_sha256']);m=Chem.MolFromSmiles(r['substrate_smiles'])
  if not p or not m:continue
  event_pockets.append({**p,'event_id':r['event_id'],'substrate_mw':float(Descriptors.MolWt(m)),
    'substrate_heavy_atoms':m.GetNumHeavyAtoms(),'reaction_type':r['reaction_type']})
 if len(event_pockets)>=10:
  for feature in ('top_pocket_score','top_pocket_probability','top_pocket_sas_points','top_pocket_surface_atoms'):
   usable=[r for r in event_pockets if r.get(feature) not in {'',None}]
   if len(usable)>=10:
    results.append(test(usable,feature,'substrate_mw'));results.append(test(usable,feature,'substrate_heavy_atoms'))
 write_tsv(a.out/'association_results.tsv',results)
 write_json(a.out/'association_summary.json',{'eligible_events':len(ev),'event_pairs':len(pairs),'tests':len(results),
  'structure_pairs':len([r for r in pairs if r.get('structure_tm_score') not in {'',None}]),'pocket_feature_rows':len(pocket_rows),
  'unit_of_resampling':'event pair or event, depending on test','seed':a.seed,
  'warning':'pairwise observations are not fully independent; bootstrap is descriptive robustness analysis'})
if __name__=='__main__':main()

