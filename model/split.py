import numpy as np,pandas as pd
from pathlib import Path
Path('splits').mkdir(exist_ok=True)
report=[]
def choose(pool,seed):
 rng=np.random.default_rng(seed)
 g,ix=np.unique(keys[pool],return_inverse=True)
 counts=np.eye(len(g))[ix].T@Y[pool]
 sizes=np.bincount(ix)
 mask=rng.random((40000 if t=='T2' else 6000,len(g)))<target/len(pool)
 n=mask@sizes
 hits=mask@counts
 total=counts.sum(0)
 cost=100*(n/target-1)**2+((hits-total*target/len(pool))**2/(total+1)).sum(1)
 cost+=20*(hits==0).sum(1)+10000*(hits>=total).sum(1)
 cost[n<target*.65]=np.inf
 i=cost.argmin()
 assert cost[i]<10000
 return pool[mask[i,ix]],pool[~mask[i,ix]]
for t in ['T1','T2','T3']:
 u=pd.read_csv('data/'+t.lower()+'_units.tsv',sep='\t',keep_default_na=False)
 assert u.unit.is_unique and u.scaffold.nunique()>1
 Y=(u.families.str.get_dummies(sep=';') if t=='T2' else pd.get_dummies(u.label) if t=='T3' else pd.get_dummies(u.sites.str.contains(';'))).to_numpy(float)
 target=12 if t=='T2' else round(len(u)*.1)
 for sc,col in [('random','unit'),('scaffold','scaffold'),('enzyme80','cluster')]:
  if col not in u:continue
  keys=u[col].to_numpy()
  te,dev=choose(np.arange(len(u)),314159)
  z=u[['unit',col]].copy() if col!='unit' else u[['unit']].assign(group=u.unit)
  z.columns=['unit','group']
  for seed in [7,13,42,88,2024]:
   va,tr=choose(dev,seed)
   z[str(seed)]='train'
   z.loc[va,str(seed)]='val';z.loc[te,str(seed)]='test'
   assert z.groupby('group')[str(seed)].nunique().max()==1
   report.append([t,sc,seed,len(tr),len(va),len(te),*['/'.join(map(str,Y[x].sum(0).astype(int))) for x in (tr,va,te)]])
  z.to_csv(f'splits/{t}_{sc}.tsv',sep='\t',index=False)
pd.DataFrame(report,columns='task scheme seed train val test train_counts val_counts test_counts'.split()).to_csv('splits/counts.tsv',sep='\t',index=False)
