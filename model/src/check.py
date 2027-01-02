from train import *
torch.set_num_threads(1)
for task,cls in zip(['T1','T2','T3'],[T1Data,T2Data,T3Data]):
 d=cls(DEV);u=d.units
 assert u.scaffold.nunique()>1
 if task=='T2':assert d.K==5
 else:
  with np.load(DATA/'input/esm_embedding_400x480.npz',allow_pickle=True) as z:
   assert list(z['keys'][d.esm_idx.numpy()])==list(u.ref)
 if task=='T3':assert d.C==5
 for scheme in globals()[task+'_HOLDOUT']:
  tests=set()
  for seed in SEEDS:
   tr,va,te=make_split(u,scheme,seed,task)
   assert min(len(tr),len(va),len(te))>0 and len(tr)+len(va)+len(te)==len(u)
   tests.add(tuple(te))
  assert len(tests)==1
 print(task,len(u),u.scaffold.nunique())
assert abs(t1_metrics([np.ones(5)],[np.array([1,0,0,0,0])])['top3']-.6)<1e-8
assert t3_metrics([0],[0])['macro_f1']==.2
print('CHECK OK')
with torch.no_grad():
 for task,cls in zip(['T1','T2','T3'],[T1Data,T2Data,T3Data]):
  d=cls(DEV);idx=np.arange(2)
  for name in globals()[task+'_MODELS']:
   if name.endswith(('XGB','LR')):continue
   if task=='T1':
    m=AtomMLP() if name=='Atom-MLP' else T1NN(name.split('-')[0],AF,EF,'ESM2' in name)
    q=torch.cat(predict_t1(m.to(DEV),d,idx)).numpy()
   elif task=='T2':
    m=T2DualSimple('GCN' if name=='DualGCN' else 'MPNN',AF,EF,5)
    q=t2_predict(m.to(DEV),name,d,idx)
   else:
    m=T3NN('MPNN' if name.startswith('Max') else name.split('-')[0],AF,EF,True,5,'max' if name.startswith('Max') else 'mean')
    q=t3_predict(m.to(DEV),d,idx,True)
   assert np.isfinite(q).all()
   print(name,q.shape)
