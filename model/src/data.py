"""PRED3 data loading, splits, metrics."""
import numpy as np, pandas as pd, torch
from pathlib import Path

SEEDS = [7, 42, 2024, 13, 88]
HERE = Path(__file__).resolve().parent.parent
DATA = HERE / 'data'
RT_NAMES = ['RT1_hydroxylation', 'RT2_epoxidation', 'RT3_dehydrogenation',
            'RT4_sequential_oxidation', 'RT5_oxidative_dealkylation',
            'RT6_cyclization', 'RT7_oxidative_cleavage']

def _graphs(atom_feats, atom_ptr, ei, ef, eptr, sel_ptr, sel_n, sel_eptr=None, sel_en=None):
    """Return per-unit (x, edge_index, edge_attr) tensors."""
    out = []
    for i in range(len(sel_ptr)):
        p, c = int(sel_ptr[i]), int(sel_n[i])
        e0 = int(sel_eptr[i]) if sel_eptr is not None else None
        en = int(sel_en[i]) if sel_en is not None else None
        x = torch.from_numpy(atom_feats[p:p + c])
        e = torch.from_numpy(ei[:, e0:e0 + en] if e0 is not None else ei)
        f = torch.from_numpy(ef[e0:e0 + en] if e0 is not None else ef)
        out.append((x, e, f))
    return out

class T1Data:
    def __init__(self, device):
        u = pd.read_csv(DATA / 't1_units.tsv', sep='\t', keep_default_na=False)
        z = np.load(DATA / 't1_data.npz')
        self.units = u
        self.graphs = _graphs(z['atom_feats'], z['atom_ptr'], z['edge_index'], z['edge_feats'],
                              z['edge_ptr'], z['mol_atom_ptr'], z['mol_atom_n'],
                              z['mol_edge_ptr'], z['mol_edge_n'])
        ylens = [int(g[0].shape[0]) for g in self.graphs]
        flat = z['y']; off = 0
        self.y = []
        for L in ylens:
            self.y.append(torch.from_numpy(flat[off:off + L].astype(np.float32))); off += L
        assert off == len(flat), 'y length mismatch'
        z0 = np.load(DATA / 'input' / 'esm_embedding_400x480.npz', allow_pickle=True)
        self.esm = torch.tensor(z0['v'], dtype=torch.float32)
        self.esm_idx = torch.tensor(z['esm_idx'], dtype=torch.long)
        self.device = device
    def esm_of(self, idx):
        return self.esm[self.esm_idx[idx]]

class T2Data:
    def __init__(self, device):
        u = pd.read_csv(DATA / 't2_units.tsv', sep='\t', keep_default_na=False)
        z = np.load(DATA / 't2_data.npz')
        self.units = u
        self.families = sorted({f for fl in u.families for f in fl.split(';')})
        self.K = len(self.families)
        Y = np.zeros((len(u), self.K), dtype=np.float32)
        fmap = {f: j for j, f in enumerate(self.families)}
        for i, fl in enumerate(u.families):
            for f in fl.split(';'):
                Y[i, fmap[f]] = 1.0
        self.Y = torch.tensor(Y)
        self.graphs = _graphs(z['atom_feats'], z['atom_ptr'], z['edge_index'], z['edge_feats'],
                              z['edge_ptr'], z['atom_ptr'][:-1], np.diff(z['atom_ptr']),
                              z['edge_ptr'][:-1], np.diff(z['edge_ptr']))
        self.sub_ids = z['sub_mol']; self.prod_ids = z['prod_mol']
        self.fp = np.concatenate([z['fp_sub'], z['fp_prod'], z['fp_prod'] - z['fp_sub']], 1)
        self.device = device

class T3Data:
    def __init__(self, device):
        u = pd.read_csv(DATA / 't3_units.tsv', sep='\t', keep_default_na=False)
        z = np.load(DATA / 't3_data.npz')
        self.units = u
        self.classes = sorted(u.label.unique())
        self.C = len(self.classes)
        self.label = torch.tensor([self.classes.index(x) for x in u.label], dtype=torch.long)
        self.graphs = _graphs(z['atom_feats'], z['atom_ptr'], z['edge_index'], z['edge_feats'],
                              z['edge_ptr'], z['mol_ptr'], z['mol_n'], z['mol_edge_ptr'], z['mol_edge_n'])
        z0 = np.load(DATA / 'input' / 'esm_embedding_400x480.npz', allow_pickle=True)
        self.esm = torch.tensor(z0['v'], dtype=torch.float32)
        self.esm_idx = torch.tensor(z['esm_idx'], dtype=torch.long)
        self.device = device
    def esm_of(self, idx):
        return self.esm[self.esm_idx[idx]]

# ------------------------------------------------------------------ splits

def make_split(units, scheme, seed, task):
    z=pd.read_csv(DATA.parent/'splits'/f'{task}_{scheme}.tsv',sep='\t',keep_default_na=False)
    assert z.unit.tolist()==units.unit.tolist()
    key={'random':'unit','enzyme80':'cluster','scaffold':'scaffold'}[scheme]
    assert z.group.tolist()==units[key].tolist() and z.groupby('group')[str(seed)].nunique().max()==1
    return tuple(np.where(z[str(seed)]==k)[0] for k in ('train','val','test'))

def scheme_key(task, units, scheme):
    if scheme in ('random', 'alltrain'):
        return list(units.unit)
    if scheme == 'scaffold':
        return list(units.scaffold)
    if scheme == 'enzyme80':
        return list(units.cluster)
    raise ValueError(scheme)

# ------------------------------------------------------------------ metrics

def t1_metrics(probs, ys):
    """probs/ys: per-unit atom prob and label vectors."""
    from sklearn.metrics import average_precision_score, roc_auc_score
    top = {1: 0, 3: 0, 5: 0}
    site_rec = []
    allp, ally = [], []
    for p, y in zip(probs, ys):
        yn = y.numpy() if torch.is_tensor(y) else np.asarray(y)
        pn = p.numpy() if torch.is_tensor(p) else np.asarray(p)
        order = np.argsort(-pn)
        pos = set(np.where(yn > 0.5)[0])
        if pos:
            from math import comb
            def expected(k, recall=False):
                k=min(len(pn),k)
                cut=pn[order[k-1]]
                above=pn>cut
                tied=pn==cut
                good=int((yn[above]>0).sum())
                n=int(tied.sum()); h=int((yn[tied]>0).sum()); r=k-int(above.sum())
                if recall:return (good+r*h/n)/len(pos)
                return 1. if good else 1-comb(n-h,r)/comb(n,r)
            for k in top:top[k]+=expected(k)
            site_rec.append(expected(len(pos),True))
        allp.append(pn); ally.append(yn)
    ap = average_precision_score(np.concatenate(ally), np.concatenate(allp))
    au = roc_auc_score(np.concatenate(ally), np.concatenate(allp))
    return dict(top1=top[1] / len(ys), top3=top[3] / len(ys), top5=top[5] / len(ys),
                site_recall=float(np.mean(site_rec)) if site_rec else 0.0,
                auprc=float(ap), auroc=float(au))

def t2_metrics(Y_true, P, thr):
    """Y_true (N,K) np, P (N,K) prob np."""
    from sklearn.metrics import f1_score, precision_score, recall_score
    pred = (P >= thr).astype(int)
    out = dict(
        macro_f1=f1_score(Y_true, pred, average='macro', zero_division=0),
        micro_f1=f1_score(Y_true, pred, average='micro', zero_division=0))
    # Recall@k / MRR based on ranking of probabilities
    r1, r3, mrr = [], [], []
    for yt, p in zip(Y_true, P):
        order = np.argsort(-p)
        pos = set(np.where(yt > 0.5)[0])
        if not pos:
            continue
        ranks = [int(np.where(order == t)[0][0]) + 1 for t in pos]
        r1.append(len(set(order[:1]) & pos)/len(pos))
        r3.append(len(set(order[:3]) & pos)/len(pos))
        mrr.append(1.0 / min(ranks))
    out.update(recall_at_1=float(np.mean(r1)) if r1 else 0.0,
               recall_at_3=float(np.mean(r3)) if r3 else 0.0,
               mrr=float(np.mean(mrr)) if mrr else 0.0)
    return out

def t3_metrics(y_true, y_pred):
    from sklearn.metrics import f1_score, balanced_accuracy_score, matthews_corrcoef
    return dict(
        macro_f1=f1_score(y_true, y_pred, labels=np.arange(5), average='macro', zero_division=0),
        balanced_accuracy=balanced_accuracy_score(y_true, y_pred),
        mcc=matthews_corrcoef(y_true, y_pred))
