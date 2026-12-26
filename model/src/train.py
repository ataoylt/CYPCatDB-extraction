import argparse, json, math, sys, time
from pathlib import Path
import numpy as np, pandas as pd, torch
import torch.nn as nn
from sklearn.model_selection import GroupKFold
sys.path.insert(0, str(Path(__file__).resolve().parent))
from data import (T1Data, T2Data, T3Data, SEEDS, DATA, make_split, scheme_key,
                  t1_metrics, t2_metrics, t3_metrics)
from models import T1NN, AtomMLP, T2DualSimple, T3NN, pool_atoms

ROOT = Path(__file__).resolve().parent.parent
RUNS = ROOT / 'runs'
DEV = 'cuda' if torch.cuda.is_available() else 'cpu'
AF, EF = 43, 8
MAX_EPOCH, PATIENCE, BATCH = 200, 20, 32
LR, WD = 1e-3, 1e-4

# Five distinct models per task; the three 5-sets share no model name.
# T1 = atom-level site; T2 = dual-molecule family; T3 = graph-level type.
T1_MODELS = ['GAT-ESM2', 'MPNN-ESM2', 'GAT', 'Atom-MLP', 'Atom-XGB']
T2_MODELS = ['DualMPNN', 'DualGCN', 'MPNN-Sub', 'ECFP-diff-XGB', 'ECFP-diff-LR']
T3_MODELS = ['GCN-ESM2', 'SAGE-ESM2', 'MaxPool-MPNN-ESM2', 'ECFP-ESM2-XGB', 'ECFP-ESM2-LR']
assert len(T1_MODELS) == len(T2_MODELS) == len(T3_MODELS) == 5
assert len(set(T1_MODELS)) == 5 and len(set(T2_MODELS)) == 5 and len(set(T3_MODELS)) == 5
assert not (set(T1_MODELS) & set(T2_MODELS) & set(T3_MODELS) or
            set(T1_MODELS) & set(T2_MODELS) or
            set(T1_MODELS) & set(T3_MODELS) or
            set(T2_MODELS) & set(T3_MODELS))
T1_SCHEMES = []
T2_SCHEMES = []
T3_SCHEMES = []
T1_HOLDOUT = ['random', 'scaffold', 'enzyme80']
T2_HOLDOUT = ['random', 'scaffold']
T3_HOLDOUT = ['random', 'scaffold', 'enzyme80']

def set_seed(s):
    np.random.seed(s); torch.manual_seed(s); torch.cuda.manual_seed_all(s)

def jclean(d):
    out = {}
    for k, v in d.items():
        if isinstance(v, (np.floating,)):
            out[k] = float(v)
        elif isinstance(v, (np.integer,)):
            out[k] = int(v)
        elif isinstance(v, (list, tuple)):
            out[k] = list(v)
        else:
            out[k] = v
    return out

def collate(graphs, idx):
    """Concatenate unit graphs into one batch graph; return tensors + layout."""
    xs, es, fs, ptr, ns, off = [], [], [], [0], [], 0
    for i in idx:
        x, e, f = graphs[i]
        xs.append(x); es.append(e + off); fs.append(f)
        c = x.shape[0]; ptr.append(ptr[-1] + c); ns.append(c); off += c
    return (torch.cat(xs), torch.cat(es, 1).contiguous(), torch.cat(fs),
            ptr[:-1], ns, off)

# ------------------------------------------------------------------ NN epochs

def train_t1_model(model_name, data, tr, va, seed, max_epoch=MAX_EPOCH, early_stop=True):
    set_seed(seed)
    use_esm = 'ESM2' in model_name
    enc = 'GAT' if model_name.startswith('GAT') else ('MPNN' if model_name.startswith('MPNN') else 'GCN')
    if model_name == 'Atom-MLP':
        model = AtomMLP().to(DEV)
    else:
        model = T1NN(enc, AF, EF, use_esm).to(DEV)
    n_atoms_tr = sum(data.graphs[i][0].shape[0] for i in tr)
    n_pos = sum(float(data.y[i].sum()) for i in tr)
    pw = min(max((n_atoms_tr - n_pos) / max(n_pos, 1.0), 1.0), 10.0)
    crit = nn.BCEWithLogitsLoss(pos_weight=torch.tensor([pw], device=DEV))
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WD)
    best, best_state, bad, best_ep = -1, None, 0, 0
    order = list(tr)
    for ep in range(max_epoch):
        np.random.default_rng(seed + ep).shuffle(order)
        model.train()
        for b in range(0, len(order), BATCH):
            idx = order[b:b + BATCH]
            x, ei, ef, ptr, ns, n = collate(data.graphs, idx)
            model.set_layout(ptr, ns)
            logit = model(x.to(DEV), ei.to(DEV), ef.to(DEV), n,
                          data.esm_of(idx).to(DEV))
            y = torch.cat([data.y[i] for i in idx]).to(DEV).unsqueeze(-1)
            loss = crit(logit, y)
            opt.zero_grad(); loss.backward(); opt.step()
        if not early_stop:
            best_ep = ep + 1
            continue
        v = eval_t1(model, data, va)
        if v > best + 1e-5:
            best, bad, best_ep = v, 0, ep + 1
            best_state = {k: t.detach().clone() for k, t in model.state_dict().items()}
        else:
            bad += 1
            if bad >= PATIENCE:
                break
    if early_stop and best_state is not None:
        model.load_state_dict(best_state)
    return model, best, best_ep

@torch.no_grad()
def predict_t1(model, data, idx):
    model.eval()
    probs, ys = [], []
    for b in range(0, len(idx), BATCH):
        sub = idx[b:b + BATCH]
        x, ei, ef, ptr, ns, n = collate(data.graphs, sub)
        model.set_layout(ptr, ns)
        logit = model(x.to(DEV), ei.to(DEV), ef.to(DEV), n, data.esm_of(sub).to(DEV))
        p = torch.sigmoid(logit).squeeze(-1).cpu()
        o = 0
        for c in ns:
            probs.append(p[o:o + c]); o += c
    return probs

def eval_t1(model, data, idx):
    probs = predict_t1(model, data, idx)
    return t1_metrics(probs, [data.y[i] for i in idx])['top3']

# ------------------------------------------------------------------ T2 NN

def encode_pool(enc, graphs, ids):
    x, ei, ef, ptr, ns, n = collate(graphs, ids)
    h = enc(x.to(DEV), ei.to(DEV), ef.to(DEV), n)
    return pool_atoms(h, torch.tensor(ptr, device=DEV),
                      torch.tensor(ns, device=DEV))[0]

def train_t2_model(model_name, data, tr, va, seed, early_stop=True, max_epoch=MAX_EPOCH):
    set_seed(seed)
    K = data.K
    if model_name == 'DualMPNN':
        model = T2DualSimple('MPNN', AF, EF, K).to(DEV)
    elif model_name == 'DualGCN':
        model = T2DualSimple('GCN', AF, EF, K).to(DEV)
    else:  # MPNN-Sub: substrate branch only
        model = T2DualSimple('MPNN', AF, EF, K).to(DEV)
    crit = nn.BCEWithLogitsLoss(pos_weight=t2_pos_weight(data, tr))
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WD)
    order = list(tr); best, best_state, bad, best_ep = -1, None, 0, 0
    for ep in range(max_epoch):
        np.random.default_rng(seed + ep).shuffle(order)
        model.train()
        for b in range(0, len(order), BATCH):
            idx = order[b:b + BATCH]
            logits = t2_forward(model, model_name, data, idx)
            y = data.Y[idx].to(DEV)
            loss = crit(logits, y)
            opt.zero_grad(); loss.backward(); opt.step()
        if not early_stop:
            best_ep = ep + 1
            continue
        v = eval_t2(model, model_name, data, va)[0]
        if v > best + 1e-5:
            best, bad, best_ep = v, 0, ep + 1
            best_state = {k: t.detach().clone() for k, t in model.state_dict().items()}
        else:
            bad += 1
            if bad >= PATIENCE:
                break
    if early_stop and best_state is not None:
        model.load_state_dict(best_state)
    return model, best, best_ep

def t2_forward(model, name, data, idx):
    if name in ('DualMPNN', 'DualGCN'):
        hs = encode_pool(model.enc, data.graphs, [data.sub_ids[i] for i in idx])
        hp = encode_pool(model.enc, data.graphs, [data.prod_ids[i] for i in idx])
    else:  # MPNN-Sub
        hs = encode_pool(model.enc, data.graphs, [data.sub_ids[i] for i in idx])
        hp = hs
    return model(hs, hp)

@torch.no_grad()
def t2_predict(model, name, data, idx):
    model.eval()
    out = []
    for b in range(0, len(idx), BATCH):
        out.append(torch.sigmoid(t2_forward(model, name, data, idx[b:b + BATCH])).cpu())
    return torch.cat(out).numpy() if out else np.zeros((0, data.K))

def eval_t2(model, name, data, idx):
    P = t2_predict(model, name, data, idx)
    if len(idx) == 0:
        return 0.0, None
    Y = data.Y[idx].numpy()
    m = t2_metrics(Y, P, 0.5)
    return m['macro_f1'], (Y, P)

def t2_pos_weight(data, tr):
    Y = data.Y[tr].numpy()
    pos = Y.sum(0); neg = len(Y) - pos
    w = np.clip(neg / np.maximum(pos, 1), 1, 10)
    return torch.tensor(w, dtype=torch.float32, device=DEV)

# ------------------------------------------------------------------ T3 NN

def train_t3_model(model_name, data, tr, va, seed, max_epoch=MAX_EPOCH, early_stop=True):
    set_seed(seed)
    use_esm = 'ESM2' in model_name
    if model_name == 'GCN-ESM2':
        model = T3NN('GCN', AF, EF, True, data.C, pool='mean').to(DEV)
    elif model_name == 'SAGE-ESM2':
        model = T3NN('SAGE', AF, EF, True, data.C, pool='mean').to(DEV)
    elif model_name == 'MaxPool-MPNN-ESM2':
        model = T3NN('MPNN', AF, EF, True, data.C, pool='max').to(DEV)
    else:
        raise ValueError(model_name)
    y = data.label[tr].numpy()
    cnt = np.bincount(y, minlength=data.C).astype(float)
    w = len(y) / (data.C * np.maximum(cnt, 1))
    crit = nn.CrossEntropyLoss(weight=torch.tensor(w, dtype=torch.float32, device=DEV))
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WD)
    order = list(tr); best, best_state, bad, best_ep = -1, None, 0, 0
    for ep in range(max_epoch):
        np.random.default_rng(seed + ep).shuffle(order)
        model.train()
        for b in range(0, len(order), BATCH):
            idx = order[b:b + BATCH]
            x, ei, ef, ptr, ns, n = collate(data.graphs, idx)
            model.set_layout(ptr, ns)
            logits = model(x.to(DEV), ei.to(DEV), ef.to(DEV), n,
                           data.esm_of(idx).to(DEV) if use_esm else None)
            loss = crit(logits, data.label[idx].to(DEV))
            opt.zero_grad(); loss.backward(); opt.step()
        if not early_stop:
            best_ep = ep + 1
            continue
        v = eval_t3(model, data, va, use_esm)[0]
        if v > best + 1e-5:
            best, bad, best_ep = v, 0, ep + 1
            best_state = {k: t.detach().clone() for k, t in model.state_dict().items()}
        else:
            bad += 1
            if bad >= PATIENCE:
                break
    if early_stop and best_state is not None:
        model.load_state_dict(best_state)
    return model, best, best_ep

@torch.no_grad()
def t3_predict(model, data, idx, use_esm):
    model.eval()
    out = []
    for b in range(0, len(idx), BATCH):
        sub = idx[b:b + BATCH]
        x, ei, ef, ptr, ns, n = collate(data.graphs, sub)
        model.set_layout(ptr, ns)
        logits = model(x.to(DEV), ei.to(DEV), ef.to(DEV), n,
                       data.esm_of(sub).to(DEV) if use_esm else None)
        out.append(torch.softmax(logits, -1).cpu())
    return torch.cat(out).numpy() if out else np.zeros((0, data.C))

def eval_t3(model, data, idx, use_esm):
    P = t3_predict(model, data, idx, use_esm)
    if len(idx) == 0:
        return 0.0, None
    y = data.label[idx].numpy()
    m = t3_metrics(y, P.argmax(1))
    return m['macro_f1'], (y, P)

# ------------------------------------------------------------------ XGBoost / LR baselines

def fit_ovr_xgb(X, Y, seed, multiclass=False):
    from xgboost import XGBClassifier
    if multiclass:
        return XGBClassifier(n_estimators=400, max_depth=4, learning_rate=0.1,
                             subsample=0.9, colsample_bytree=0.9, tree_method='hist',
                             eval_metric='mlogloss', random_state=seed, verbosity=0).fit(X, Y)
    return XGBClassifier(n_estimators=400, max_depth=4, learning_rate=0.1,
                         subsample=0.9, colsample_bytree=0.9, tree_method='hist',
                         eval_metric='logloss', random_state=seed, verbosity=0,
                         scale_pos_weight=1.0)

def ovr_fit(mk, X, Y):
    """One-vs-rest with per-class fit; classes without positives predict 0."""
    ests = []
    for j in range(Y.shape[1]):
        y = Y[:, j]
        ests.append(mk().fit(X, y) if len(np.unique(y)) >= 2 else float(y[0]))
    return ests

def ovr_proba(ests, X, K):
    P = np.zeros((len(X), K))
    for j, e in enumerate(ests):
        if isinstance(e,float): P[:,j]=e
        else:
            P[:, j] = e.predict_proba(X)[:, 1]
    return P

# ------------------------------------------------------------------ one run

def one_run(task, model_name, scheme, seed):
    out = RUNS / task / model_name / scheme / f'seed{seed}'
    if (out / 'metrics.json').exists() and (out/'pred.npz').exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    if task == 'T1':
        data = T1Data(DEV); units = data.units
        keys = scheme_key('T1', units, scheme)
        tr, va, te = make_split(units, scheme, seed, task)
        cov = dict(train_units=len(tr), val_units=len(va), test_units=len(te),
                   fit_units=len(tr))
        if model_name == 'Atom-XGB':
            from xgboost import XGBClassifier
            set_seed(seed)
            def atom_rows(idx):
                X, y, g = [], [], []
                for j, i in enumerate(idx):
                    x = data.graphs[i][0].numpy()
                    z = data.esm_of([i]).numpy().repeat(x.shape[0], 0)
                    X.append(np.concatenate([x, z], 1))
                    y.append(data.y[i].numpy()); g += [j] * x.shape[0]
                return np.concatenate(X), np.concatenate(y), np.array(g)
            Xtr, ytr, gtr = atom_rows(tr)
            npos = ytr.sum(); spw = min(max((len(ytr) - npos) / max(npos, 1), 1), 10)
            clf = XGBClassifier(n_estimators=400, max_depth=5, learning_rate=0.1,
                                subsample=0.9, colsample_bytree=0.9, tree_method='hist',
                                eval_metric='logloss', random_state=seed, verbosity=0,
                                scale_pos_weight=spw).fit(Xtr, ytr)
            val_probs = []
            for i in va:
                x = data.graphs[i][0].numpy()
                z = data.esm_of([i]).numpy().repeat(x.shape[0], 0)
                val_probs.append(torch.tensor(clf.predict_proba(np.concatenate([x, z], 1))[:, 1]))
            mv = t1_metrics(val_probs, [data.y[i] for i in va])
            probs = []
            for i in te:
                x = data.graphs[i][0].numpy()
                z = data.esm_of([i]).numpy().repeat(x.shape[0], 0)
                probs.append(torch.tensor(clf.predict_proba(np.concatenate([x, z], 1))[:, 1]))
            mt = t1_metrics(probs, [data.y[i] for i in te])
            np.savez_compressed(out/'pred.npz',prob=np.concatenate(probs),lens=[len(p) for p in probs],y=np.concatenate([data.y[i] for i in te]))
            val_sel = mv['top3']
        else:
            model, val_sel, n_ep = train_t1_model(model_name, data, tr, va, seed)
            mv = t1_metrics(predict_t1(model, data, va), [data.y[i] for i in va])
            probs = predict_t1(model, data, te)
            mt = t1_metrics(probs, [data.y[i] for i in te])
            np.savez_compressed(out / 'pred.npz',
                                prob=np.concatenate([p.numpy() for p in probs]),
                                lens=np.array([len(p) for p in probs]),
                                y=np.concatenate([data.y[i].numpy() for i in te]))
        val_sel=mv['top3' if task=='T1' else 'macro_f1']
        json.dump(jclean(mv), open(out / 'val_metrics.json', 'w'))
        json.dump(jclean(mt), open(out / 'test_metrics.json', 'w'))
        test_metric = mt['top3']
    elif task == 'T2':
        data = T2Data(DEV); units = data.units
        keys = scheme_key('T2', units, scheme)
        tr, va, te = make_split(units, scheme, seed, task)
        cov = dict(train_units=len(tr), val_units=len(va), test_units=len(te),
                   fit_units=len(tr),
                   K=data.K, families=data.families)
        if model_name.endswith('XGB') or model_name.endswith('LR'):
            from sklearn.linear_model import LogisticRegression
            set_seed(seed)
            def mk():
                if model_name.endswith('XGB'):
                    from xgboost import XGBClassifier
                    return XGBClassifier(n_estimators=400, max_depth=4, learning_rate=0.1,
                                         subsample=0.9, colsample_bytree=0.9, tree_method='hist',
                                         eval_metric='logloss', random_state=seed, verbosity=0)
                return LogisticRegression(max_iter=2000, C=1.0)
            X = data.fp
            Y = data.Y.numpy()
            # OOF threshold via GroupKFold(4) on train
            gkf = GroupKFold(4)
            groups = np.asarray(keys)[tr]
            oof = np.zeros_like(Y[tr], dtype=float)
            for a, b in gkf.split(np.zeros(len(tr)), Y[tr], groups):
                ests = ovr_fit(mk, X[tr][a], Y[tr][a])
                oof[b] = ovr_proba(ests, X[tr][b], data.K)
            grid = np.arange(0.05, 0.96, 0.05)
            from sklearn.metrics import f1_score
            thrs = {round(float(t), 2): f1_score(Y[tr], (oof >= t).astype(int),
                                                average='macro', zero_division=0) for t in grid}
            thr = max(thrs, key=thrs.get)
            ests_val = ovr_fit(mk, X[tr], Y[tr])
            Pv = ovr_proba(ests_val, X[va], data.K)
            mv = t2_metrics(Y[va], Pv, thr)
            fit_idx = tr
            ests = ovr_fit(mk, X[fit_idx], Y[fit_idx])
            Pt = ovr_proba(ests, X[te], data.K)
            mt = t2_metrics(Y[te], Pt, thr)
            mv['thr'] = mt['thr'] = float(thr)
            np.savez_compressed(out / 'pred.npz', prob=Pt, y=Y[te])
            val_sel, test_metric = mv['macro_f1'], mt['macro_f1']
        else:
            model, val_sel, n_ep = train_t2_model(model_name, data, tr, va, seed)
            # training-only grouped OOF
            gkf = GroupKFold(4)
            groups = np.asarray(keys)[tr]
            oof = np.zeros((len(tr), data.K))
            for a, b in gkf.split(np.zeros(len(tr)), None, groups):
                fm, _, _ = train_t2_model(model_name, data, tr[a], tr[a], seed, early_stop=False,max_epoch=n_ep)
                oof[b] = t2_predict(fm, model_name, data, tr[b])
            from sklearn.metrics import f1_score
            Ytr = data.Y[tr].numpy()
            grid = np.arange(0.05, 0.96, 0.05)
            thrs = {round(float(t), 2): f1_score(Ytr, (oof >= t).astype(int),
                                                 average='macro', zero_division=0) for t in grid}
            thr = max(thrs, key=thrs.get)
            mv_tuple = eval_t2(model, model_name, data, va)
            mv = t2_metrics(data.Y[va].numpy(), mv_tuple[1][1], thr) if mv_tuple[1] else dict(macro_f1=0.0)
            mt_tuple = (None,(None,t2_predict(model,model_name,data,te)))
            mt = t2_metrics(data.Y[te].numpy(), mt_tuple[1][1], thr) if mt_tuple[1] else dict(macro_f1=0.0)
            mv['thr'] = mt['thr'] = float(thr)
            np.savez_compressed(out / 'pred.npz', prob=mt_tuple[1][1], y=data.Y[te].numpy())
            test_metric = mt['macro_f1']
        val_sel=mv['top3' if task=='T1' else 'macro_f1']
        json.dump(jclean(mv), open(out / 'val_metrics.json', 'w'))
        json.dump(jclean(mt), open(out / 'test_metrics.json', 'w'))
    else:  # T3
        data = T3Data(DEV); units = data.units
        keys = scheme_key('T3', units, scheme)
        tr, va, te = make_split(units, scheme, seed, task)
        cov = dict(train_units=len(tr), val_units=len(va), test_units=len(te),
                   fit_units=len(tr),
                   C=data.C, classes=data.classes)
        if model_name in ('ECFP-ESM2-XGB', 'ECFP-ESM2-LR'):
            set_seed(seed)
            z0 = np.load(DATA / 'input' / 'esm_embedding_400x480.npz', allow_pickle=True)
            esm = z0['v'][data.esm_idx.numpy()]
            X = np.concatenate([_t3_fp(data), esm], 1)
            y = data.label.numpy()
            fit_idx = tr

            def fit_tab(idx):
                cnt = np.bincount(y[idx], minlength=data.C).astype(float)
                w = len(idx) / (data.C * np.maximum(cnt, 1))
                cls = np.unique(y[idx])
                remap = {int(c): i for i, c in enumerate(cls)}
                yt = np.array([remap[int(v)] for v in y[idx]])
                sw = w[y[idx]]
                if model_name.endswith('XGB'):
                    from xgboost import XGBClassifier
                    clf = XGBClassifier(n_estimators=400, max_depth=4, learning_rate=0.1,
                                        subsample=0.9, colsample_bytree=0.9, tree_method='hist',
                                        eval_metric='mlogloss', random_state=seed, verbosity=0)
                    clf.fit(X[idx], yt, sample_weight=sw)
                else:
                    from sklearn.linear_model import LogisticRegression
                    clf = LogisticRegression(max_iter=4000, C=1.0, solver='lbfgs')
                    clf.fit(X[idx], yt, sample_weight=sw)
                return clf, cls

            clf_va, cls_tr = fit_tab(tr)
            pv = np.zeros((len(va), data.C)); pv[:, cls_tr] = clf_va.predict_proba(X[va])
            mv = t3_metrics(y[va], pv.argmax(1))
            clf, cls = fit_tab(fit_idx)
            pt = np.zeros((len(te), data.C)); pt[:, cls] = clf.predict_proba(X[te])
            mt = t3_metrics(y[te], pt.argmax(1))
            np.savez_compressed(out / 'pred.npz', prob=pt, y=y[te])
            val_sel, test_metric = mv['macro_f1'], mt['macro_f1']
        else:
            use_esm = 'ESM2' in model_name
            model, val_sel, n_ep = train_t3_model(model_name, data, tr, va, seed)
            yv, Pv = eval_t3(model, data, va, use_esm)[1]
            mv = t3_metrics(yv, Pv.argmax(1))
            yt, Pt = eval_t3(model, data, te, use_esm)[1]
            mt = t3_metrics(yt, Pt.argmax(1))
            np.savez_compressed(out / 'pred.npz', prob=Pt, y=yt)
            test_metric = mt['macro_f1']
        val_sel=mv['top3' if task=='T1' else 'macro_f1']
        json.dump(jclean(mv), open(out / 'val_metrics.json', 'w'))
        json.dump(jclean(mt), open(out / 'test_metrics.json', 'w'))
    import joblib
    if 'model' in locals():
        torch.save(model.state_dict(),out/'weights.pt')
    else:
        joblib.dump(ests if task=='T2' else (clf,cls) if task=='T3' else clf,out/'estimator.joblib')
    cov.update(best_epoch=locals().get('n_ep'),threshold=locals().get('thr'),test_indices=te.tolist(),val_indices=va.tolist())
    meta = dict(task=task, model=model_name, scheme=scheme, seed=seed,
                selection_metric=val_sel, test_primary_metric=test_metric,
                seconds=round(time.time() - t0, 1), device=DEV, **cov)
    (out/'tmp.json').write_text(json.dumps(jclean(meta),indent=1,default=str))
    (out/'tmp.json').replace(out/'metrics.json')
    print(f"[{task}/{model_name}/{scheme}/seed{seed}] val={val_sel:.4f} "
          f"test={test_metric:.4f} ({meta['seconds']}s)", flush=True)

_T3FP = None
def _t3_fp(data):
    """ECFP4 for T3 substrate molecules, aligned with t3 unit order."""
    global _T3FP
    if _T3FP is None:
        from rdkit import Chem
        from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
        mols = pd.read_csv(DATA / 'input' / 'molecules.tsv', sep='\t', keep_default_na=False)
        smi = dict(zip(mols.ik, mols.smiles))
        gen = GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
        _T3FP = np.stack([np.asarray(gen.GetFingerprint(Chem.MolFromSmiles(smi[k])),
                                    dtype=np.float32) for k in data.units.ik])
    return _T3FP

# ------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--task', default=None)
    ap.add_argument('--model', default=None)
    ap.add_argument('--scheme', default=None)
    ap.add_argument('--seed', type=int, default=None)
    ap.add_argument('--all', action='store_true')
    ap.add_argument('--holdout', action='store_true',
                    help='also run grouped 80/10/10 probes (random/scaffold/enzyme80)')
    a = ap.parse_args()
    jobs = []
    specs = [('T1', T1_MODELS, T1_SCHEMES + (T1_HOLDOUT if True else [])),
             ('T2', T2_MODELS, T2_SCHEMES + (T2_HOLDOUT if True else [])),
             ('T3', T3_MODELS, T3_SCHEMES + (T3_HOLDOUT if True else []))]
    for task, models, schemes in specs:
        if a.task and task != a.task:
            continue
        for m in models:
            if a.model and m != a.model:
                continue
            for sc in schemes:
                if a.scheme and sc != a.scheme:
                    continue
                for s in ([a.seed] if a.seed is not None else SEEDS):
                    jobs.append((task, m, sc, s if isinstance(s, int) else int(s)))
    if not jobs: raise ValueError('invalid specification')
    print(f'{len(jobs)} runs on {DEV}', flush=True)
    for j in jobs:
        one_run(*j)
    print('TRAIN DONE', flush=True)

if __name__ == '__main__':
    main()
