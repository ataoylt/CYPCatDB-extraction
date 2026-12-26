"""PRED3 model zoo. Every task has 5 distinct candidates."""
import numpy as np, torch, torch.nn as nn, torch.nn.functional as F

# ------------------------------------------------------------------ graph encoders

class GATLayer(nn.Module):
    """Edge-aware GATv2-style attention. Multi-head, concat output."""
    def __init__(self, din, dout, heads=4, efeat=None):
        super().__init__()
        assert dout % heads == 0
        self.h, self.d = heads, dout // heads
        self.Wn = nn.Linear(din, dout, bias=False)
        self.Ws = nn.Linear(din, dout, bias=False)
        self.We = nn.Linear(efeat, dout, bias=False) if efeat else None
        self.a = nn.Parameter(torch.zeros(2 * self.h, self.d))
        nn.init.xavier_uniform_(self.a)
        self.leak = nn.LeakyReLU(0.2)

    def forward(self, x, ei, ef, n):
        src, dst = ei
        Wh = self.Wn(x).view(-1, self.h, self.d)          # (N, h, d)
        Ws_ = self.Ws(x).view(-1, self.h, self.d)
        msg = Ws_[src] + (self.We(ef).view(-1, self.h, self.d)
                          if self.We is not None else 0)   # (E, h, d)
        att = (self.a[:self.h].unsqueeze(0) * Wh[dst]
               + self.a[self.h:].unsqueeze(0) * msg).sum(-1)   # (E, h)
        att = self.leak(att)
        m = torch.full((n, self.h), -1e30, device=src.device, dtype=att.dtype)
        m.scatter_reduce_(0, dst.unsqueeze(1).expand(-1, self.h), att,
                          reduce='amax', include_self=True)
        e = torch.exp(att - m[dst])
        s = torch.zeros(n, self.h, device=src.device).index_add(0, dst, e)
        att = e / (s[dst] + 1e-16)                          # (E, h)
        agg = scatter_sum((msg * att.unsqueeze(-1)).reshape(-1, self.h * self.d),
                          dst, n)                           # (N, dout)
        return F.elu(Wh.reshape(-1, self.h * self.d) + agg)

def scatter_sum(src, idx, n):
    out = torch.zeros(n, src.shape[-1], device=src.device, dtype=src.dtype)
    return out.index_add(0, idx, src)

def scatter_softmax(src, idx, n):
    m = torch.full((n,), -1e30, device=src.device, dtype=src.dtype)
    m = m.scatter_reduce(0, idx, src, reduce='amax', include_self=True)
    e = torch.exp(src - m[idx])
    s = torch.zeros(n, device=src.device, dtype=src.dtype).index_add(0, idx, e)
    return e / (s[idx].unsqueeze(-1) + 1e-16)

class GATEnc(nn.Module):
    def __init__(self, af, ef, hid=128, layers=3):
        super().__init__()
        self.inp = nn.Linear(af, hid)
        self.convs = nn.ModuleList([GATLayer(hid, hid, 4, ef) for _ in range(layers)])
        self.norms = nn.ModuleList([nn.LayerNorm(hid) for _ in range(layers)])
    def forward(self, x, ei, ef, n):
        h = self.inp(x)
        for c, lm in zip(self.convs, self.norms):
            h = lm(h + c(h, ei, ef, n))
        return h

class GCNEnc(nn.Module):
    def __init__(self, af, hid=128, layers=3):
        super().__init__()
        self.inp = nn.Linear(af, hid)
        self.convs = nn.ModuleList([nn.Linear(hid, hid) for _ in range(layers)])
        self.norms = nn.ModuleList([nn.LayerNorm(hid) for _ in range(layers)])
    def forward(self, x, ei, ef, n):
        h = self.inp(x)
        src, dst = ei
        for w, lm in zip(self.convs, self.norms):
            m = w(h)[src]
            agg = scatter_sum(m, dst, n) / scatter_sum(torch.ones_like(m[:, :1]), dst, n).clamp(min=1)
            h = lm(h + agg)
        return h

class SAGEEnc(nn.Module):
    """GraphSAGE mean aggregator (no edge features). Distinct from GCN/GAT/MPNN."""
    def __init__(self, af, hid=128, layers=3):
        super().__init__()
        self.inp = nn.Linear(af, hid)
        self.self_lin = nn.ModuleList([nn.Linear(hid, hid) for _ in range(layers)])
        self.nei_lin = nn.ModuleList([nn.Linear(hid, hid) for _ in range(layers)])
        self.norms = nn.ModuleList([nn.LayerNorm(hid) for _ in range(layers)])
    def forward(self, x, ei, ef, n):
        h = self.inp(x)
        src, dst = ei
        for ws, wn, lm in zip(self.self_lin, self.nei_lin, self.norms):
            deg = scatter_sum(torch.ones(src.shape[0], 1, device=x.device), dst, n).clamp(min=1)
            agg = scatter_sum(h[src], dst, n) / deg
            h = lm(F.relu(ws(h) + wn(agg)))
        return h

class MPNNEnc(nn.Module):
    """Edge-conditioned message passing."""
    def __init__(self, af, ef, hid=128, layers=3):
        super().__init__()
        self.inp = nn.Linear(af, hid)
        self.msg = nn.ModuleList([nn.Linear(hid + ef, hid) for _ in range(layers)])
        self.upd = nn.ModuleList([nn.Linear(2 * hid, hid) for _ in range(layers)])
        self.norms = nn.ModuleList([nn.LayerNorm(hid) for _ in range(layers)])
    def forward(self, x, ei, ef, n):
        h = self.inp(x)
        src, dst = ei
        for mw, uw, lm in zip(self.msg, self.upd, self.norms):
            m = F.relu(mw(torch.cat([h[src], ef], -1)))
            agg = scatter_sum(m, dst, n)
            h = lm(h + F.relu(uw(torch.cat([h, agg], -1))))
        return h

def pool_atoms(h, ptr, ns, how='mean'):
    """Masked pool over ragged graph segments. how: mean|max."""
    outs, idx = [], []
    for i, (p, c) in enumerate(zip(ptr, ns)):
        o = h[p:p + c]
        outs.append(o.max(0).values if how == 'max' else o.mean(0))
        idx.append(torch.full((c,), i, device=h.device))
    return torch.stack(outs), torch.cat(idx)

class ESMProj(nn.Module):
    def __init__(self, din=480, dout=128):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(din, dout), nn.ReLU(), nn.Dropout(0.3))
    def forward(self, z):
        return self.net(z)

class MLPPred(nn.Module):
    def __init__(self, din, dout, hid=128, p=0.3):
        super().__init__()
        self.net = nn.Sequential(nn.Linear(din, hid), nn.ReLU(), nn.Dropout(p),
                                 nn.Linear(hid, dout))
    def forward(self, x):
        return self.net(x)

# ------------------------------------------------------------------ Task 1 (atom-level)

class T1NN(nn.Module):
    """graph encoder (atom-level) + optional ESM2 projection -> per-atom logit."""
    def __init__(self, enc_name, af, ef, use_esm=True, n_classes=1):
        super().__init__()
        self.enc = {'GAT': GATEnc, 'MPNN': MPNNEnc, 'GCN': GCNEnc}[enc_name](
            af, ef if enc_name != 'GCN' else None) if enc_name != 'GCN' else GCNEnc(af)
        self.use_esm = use_esm
        if use_esm:
            self.esm = ESMProj()
        self.head = MLPPred(128 + (128 if use_esm else 0), n_classes)
    def forward(self, x, ei, ef, n, z_esm):
        h = self.enc(x, ei, ef, n)
        if self.use_esm:
            zp = self.esm(z_esm)                      # (B,128) broadcast to atoms
            reps = []
            for i, (p, c) in enumerate(zip(*self._cur)):
                reps.append(torch.cat([h[p:p + c], zp[i].expand(c, -1)], -1))
            return self.head(torch.cat(reps, 0))
        return self.head(h)
    def set_layout(self, ptr, ns):
        self._cur = (ptr, ns)

class AtomMLP(nn.Module):
    def __init__(self):
        super().__init__()
        self.head=nn.Sequential(nn.Linear(43,128),nn.ReLU(),nn.Dropout(.3),nn.Linear(128,1))
    def set_layout(self,*args):pass
    def forward(self,x,*args):return self.head(x)

# ------------------------------------------------------------------ Task 2 (reaction-level)

class T2DualSimple(nn.Module):
    """Operational dual encoder taking pre-pooled per-unit substrate/product graphs."""
    def __init__(self, enc_name, af, ef, K):
        super().__init__()
        Enc = MPNNEnc if enc_name == 'MPNN' else GCNEnc
        self.enc = Enc(af, ef if enc_name == 'MPNN' else None) if enc_name == 'MPNN' else Enc(af)
        self.head = MLPPred(384, K)
    def forward(self, hs, hp):
        z = torch.cat([hs, hp, hp - hs], -1)
        return self.head(z)

# ------------------------------------------------------------------ Task 3 (type-level)

class T3ProteinOnly(nn.Module):
    """ESM2-only T3 baseline (no molecular graph)."""
    def __init__(self, n_classes):
        super().__init__()
        self.esm = ESMProj()
        self.head = MLPPred(128, n_classes)
    def forward(self, x, ei, ef, n, z_esm):
        return self.head(self.esm(z_esm))
    def set_layout(self, ptr, ns):
        return

class T3NN(nn.Module):
    """Graph-level type classifier. enc: GCN|SAGE|MPNN|GAT; pool: mean|max."""
    def __init__(self, enc_name, af, ef, use_esm=True, n_classes=7, pool='mean'):
        super().__init__()
        if enc_name == 'GCN':
            self.enc = GCNEnc(af)
        elif enc_name == 'SAGE':
            self.enc = SAGEEnc(af)
        elif enc_name == 'MPNN':
            self.enc = MPNNEnc(af, ef)
        else:
            self.enc = GATEnc(af, ef)
        self.use_esm = use_esm
        self.pool = pool
        if use_esm:
            self.esm = ESMProj()
        self.head = MLPPred(128 + (128 if use_esm else 0), n_classes)
    def forward(self, x, ei, ef, n, pooled_or_esm):
        h = self.enc(x, ei, ef, n)
        hp, _ = pool_atoms(h, *self._cur, how=self.pool)
        if self.use_esm:
            return self.head(torch.cat([hp, self.esm(pooled_or_esm)], -1))
        return self.head(hp)
    def set_layout(self, ptr, ns):
        self._cur = (ptr, ns)
