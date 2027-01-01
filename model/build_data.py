#!/usr/bin/env python3
"""PRED3 data builder: three prediction tasks from CYPCatDB R10.1 (2,894 records).

Task 1  Reaction site prediction    (enzyme+substrate -> reactive atoms, atom-level multi-label)
Task 2  CYP family cluster prediction (substrate+product -> CYP families, multi-label)
Task 3  Reaction type prediction    (enzyme+substrate -> reaction type, single-label multi-class)

Run:  python build_data.py            (needs RDKit; ~2-5 min for the MCS step)
Out:  data/t{1,2,3}_units.tsv + data/t{1,2,3}_data.npz + data/build_summary.tsv
"""
import numpy as np, pandas as pd, hashlib, sqlite3, sys
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFMCS
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles
from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
RDLogger.DisableLog('rdApp.*')

HERE = Path(__file__).resolve().parent
IN = HERE / 'data' / 'input'
OUT = HERE / 'data'
TIER_OK = {'GOLD', 'SILVER', 'BRONZE'}

# ----------------------------------------------------------------- atom/bond featurization
ELEMENTS = [5, 6, 7, 8, 9, 14, 15, 16, 17, 35, 53]   # B C N O F Si P S Cl Br I
HYB = [Chem.HybridizationType.SP, Chem.HybridizationType.SP2,
       Chem.HybridizationType.SP3, Chem.HybridizationType.SP3D]
CHIRAL = [Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW]
BOND_TYPES = [Chem.BondType.SINGLE, Chem.BondType.DOUBLE,
              Chem.BondType.TRIPLE, Chem.BondType.AROMATIC]

def one_hot(v, choices):
    return [float(v == c) for c in choices]

def atom_features(a):
    f = []
    f += one_hot(a.GetAtomicNum(), ELEMENTS) if a.GetAtomicNum() in ELEMENTS else [0.0]*len(ELEMENTS)
    f += one_hot(min(a.GetDegree(), 6), list(range(7)))
    f += one_hot(a.GetFormalCharge(), [-2, -1, 0, 1, 2])
    f += one_hot(a.GetHybridization(), HYB) if a.GetHybridization() in HYB else [0.0]*len(HYB)
    f += [float(a.GetIsAromatic()), float(a.IsInRing())]
    f += one_hot(a.GetChiralTag(), CHIRAL) if a.GetChiralTag() in CHIRAL else [0.0]*len(CHIRAL)
    f += one_hot(min(a.GetTotalNumHs(), 4), list(range(5)))
    f += one_hot(min(a.GetTotalValence(), 6), list(range(1, 8)))
    return f

def bond_features(b):
    st = b.GetStereo()
    return (one_hot(b.GetBondType(), BOND_TYPES)
            + [float(b.GetIsConjugated()), float(b.IsInRing())]
            + [float(st == Chem.BondStereo.STEREOE), float(st == Chem.BondStereo.STEREOZ)])

N_ATOM_FEAT = len(ELEMENTS)+7+5+len(HYB)+2+len(CHIRAL)+5+7     # = 43
N_BOND_FEAT = len(BOND_TYPES)+2+2                              # = 8

class GraphStore:
    """Featurize each unique molecule once; store ragged arrays with offsets."""
    def __init__(self):
        self.af, self.ai, self.ef, self.ei = [], [], [], []   # atom feats, atom ptr, edge feats, edge index
        self.aptr, self.eptr = [0], [0]
        self.ids = []
    def add(self, mol):
        af = [atom_features(a) for a in mol.GetAtoms()]
        ei, ef = [], []
        for b in mol.GetBonds():
            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            bf = bond_features(b)
            ei += [[u, v], [v, u]]; ef += [bf, bf]
        self.ids.append(len(self.ids))
        self.af += af; self.aptr.append(len(self.af))
        self.ei += ei; self.ef += ef
        self.ai.append(len(af)); self.eptr.append(len(self.ei))
        return self.ids[-1]

# ----------------------------------------------------------------- load inputs
events = pd.read_csv(IN / 'events_lock.tsv', sep='\t', keep_default_na=False)
mols = pd.read_csv(IN / 'molecules.tsv', sep='\t', keep_default_na=False)
smi = dict(zip(mols.ik, mols.smiles))
refs = pd.read_csv(IN / 'references.tsv', sep='\t')
ref_cluster = dict(zip(refs['ref'], refs['cluster']))
z = np.load(IN / 'esm_embedding_400x480.npz', allow_pickle=True)
esm = dict(zip([str(k) for k in z['keys']], z['v']))
print(f'inputs: {len(events)} events, {len(mols)} molecules, {len(esm)} esm embeddings')
assert len(events) == 2894, f'events_lock must be R10.1 2894 rows, got {len(events)}'

summary = []

def log(msg):
    print(msg); summary.append(msg)

# product InChIKey per event comes from the frozen database; we ship it as part of
# events_lock.tsv (column prod_ik) — see packaging step.
assert 'prod_ik' in events.columns, 'events_lock.tsv must contain prod_ik column'

log(f'== Task pools ==')
base = events[events.tier.isin(TIER_OK) & events.qc.eq('PASS')].copy()
log(f'base pool (GOLD/SILVER/BRONZE + QC PASS): {len(base)}')

# ================================================================= Task 1: reaction sites
t1 = base[(base.ref != '') & (base.ik != '') & (base.prod_ik != '')].copy()
log(f'T1 candidates (ref+sub+prod): {len(t1)}')

def changed_sites(smi_s, smi_p):
    """MCS-mapped reactive atoms of the substrate. Returns (sites, reason)."""
    ms, mp = Chem.MolFromSmiles(smi_s), Chem.MolFromSmiles(smi_p)
    if ms is None or mp is None or ms.GetNumAtoms() > 150 or mp.GetNumAtoms() > 150:
        return None, 'parse_or_size'
    r = rdFMCS.FindMCS([ms, mp], ringMatchesRingOnly=True, completeRingsOnly=True,
                       atomCompare=rdFMCS.AtomCompare.CompareElements,
                       bondCompare=rdFMCS.BondCompare.CompareOrder, timeout=10)
    if r.canceled: return None,"timeout"
    if r.numAtoms < 3 or r.numBonds < 2:
        return None, 'mcs_too_small'
    patt = Chem.MolFromSmarts(r.smartsString)
    if patt is None:
        return None, 'patt_fail'
    ms_m = ms.GetSubstructMatches(patt, uniquify=False, maxMatches=200)
    mp_m = mp.GetSubstructMatches(patt, uniquify=False, maxMatches=200)
    if len({tuple(sorted(m)) for m in ms_m}) > 1 or len({tuple(sorted(m)) for m in mp_m}) > 1:
        return None, 'ambiguous_mapping'
    if not ms_m or not mp_m or max(len(ms_m),len(mp_m))>=200:
        return None,'mapping_cap_or_empty'
    outcomes=set()
    for sm in ms_m:
        for pm in mp_m:
            outcomes.add(tuple(sorted(mapped(ms,mp,sm,pm,r))))
            if len(outcomes)>1:return None,'site_ambiguity'
    sites=outcomes.pop()
    return (list(sites),'ok') if sites else (None,'no_change')

def mapped(ms,mp,sm,pm,r):
    pos2s = dict(enumerate(sm)); pos2p = dict(enumerate(pm))
    s2pos = {v: k for k, v in pos2s.items()}; p2pos = {v: k for k, v in pos2p.items()}
    sites = set()
    for pos in range(r.numAtoms):                      # neighbour environment change
        a_s, a_p = pos2s[pos], pos2p[pos]
        ns = sorted((n.GetAtomicNum(), ms.GetBondBetweenAtoms(a_s, n.GetIdx()).GetBondTypeAsDouble())
                    for n in ms.GetAtomWithIdx(a_s).GetNeighbors())
        np_ = sorted((n.GetAtomicNum(), mp.GetBondBetweenAtoms(a_p, n.GetIdx()).GetBondTypeAsDouble())
                     for n in mp.GetAtomWithIdx(a_p).GetNeighbors())
        if ns != np_:
            sites.add(a_s)
    sb, pb = {}, {}                                     # gained/lost/reordered bonds
    for b in ms.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if u in s2pos and v in s2pos:
            sb[frozenset((s2pos[u], s2pos[v]))] = b.GetBondTypeAsDouble()
    for b in mp.GetBonds():
        u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if u in p2pos and v in p2pos:
            pb[frozenset((p2pos[u], p2pos[v]))] = b.GetBondTypeAsDouble()
    for k in set(sb) | set(pb):
        if sb.get(k) != pb.get(k):
            sites.update(pos2s[p] for p in k)
    return sites
print('computing reaction sites via MCS atom mapping ...')
reason = {}; audit=[]
ok_rows = []
for _, r in t1.iterrows():
    sites, why = changed_sites(smi[r.ik], smi[r.prod_ik])
    audit.append((r.id,why,sites))
    reason[why] = reason.get(why, 0) + 1
    if why == 'ok':
        ok_rows.append(dict(record_id=r.id, ref=r.ref, ik=r.ik, subtype=r.subtype,
                            sites=';'.join(map(str, sites))))
pd.DataFrame(audit,columns=['id','reason','atoms']).to_csv(OUT/'mapping.tsv',sep='\t',index=False)
log('T1 site-mapping outcomes: ' + ', '.join(f'{k}={v}' for k, v in sorted(reason.items())))
t1ok = pd.DataFrame(ok_rows)
log(f'T1 events with resolved sites: {len(t1ok)} ({len(t1ok)/max(len(t1),1)*100:.1f}%)')
# exclude multi-enzyme combinations: an event must map to exactly one reference enzyme
grp = t1ok.groupby(['ref', 'ik']).agg(events=('record_id', 'count'),
                                      sites=('sites', lambda s: sorted({x for v in s for x in v.split(';')})))
t1u = grp.reset_index(); t1u['unit'] = t1u.ref + '|' + t1u.ik
missing = sorted({r for r in t1u.ref} - set(esm))
assert not missing, f'refs missing ESM2 embedding: {missing[:5]}'
log(f'T1 units (enzyme,substrate): {len(t1u)}, unique substrates {t1u.ik.nunique()}, enzymes {t1u.ref.nunique()}')

store = GraphStore()
mol_of = {}
for ik in sorted(t1u.ik.unique()):
    mol_of[ik] = store.add(Chem.MolFromSmiles(smi[ik]))
n_atoms = [store.aptr[i+1] - store.aptr[i] for i in store.ids]
unit_mol = [mol_of[ik] for ik in t1u.ik]
y_flat, y_len = [], []
for sites, m in zip(t1u.sites, unit_mol):
    y = np.zeros(store.aptr[m+1] - store.aptr[m], dtype=np.float32)
    y[[int(s) for s in sites]] = 1.0
    y_flat.append(y); y_len.append(len(y))
y_vec = np.concatenate(y_flat)
np.savez_compressed(OUT / 't1_data.npz',
                    atom_feats=np.array(store.af, dtype=np.float32),
                    atom_ptr=np.array(store.aptr, dtype=np.int64),
                    edge_index=np.array(store.ei, dtype=np.int64).T,
                    edge_feats=np.array(store.ef, dtype=np.float32),
                    edge_ptr=np.array(store.eptr, dtype=np.int64),
                    mol_atom_ptr=np.array([store.aptr[m] for m in unit_mol], dtype=np.int64),
                    mol_atom_n=np.array([store.aptr[m+1]-store.aptr[m] for m in unit_mol], dtype=np.int64),
                    mol_edge_ptr=np.array([store.eptr[m] for m in unit_mol], dtype=np.int64),
                    mol_edge_n=np.array([store.eptr[m+1]-store.eptr[m] for m in unit_mol], dtype=np.int64),
                    y=y_vec,
                    esm_idx=np.array([list(esm).index(r) for r in t1u.ref], dtype=np.int64))
def scaffold_of(k):
    try:
        s = MurckoScaffoldSmiles(smiles=smi[k])
        return s or 'ACYCLIC'
    except Exception:
        # RDKit 2026.09.2 MurckoDecompose can throw on a few valid SMILES.
        return 'ACYCLIC'

t1u['scaffold'] = t1u.ik.map(scaffold_of)
t1u['cluster'] = t1u.ref.map(ref_cluster).fillna('REF_ORPHAN')
assert (t1u.cluster != 'REF_ORPHAN').all(), 'refs missing FAMSA cluster'
t1u_out = t1u.copy(); t1u_out['sites'] = t1u.sites.map(lambda s: ';'.join(s))
t1u_out[['unit', 'ref', 'ik', 'events', 'sites', 'scaffold', 'cluster']].to_csv(
    OUT / 't1_units.tsv', sep='\t', index=False)
log(f'T1 atom positive rate: {y_vec.mean()*100:.2f}%')

# ================================================================= Task 2: family clusters
t2 = base[(base.ref != '') & (base.family != 'UNANNOTATED') &
          base.family_verdict.eq('FAMILY_CONSISTENT') &
          (base.ik != '') & (base.prod_ik != '')].copy()
log(f'T2 candidates (ref+family consistent+sub+prod): {len(t2)}')
g = t2.groupby([t2.ik, t2.prod_ik]).agg(fams=('family', lambda s: sorted(set(s))),
                                        n=('id', 'count')).reset_index()
from collections import Counter
cnt = Counter(f for fl in g.fams for f in fl)
KEEP_FAM = sorted([f for f, c in cnt.items() if c >= 5])
log(f'T2 transformations: {len(g)}, families>=5-support: {len(KEEP_FAM)} -> {KEEP_FAM}')
g = g[g.fams.map(lambda fl: any(f in KEEP_FAM for f in fl))].reset_index(drop=True)
g['labels'] = g.fams.map(lambda fl: ';'.join([f for f in KEEP_FAM if f in fl]))
g['unit'] = g.ik + '|' + g.prod_ik
log(f'T2 units kept: {len(g)}, multi-family units before label filtering: {(g.fams.map(len) > 1).sum()}')
mols_needed = sorted(set(g.ik) | set(g.prod_ik))
mol_of2 = {}
store2 = GraphStore()
fp_gen = GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
fps = {}
for ik in mols_needed:
    m = Chem.MolFromSmiles(smi[ik]); assert m is not None, ik
    mol_of2[ik] = store2.add(m)
    fps[ik] = np.asarray(fp_gen.GetFingerprint(m), dtype=np.float32)
np.savez_compressed(OUT / 't2_data.npz',
                    atom_feats=np.array(store2.af, dtype=np.float32),
                    atom_ptr=np.array(store2.aptr, dtype=np.int64),
                    edge_index=np.array(store2.ei, dtype=np.int64).T,
                    edge_feats=np.array(store2.ef, dtype=np.float32),
                    edge_ptr=np.array(store2.eptr, dtype=np.int64),
                    sub_mol=np.array([mol_of2[k] for k in g.ik], dtype=np.int64),
                    prod_mol=np.array([mol_of2[k] for k in g.prod_ik], dtype=np.int64),
                    fp_sub=np.stack([fps[k] for k in g.ik]),
                    fp_prod=np.stack([fps[k] for k in g.prod_ik]))
g['scaffold'] = g.ik.map(scaffold_of)
g.assign(families=g.labels)[['unit', 'ik', 'prod_ik', 'families', 'n', 'scaffold']].to_csv(
    OUT / 't2_units.tsv', sep='\t', index=False)

# ================================================================= Task 3: reaction types
RT = {
    'standard_hydroxylation': 'RT1', 'polyhydroxylation': 'RT1',
    'epoxide_ring': 'RT2', 'desaturation': 'RT3',
    'methyl_to_carbonyl': 'RT4', 'methyl_to_carboxyl': 'RT4',
    'O_or_N_demethylation': 'RT5',
    'oxidative_cyclization': 'RT6', 'oxa_cyclization': 'RT6', 'cyclization_ring_increase': 'RT6',
    'possible_cleavage': 'RT7',
}
RT_NAMES = ['RT1_hydroxylation', 'RT2_epoxidation', 'RT3_dehydrogenation',
            'RT4_sequential_oxidation', 'RT5_oxidative_dealkylation',
            'RT6_cyclization', 'RT7_oxidative_cleavage']
t3 = base[(base.ref != '') & (base.ik != '') & base.subtype.isin(RT)].copy()
t3['rt'] = t3.subtype.map(RT)
u3 = t3.groupby(['ref', 'ik']).agg(types=('rt', lambda s: sorted(set(s))),
                                   n=('id', 'count')).reset_index()
multi = u3[u3.types.map(len) > 1]
u3 = u3[u3.types.map(len) == 1].copy()
u3['label'] = u3.types.map(lambda s: s[0])
cc = Counter(u3.label)
KEEP_RT = sorted([k for k, v in cc.items() if v >= 5])
log(f'T3 units (enzyme,substrate): {len(u3)+len(multi)}, multi-type excluded: {len(multi)}, '
    f'classes>=5-support: {len(KEEP_RT)} -> {dict(cc)}')
u3 = u3[u3.label.isin(KEEP_RT)].reset_index(drop=True)
log(f'T3 units kept after dropping rare classes: {len(u3)} -> {dict(Counter(u3.label))}')
u3['unit'] = u3.ref + '|' + u3.ik
label_id = {k: i for i, k in enumerate(KEEP_RT)}
missing = sorted({r for r in u3.ref} - set(esm))
assert not missing, f'refs missing ESM2: {missing[:5]}'
store3 = GraphStore()
mol_of3 = {}
for ik in sorted(u3.ik.unique()):
    mol_of3[ik] = store3.add(Chem.MolFromSmiles(smi[ik]))
np.savez_compressed(OUT / 't3_data.npz',
                    atom_feats=np.array(store3.af, dtype=np.float32),
                    atom_ptr=np.array(store3.aptr, dtype=np.int64),
                    edge_index=np.array(store3.ei, dtype=np.int64).T,
                    edge_feats=np.array(store3.ef, dtype=np.float32),
                    edge_ptr=np.array(store3.eptr, dtype=np.int64),
                    mol_ptr=np.array([store3.aptr[m] for m in [mol_of3[k] for k in u3.ik]], dtype=np.int64),
                    mol_n=np.array([store3.aptr[m+1]-store3.aptr[m] for m in [mol_of3[k] for k in u3.ik]], dtype=np.int64),
                    mol_edge_ptr=np.array([store3.eptr[m] for m in [mol_of3[k] for k in u3.ik]], dtype=np.int64),
                    mol_edge_n=np.array([store3.eptr[m+1]-store3.eptr[m] for m in [mol_of3[k] for k in u3.ik]], dtype=np.int64),
                    esm_idx=np.array([list(esm).index(r) for r in u3.ref], dtype=np.int64))
u3['scaffold'] = u3.ik.map(scaffold_of)
u3['cluster'] = u3.ref.map(ref_cluster).fillna('')
assert (u3.cluster != '').all()
u3[['unit', 'ref', 'ik', 'label', 'n', 'scaffold', 'cluster']].to_csv(
    OUT / 't3_units.tsv', sep='\t', index=False)
# paired-contrast inventory: same substrate, >=2 distinct enzyme clusters
pair_stats = t1u.groupby('ik').cluster.nunique()
log(f'T1 substrates tested with >=2 distinct enzyme clusters (paired-contrast subset): '
    f'{(pair_stats >= 2).sum()} of {len(pair_stats)}')
with open(OUT / 'build_summary.tsv', 'w') as h:
    h.write('\n'.join(summary) + '\n')
print('BUILD DONE')
