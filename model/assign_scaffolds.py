#!/usr/bin/env python3
"""Assign Bemis–Murcko scaffolds with RDKit 2026.09.1.

Crew venv RDKit 2026.09.2 raises RuntimeError('bad any cast') in
MurckoDecompose for essentially all molecules. Scaffold holdouts must use
2026.09.1. Site mapping in build_data.py stays on crew 2026.09.2.
"""
from pathlib import Path
from rdkit import Chem, rdBase
from rdkit.Chem.Scaffolds.MurckoScaffold import MurckoScaffoldSmiles

HERE = Path(__file__).resolve().parent
assert rdBase.rdkitVersion.startswith('2026.09.1'), rdBase.rdkitVersion
mols = {}
for row in (HERE / 'data/input/molecules.tsv').read_text().splitlines()[1:]:
    ik, smiles, *_ = row.split('\t')
    mols[ik] = smiles

n_fail = 0

def scaffold_of(k):
    global n_fail
    s = mols.get(k, '')
    if not s:
        n_fail += 1
        return 'ACYCLIC'
    try:
        out = MurckoScaffoldSmiles(smiles=s)
        return out or 'ACYCLIC'
    except Exception:
        n_fail += 1
        return 'ACYCLIC'

for name, ik_col in [('t1_units.tsv', 2), ('t2_units.tsv', 1), ('t3_units.tsv', 2)]:
    path = HERE / 'data' / name
    rows = path.read_text().splitlines()
    hdr = rows[0].split('\t')
    si = hdr.index('scaffold')
    out = [rows[0]]
    for line in rows[1:]:
        cols = line.split('\t')
        cols[si] = scaffold_of(cols[ik_col])
        out.append('\t'.join(cols))
    path.write_text('\n'.join(out) + '\n')
    nuniq = len({ln.split('\t')[si] for ln in out[1:]})
    print(f'{name}: scaffolds={nuniq}  Murcko_fail_or_empty_so_far={n_fail}')
print('RDKit', rdBase.rdkitVersion)
