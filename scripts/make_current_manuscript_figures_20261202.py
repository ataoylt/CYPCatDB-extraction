#!/usr/bin/env python3
"""Assemble the current PCYPCatDB manuscript figure packet.

Figures 1–6, 9 and 10 are the current manuscript artwork extracted from the
provided DOCX. Figures 7 and 8 are regenerated from the independently audited
2026-12-02 association and model reporting tables.
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
from pathlib import Path

import matplotlib as mpl
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path('/Users/yangliantao/Desktop/p450/plant_cyp450_crew')
OUT = ROOT / 'outputs/manuscript_figures_20261202/final'
MEDIA = ROOT / 'outputs/manuscript_figures_20261202/extracted_docx_media'
RES = Path('/Users/yangliantao/Desktop/PCYPCatDB_MODEL_CODE_V1_20261201/results_156_20261201/revisions_20261202')

COL = {
    'blue': '#4477AA', 'cyan': '#66CCEE', 'green': '#228833',
    'orange': '#EE9944', 'red': '#CC6677', 'purple': '#AA3377',
    'gray': '#777777', 'light': '#D9D9D9', 'black': '#222222'
}

mpl.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7, 'axes.labelsize': 7,
    'xtick.labelsize': 6, 'ytick.labelsize': 6, 'legend.fontsize': 6,
    'svg.fonttype': 'none', 'pdf.fonttype': 42, 'ps.fonttype': 42,
    'axes.unicode_minus': False, 'axes.linewidth': 0.6,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
})


def rows(path):
    with path.open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def panel(ax, label):
    ax.text(-0.14, 1.06, label, transform=ax.transAxes, fontsize=9,
            fontweight='bold', va='top')


def clean(ax):
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.grid(False)


def export(fig, stem):
    fig.savefig(OUT / f'{stem}.svg', bbox_inches='tight')
    fig.savefig(OUT / f'{stem}.pdf', bbox_inches='tight')
    fig.savefig(OUT / f'{stem}.png', dpi=600, bbox_inches='tight')
    fig.savefig(OUT / f'{stem}_preview.png', dpi=180, bbox_inches='tight')
    plt.close(fig)


def make_figure7():
    src = RES / 'association/association_results_grouped.tsv'
    dat = rows(src)
    primary = [r for r in dat if r['family'] == 'primary']
    pocket = [r for r in dat if r['family'] == 'pocket_exploratory']

    fig = plt.figure(figsize=(7.20, 3.25))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.55, 0.9, 1.55], wspace=0.55)

    # a: three clustering levels for the three principal relationships.
    ax = fig.add_subplot(gs[0, 0])
    labels = ['Sequence identity–\nsubstrate similarity',
              'Sequence identity–\nsame reaction type',
              'Structure TM-score–\nsubstrate similarity']
    colors = [COL['green'], COL['green'], COL['gray']]
    offsets = {'event': 0.18, 'enzyme': 0, 'substrate': -0.18}
    markers = {'event': 'o', 'enzyme': 's', 'substrate': '^'}
    for i, r in enumerate(primary):
        rho = float(r['spearman_rho'])
        for g in ('event', 'enzyme', 'substrate'):
            lo, hi = float(r[f'ci_{g}_low']), float(r[f'ci_{g}_high'])
            ax.errorbar(rho, i + offsets[g], xerr=[[rho-lo], [hi-rho]],
                        fmt=markers[g], ms=3.8, lw=0.8, capsize=2,
                        color=colors[i], mfc='white' if g != 'event' else colors[i],
                        label=g.capitalize() if i == 0 else None)
    ax.axvline(0, color='#AAAAAA', lw=0.7, ls='--')
    ax.set_yticks(range(3), labels)
    ax.invert_yaxis()
    ax.set_xlim(-0.55, 0.85)
    ax.set_xlabel('Spearman ρ and 95% cluster-bootstrap CI')
    ax.legend(frameon=False, loc='lower center', bbox_to_anchor=(0.5, 1.01),
              ncol=3, columnspacing=0.8, handletextpad=0.4)
    clean(ax); panel(ax, 'a')

    # b: effective independent units, emphasizing the structure bottleneck.
    ax = fig.add_subplot(gs[0, 1])
    x = np.arange(3)
    seq = primary[0]
    st = primary[2]
    seq_n = [int(seq['n_events']), int(seq['n_enzymes']), int(seq['n_substrates'])]
    st_n = [int(st['n_events']), int(st['n_enzymes']), int(st['n_substrates'])]
    w = 0.34
    ax.bar(x-w/2, seq_n, w, label='Sequence pairs', color=COL['blue'])
    ax.bar(x+w/2, st_n, w, label='Structure pairs', color=COL['orange'], hatch='//')
    ax.set_xticks(x, ['Events', 'Enzymes', 'Substrates'], rotation=25, ha='right')
    ax.set_ylabel('Unique units')
    ax.legend(frameon=False, loc='upper right')
    clean(ax); panel(ax, 'b')

    # c: pocket analyses are shown as exploratory only.
    ax = fig.add_subplot(gs[0, 2])
    feat_order = ['top_pocket_score', 'top_pocket_probability',
                  'top_pocket_sas_points', 'top_pocket_surface_atoms']
    feat_label = ['Score', 'Probability', 'SAS points', 'Surface atoms']
    y = np.arange(4)
    for j, outcome in enumerate(('substrate_mw', 'substrate_heavy_atoms')):
        rr = [next(r for r in pocket if r['x'] == f and r['y'] == outcome)
              for f in feat_order]
        rho = np.array([float(r['spearman_rho']) for r in rr])
        lo = np.array([float(r['ci_event_low']) for r in rr])
        hi = np.array([float(r['ci_event_high']) for r in rr])
        off = -0.10 if j == 0 else 0.10
        ax.errorbar(rho, y+off, xerr=np.vstack([rho-lo, hi-rho]),
                    fmt='o' if j == 0 else 's', ms=3.5, capsize=2, lw=0.8,
                    color=COL['purple'] if j == 0 else COL['cyan'],
                    label='Molecular weight' if j == 0 else 'Heavy atoms')
    ax.axvline(0, color='#AAAAAA', lw=0.7, ls='--')
    ax.set_yticks(y, feat_label)
    ax.invert_yaxis()
    ax.set_xlim(-1.0, 0.15)
    ax.set_xlabel('Exploratory Spearman ρ\n(event-cluster CI; n = 16 events)')
    ax.legend(frameon=False, loc='lower center', bbox_to_anchor=(0.5, 1.01),
              ncol=2, columnspacing=0.8, handletextpad=0.4)
    clean(ax); panel(ax, 'c')

    fig.subplots_adjust(left=0.11, right=0.985, bottom=0.22, top=0.84)
    export(fig, 'Figure7_sequence_structure_function_association')
    shutil.copy2(src, OUT / 'source_data/Figure7_association_results_grouped.tsv')


def make_figure8():
    src = RES / 'model/table_B_multiseed_stability.tsv'
    dat = rows(src)

    def rec(task, run, metric):
        return next(r for r in dat if r['task'] == task and r['run_name'] == run and r['metric'] == metric)

    fig, axs = plt.subplots(1, 3, figsize=(7.20, 2.75))
    specs = [
        ('task1_reaction_center', ['task1_gat', 'task1_mlp'], ['mrr', 'hit@1'],
         ['GAT', 'MLP'], 'Reaction-center ranking'),
        ('task2_reaction_type', ['task2_gcn', 'task2_mpnn'], ['accuracy', 'macro_f1'],
         ['GCN', 'MPNN'], 'Reaction-type prediction'),
        ('task3_cyp_family', ['task3_gcn', 'task3_mpnn'], ['accuracy', 'macro_f1'],
         ['GCN', 'MPNN'], 'CYP-family prediction'),
    ]
    metric_names = {'mrr': 'MRR', 'hit@1': 'Hit@1', 'accuracy': 'Accuracy', 'macro_f1': 'Macro-F1'}
    for k, (task, runs, metrics, run_labels, subtitle) in enumerate(specs):
        ax = axs[k]
        x = np.arange(len(metrics)); w = 0.34
        for j, run in enumerate(runs):
            means, stds = [], []
            for metric in metrics:
                r = rec(task, run, metric)
                means.append(float(r['mean'])); stds.append(float(r['std']))
            pos = x + (-w/2 if j == 0 else w/2)
            ax.bar(pos, means, w, yerr=stds, capsize=2,
                   color=COL['blue'] if j == 0 else COL['orange'],
                   hatch='' if j == 0 else '//', label=run_labels[j])
            for xi, metric in zip(pos, metrics):
                r = rec(task, run, metric)
                vals = [float(r[f'seed_{s}']) for s in (42, 43, 44)]
                ax.scatter([xi]*3, vals, s=8, facecolors='white',
                           edgecolors=COL['black'], linewidths=0.45, zorder=3)
        ax.set_xticks(x, [metric_names[m] for m in metrics])
        ax.set_ylim(0, 1.05)
        ax.set_ylabel('Score' if k == 0 else '')
        ax.text(0.5, 1.13, subtitle, transform=ax.transAxes, ha='center', va='bottom', fontsize=7)
        ax.legend(frameon=False, loc='lower center', bbox_to_anchor=(0.5, 1.01),
                  ncol=2, columnspacing=0.8, handletextpad=0.4)
        clean(ax); panel(ax, chr(ord('a')+k))
    fig.subplots_adjust(left=0.08, right=0.985, bottom=0.18, top=0.78, wspace=0.42)
    export(fig, 'Figure8_multiseed_model_stability')
    shutil.copy2(src, OUT / 'source_data/Figure8_multiseed_stability.tsv')


def copy_current_artwork():
    mapping = {
        'image1.png': 'Figure1_evidence_and_database_framework.png',
        'image2.png': 'Figure2_chemical_validation_rules.png',
        'image3.png': 'Figure3_public_event_snapshot.png',
        'image4.png': 'Figure4_chemical_structure_diversity.png',
        'image5.png': 'Figure5_pathway_fragments_and_reference_matching.png',
        'image6.png': 'Figure6_sequence_diversity_and_phylogeny.png',
        'image7.png': 'Figure9_dual_task_model_framework.png',
        'image8.png': 'Figure10_database_website_snapshot.png',
    }
    for src, dst in mapping.items():
        shutil.copy2(MEDIA / src, OUT / dst)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'source_data').mkdir(exist_ok=True)
    copy_current_artwork()
    make_figure7()
    make_figure8()
    files = sorted(p for p in OUT.rglob('*')
                   if p.is_file() and p.name != 'SHA256SUMS.json')
    manifest = {str(p.relative_to(OUT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (OUT / 'SHA256SUMS.json').write_text(json.dumps(manifest, indent=2) + '\n')
    print(json.dumps({'output': str(OUT), 'files_before_manifest': len(files)}, indent=2))


if __name__ == '__main__':
    main()
