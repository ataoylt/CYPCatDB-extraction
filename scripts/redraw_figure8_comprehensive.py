#!/usr/bin/env python3
"""Comprehensive manuscript Figure 8: all formal model/baseline comparisons."""
from __future__ import annotations
import csv, hashlib, json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

ROOT=Path('/Users/yangliantao/Desktop/p450/plant_cyp450_crew')
REV=Path('/Users/yangliantao/Desktop/PCYPCatDB_MODEL_CODE_V1_20261201/results_156_20261201/revisions_20261202/model')
OUT=ROOT/'outputs/manuscript_figures_20261202/figure8_comprehensive'
BLUE='#3B6EA8'; ORANGE='#E69F47'; GREEN='#4B9B67'; PURPLE='#8B6FB3'; NAVY='#24445F'; GRAY='#70757A'

plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7.2,'axes.titlesize':8.4,
                     'axes.labelsize':7.4,'xtick.labelsize':6.4,'ytick.labelsize':6.4,
                     'svg.fonttype':'none','pdf.fonttype':42})

def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f,delimiter='\t'))

A=read(REV/'table_A_single_run_paired.tsv')
B=read(REV/'table_B_multiseed_stability.tsv')

def arow(task,model): return next(r for r in A if r['task']==task and r['model']==model)
def brow(task,run,metric): return next(r for r in B if r['task']==task and r['run_name']==run and r['metric']==metric)

def baseline(task,model,metric):
    v=arow(task,model)[metric]
    return float(v) if v else np.nan

def multiseed(task,run,metric):
    r=brow(task,run,metric)
    return float(r['mean']),float(r['std']),[float(r[f'seed_{s}']) for s in (42,43,44)]

def panel(ax,label):
    ax.text(-.14,1.07,label,transform=ax.transAxes,fontweight='bold',fontsize=10,va='top')

cmap=LinearSegmentedColormap.from_list('score',['#F4F7F9','#A9D6CF','#4B9B67','#24445F'])

def heatmap(ax,task,methods,metrics,title):
    mat=[]; kinds=[]
    for label,key,kind in methods:
        row=[]
        for m in metrics:
            row.append(baseline(task,key,m) if kind=='baseline' else multiseed(task,key,m)[0])
        mat.append(row); kinds.append(kind)
    mat=np.array(mat)
    im=ax.imshow(mat,aspect='auto',vmin=0,vmax=1,cmap=cmap)
    ax.set_xticks(np.arange(len(metrics)),[{'accuracy':'Accuracy','macro_f1':'Macro-F1','macro_auroc_ovr':'AUROC','mrr':'MRR','hit@1':'Hit@1','hit@3':'Hit@3','hit@5':'Hit@5'}[m] for m in metrics],rotation=25,ha='right')
    ax.set_yticks(np.arange(len(methods)),[x[0] for x in methods])
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val=mat[i,j]
            ax.text(j,i,f'{val:.3f}',ha='center',va='center',fontsize=5.7,
                    color='white' if val>.58 else '#263238',fontweight='bold' if kinds[i]=='model' else 'normal')
            if kinds[i]=='model':
                ax.add_patch(plt.Rectangle((j-.49,i-.49),.98,.98,fill=False,ec=ORANGE,lw=1.15))
    ax.set_title(title,loc='left',fontweight='bold')
    ax.tick_params(length=0)
    for s in ax.spines.values():s.set_visible(False)
    return im

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    fig=plt.figure(figsize=(7.25,6.4))
    gs=fig.add_gridspec(2,2,height_ratios=[1,1.12],hspace=.42,wspace=.5)

    ax=fig.add_subplot(gs[0,0]);panel(ax,'a')
    m1=[('Random atom','random_atom','baseline'),('Atom-feature LR','atom_feature_logreg','baseline'),
        ('GAT · 3 seeds','task1_gat','model'),('MLP · 3 seeds','task1_mlp','model')]
    im=heatmap(ax,'task1_reaction_center',m1,['mrr','hit@1'],'Reaction-center ranking')

    ax=fig.add_subplot(gs[0,1]);panel(ax,'b')
    common2=[('Majority class','majority_class','baseline'),('Random uniform','random_uniform','baseline'),
             ('Prior sampling','prior_sampling','baseline'),('ECFP4 logistic','ecfp4_logreg','baseline'),
             ('ECFP4 MLP','ecfp4_mlp','baseline'),('GCN · 3 seeds','task2_gcn','model'),('MPNN · 3 seeds','task2_mpnn','model')]
    heatmap(ax,'task2_reaction_type',common2,['accuracy','macro_f1','macro_auroc_ovr'],'Reaction-type prediction')

    ax=fig.add_subplot(gs[1,0]);panel(ax,'c')
    common3=[('Majority class','majority_class','baseline'),('Random uniform','random_uniform','baseline'),
             ('Prior sampling','prior_sampling','baseline'),('ECFP4 logistic','ecfp4_logreg','baseline'),
             ('ECFP4 MLP','ecfp4_mlp','baseline'),('GCN · 3 seeds','task3_gcn','model'),('MPNN · 3 seeds','task3_mpnn','model')]
    heatmap(ax,'task3_cyp_family',common3,['accuracy','macro_f1','macro_auroc_ovr'],'CYP-family prediction')

    ax=fig.add_subplot(gs[1,1]);panel(ax,'d')
    specs=[('Center · GAT','task1_reaction_center','task1_gat','mrr',BLUE),
           ('Center · MLP','task1_reaction_center','task1_mlp','mrr',ORANGE),
           ('Type · GCN','task2_reaction_type','task2_gcn','macro_f1',GREEN),
           ('Type · MPNN','task2_reaction_type','task2_mpnn','macro_f1',PURPLE),
           ('Family · GCN','task3_cyp_family','task3_gcn','macro_f1','#C95D63'),
           ('Family · MPNN','task3_cyp_family','task3_mpnn','macro_f1','#4CB7B9')]
    y=np.arange(len(specs))[::-1]
    for yy,(label,task,run,metric,col) in zip(y,specs):
        mean,std,vals=multiseed(task,run,metric)
        ax.errorbar(mean,yy,xerr=std,fmt='o',ms=5,color=col,capsize=3,lw=1.2,zorder=3)
        jitter=np.array([-.09,0,.09])
        ax.scatter(vals,yy+jitter,s=13,fc='white',ec=col,lw=.75,zorder=4)
    ax.set_yticks(y,[x[0] for x in specs]);ax.set_xlim(0,1);ax.set_xlabel('Primary metric score')
    ax.set_title('Three-seed stability of learned models',loc='left',fontweight='bold')
    ax.grid(axis='x',color='#D9E0E5',lw=.45,zorder=0);ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
    ax.text(.02,.03,'Filled point: mean   Error bar: SD   Open points: seeds 42–44',transform=ax.transAxes,fontsize=5.9,color=GRAY)

    cax=fig.add_axes([.92,.69,.012,.18]);cb=fig.colorbar(im,cax=cax);cb.set_label('Score')
    fig.text(.07,.025,'Baseline cells are formal 5-seed summaries. Orange-outlined cells are 3-seed learned-model means.\nSingle-checkpoint paired inference is reported separately and is not mixed into these error bars.',fontsize=6.3,color=NAVY)
    fig.suptitle('Comprehensive benchmark and multi-seed stability across three prediction tasks',fontsize=11,fontweight='bold',y=.995)
    for ext,kw in [('svg',{}),('pdf',{}),('png',{'dpi':600}),('preview.png',{'dpi':180})]:
        name='Figure8_comprehensive_model_comparison.'+ext if ext!='preview.png' else 'Figure8_comprehensive_model_comparison_preview.png'
        fig.savefig(OUT/name,bbox_inches='tight',facecolor='white',**kw)
    plt.close(fig)

    for f in ['table_A_single_run_paired.tsv','table_B_multiseed_stability.tsv','table_C_paired_inference.tsv']:
        (OUT/f).write_bytes((REV/f).read_bytes())
    meta={'figure':'Figure 8','baseline_scope':'formal 5-seed summaries','learned_model_scope':'3-seed mean, SD, and raw seeds','paired_inference':'kept separate in table_C','methods_per_task':{'task1':4,'task2':7,'task3':7}}
    (OUT/'README.json').write_text(json.dumps(meta,indent=2)+'\n')
    files=sorted(p for p in OUT.iterdir() if p.is_file() and p.name!='SHA256SUMS.json')
    (OUT/'SHA256SUMS.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files},indent=2)+'\n')
    print(json.dumps(meta,indent=2))

if __name__=='__main__':main()
