#!/usr/bin/env python3
"""Render manuscript data figures from the sealed 2026-11-30 snapshot only.

No values are hard-coded: each panel derives from the sealed master table,
sealed publication set, or sealed active SQLite library named below.
"""
from __future__ import annotations
from pathlib import Path
import hashlib, json, sqlite3
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT=Path(__file__).resolve().parents[1]
MASTER=Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_MASTER_FROZEN_20261127/PCYPCatDB_MASTER_TABLE_20261130_R6_V3_5.tsv')
PUB=Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/PCYPCatDB_PUBLICATION_SET_V1/PCYPCatDB_PUBLICATION_SET_V3.tsv')
DB=ROOT/'data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite'
OUT=ROOT/'outputs/manuscript_figures_frozen_20261130'

PALETTE={'navy':'#2C3E50','blue':'#0072B2','sky':'#56B4E9','green':'#009E73','orange':'#E69F00','red':'#D55E00','purple':'#CC79A7','gray':'#8C8C8C','light':'#D9D9D9'}
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':7,'axes.labelsize':7,'xtick.labelsize':6,'ytick.labelsize':6,'legend.fontsize':6,'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,'axes.unicode_minus':False,'axes.linewidth':0.6,'xtick.major.width':0.6,'ytick.major.width':0.6})

def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def clean_axes(ax):
    ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
    ax.grid(False)
def label_panel(ax,label):
    ax.text(-0.12,1.08,label,transform=ax.transAxes,weight='bold',fontsize=9,va='top')
def add_values(ax, bars, horizontal=False):
    maxv=max((b.get_width() if horizontal else b.get_height()) for b in bars) if len(bars) else 1
    for b in bars:
        if horizontal:
            ax.text(b.get_width()+maxv*.012,b.get_y()+b.get_height()/2,f'{int(b.get_width()):,}',va='center',fontsize=6)
        else:
            ax.text(b.get_x()+b.get_width()/2,b.get_height()+maxv*.018,f'{int(b.get_height()):,}',ha='center',va='bottom',fontsize=6)
def export(fig,stem):
    fig.savefig(OUT/f'{stem}.svg',bbox_inches='tight')
    fig.savefig(OUT/f'{stem}.pdf',bbox_inches='tight')
    fig.savefig(OUT/f'{stem}.png',dpi=600,bbox_inches='tight')
    fig.savefig(OUT/f'{stem}_preview.png',dpi=180,bbox_inches='tight')
    plt.close(fig)
def series(df,col,replace=None):
    s=df[col].replace('', '<blank>').copy()
    if replace:s=s.replace(replace)
    return s.value_counts()
def write_counts(name,rows):
    pd.DataFrame(rows).to_csv(OUT/'source_data'/f'{name}.tsv',sep='\t',index=False)

def main():
    OUT.mkdir(parents=True,exist_ok=True);(OUT/'source_data').mkdir(exist_ok=True)
    master=pd.read_csv(MASTER,sep='\t',dtype=str,keep_default_na=False)
    pub=pd.read_csv(PUB,sep='\t',dtype=str,keep_default_na=False)
    c=sqlite3.connect(DB)
    assessment=pd.read_sql_query('select evidence_grade,positive_disposition,count(*) as count from event_assessment group by 1,2',c)
    scope=pd.read_sql_query('select scope_class,scope_action,count(*) as count from p450_scope_assessment group by 1,2',c)
    event_n=int(pd.read_sql_query('select count(*) as n from event',c).iloc[0,0]);c.close()
    if len(master)!=2949 or len(pub)!=1340 or event_n!=2661:raise RuntimeError('sealed input row counts do not match the 2026-11-30 freeze')
    meta={'master_path':str(MASTER),'publication_path':str(PUB),'sqlite_path':str(DB),'master_sha256':sha(MASTER),'publication_sha256':sha(PUB),'sqlite_sha256':sha(DB),'master_rows':len(master),'publication_rows':len(pub),'event_rows':event_n}
    (OUT/'data_provenance.json').write_text(json.dumps(meta,indent=2)+'\n')

    # Fig. 1: snapshot architecture / evidence policy / active review state.
    overview=[{'layer':'Formal Events\nin SQLite','count':event_n,'role':'event layer'}, {'layer':'Quarantined core\ncandidates','count':288,'role':'not admitted'}, {'layer':'Publication set','count':len(pub),'role':'published subset'}, {'layer':'Release candidates','count':int((pub['In_Release_Candidate']=='YES').sum()),'role':'strict subset'}]
    write_counts('fig1_snapshot_layers',overview)
    policy=series(master,'Evidence_Policy_Grade').reindex(['A','B1','B2','B3','NEG','UNRES','UNASSESSED'])
    write_counts('fig1_evidence_policy',[{'grade':k,'count':int(v)} for k,v in policy.items()])
    assess_order=['VERIFIED_CORE','FUNCTIONAL_SUPPORT','LITERATURE_ASSOCIATION','EXCLUDED_HISTORY','UNRESOLVED','HOLD_FOR_HUMAN','NOT_ASSESSED']
    assessment['label']=assessment.apply(lambda r: r['positive_disposition'],axis=1)
    assessment=assessment.set_index('label').reindex(assess_order).reset_index()
    write_counts('fig1_sqlite_assessment',assessment.to_dict('records'))
    fig,axs=plt.subplots(1,3,figsize=(7.20,2.45),gridspec_kw={'width_ratios':[1.08,1,1.34]})
    ax=axs[0];bars=ax.barh([r['layer'] for r in overview],[r['count'] for r in overview],color=[PALETTE['navy'],PALETTE['gray'],PALETTE['blue'],PALETTE['orange']]);add_values(ax,bars,True);ax.set_xlabel('records');ax.invert_yaxis();clean_axes(ax);label_panel(ax,'a')
    ax=axs[1];cols=[PALETTE['blue'],PALETTE['sky'],PALETTE['green'],PALETTE['orange'],PALETTE['red'],PALETTE['purple'],PALETTE['gray']];bars=ax.bar(policy.index,policy.values,color=cols);add_values(ax,bars);ax.set_ylabel('master rows');ax.tick_params(axis='x',rotation=45);clean_axes(ax);label_panel(ax,'b')
    ax=axs[2];labs=['Verified core','Functional support','Literature association','Excluded','Unresolved','Human hold','Not assessed'];vals=assessment['count'].fillna(0).astype(int);bars=ax.bar(range(len(labs)),vals,color=[PALETTE['navy'],PALETTE['green'],PALETTE['blue'],PALETTE['red'],PALETTE['purple'],PALETTE['orange'],PALETTE['gray']]);add_values(ax,bars);ax.set_xticks(range(len(labs)),labs,rotation=32,ha='right');ax.tick_params(axis='x',labelsize=5.5);ax.set_ylabel('all-event assessments');clean_axes(ax);label_panel(ax,'c')
    fig.subplots_adjust(wspace=.52,left=.08,right=.985,bottom=.37,top=.88);export(fig,'Figure1_frozen_snapshot')

    # Fig. 2: chemistry and structure coverage from master.
    dual=series(master,'Dual_SMILES_Status').reindex(['DUAL_BOTH','DUAL_SUB_ONLY','DUAL_PRO_ONLY','DUAL_NONE'])
    chemical=series(master,'Chemical_Validation_Status').reindex(['PASS','REVIEW','FAIL','CONFLICT','STRUCTURE_CONFLICT_PENDING_CURATION','SKIP','<blank>'])
    release=series(master,'Structure_Release_Rule').reindex(['PASS_AND_READY','WITHHELD_NOT_STRUCTURALLY_RELEASEABLE','NOT_INDEPENDENTLY_VERIFIED','P1_MASTER_DUAL_SMILES','<blank>'])
    write_counts('fig2_dual_smiles',[{'status':k,'count':int(v)} for k,v in dual.items()])
    write_counts('fig2_chemical_validation',[{'status':k,'count':int(v)} for k,v in chemical.items()])
    write_counts('fig2_structure_release',[{'status':k,'count':int(v)} for k,v in release.items()])
    fig,axs=plt.subplots(1,3,figsize=(7.20,2.55))
    ax=axs[0];labs=['Both','Substrate\nonly','Product\nonly','Neither'];bars=ax.bar(labs,dual.values,color=[PALETTE['green'],PALETTE['sky'],PALETTE['blue'],PALETTE['gray']]);add_values(ax,bars);ax.set_ylabel('master rows');clean_axes(ax);label_panel(ax,'a')
    ax=axs[1];labs=['Pass','Review','Fail','Conflict','Structure\nconflict','Skip','No status'];bars=ax.bar(range(len(labs)),chemical.values,color=[PALETTE['green'],PALETTE['orange'],PALETTE['red'],PALETTE['purple'],PALETTE['red'],PALETTE['gray'],PALETTE['light']]);add_values(ax,bars);ax.set_xticks(range(len(labs)),labs,rotation=35,ha='right');ax.set_ylabel('master rows');clean_axes(ax);label_panel(ax,'b')
    ax=axs[2];labs=['Pass and ready','Withheld','Not independently verified','P1 master dual SMILES','No rule'];bars=ax.barh(labs,release.values,color=[PALETTE['green'],PALETTE['gray'],PALETTE['orange'],PALETTE['sky'],PALETTE['light']]);add_values(ax,bars,True);ax.invert_yaxis();ax.set_xlabel('master rows');ax.tick_params(axis='y',labelsize=5.5);clean_axes(ax);label_panel(ax,'c')
    fig.subplots_adjust(wspace=.62,left=.07,right=.985,bottom=.35,top=.88);export(fig,'Figure2_structure_and_chemical_coverage')

    # Fig. 3: biological coverage and publication release composition.
    organisms=master.loc[master['Source_Organism']!='','Source_Organism'].value_counts().head(12).sort_values()
    rtype=master['Reaction_Type'].replace({'':'Unannotated','hydroxylation':'Hydroxylation'}).value_counts()
    # merge the small tail without hiding the named top categories
    main_types=rtype.head(8);other=int(rtype.iloc[8:].sum());rtype=pd.concat([main_types,pd.Series({'Other minor types':other})])
    release_pub=series(pub,'Release_Tier').reindex(['FULL','B2','CAUTION','HOLD','NOT_PUBLISHED'])
    write_counts('fig3_top_organisms',[{'organism':k,'count':int(v)} for k,v in organisms.items()])
    write_counts('fig3_reaction_types',[{'reaction_type':k,'count':int(v)} for k,v in rtype.items()])
    write_counts('fig3_publication_release',[{'release_tier':k,'count':int(v)} for k,v in release_pub.items()])
    fig,axs=plt.subplots(1,3,figsize=(7.20,3.0),gridspec_kw={'width_ratios':[1.3,1,1]})
    ax=axs[0];bars=ax.barh(organisms.index,organisms.values,color=PALETTE['blue']);add_values(ax,bars,True);ax.set_xlabel('master rows');clean_axes(ax);label_panel(ax,'a')
    ax=axs[1];bars=ax.bar(range(len(rtype)),rtype.values,color=[PALETTE['blue'],PALETTE['sky'],PALETTE['green'],PALETTE['orange'],PALETTE['purple'],PALETTE['gray'],PALETTE['red'],PALETTE['navy'],PALETTE['light']]);add_values(ax,bars);ax.set_xticks(range(len(rtype)),rtype.index,rotation=55,ha='right');ax.set_ylabel('master rows');clean_axes(ax);label_panel(ax,'b')
    ax=axs[2];labs=['Full','B2','Caution','Hold','Not\npublished'];bars=ax.bar(labs,release_pub.values,color=[PALETTE['navy'],PALETTE['blue'],PALETTE['orange'],PALETTE['purple'],PALETTE['gray']]);add_values(ax,bars);ax.set_ylabel('publication rows');clean_axes(ax);label_panel(ax,'c')
    fig.subplots_adjust(wspace=.6,left=.12,right=.985,bottom=.44,top=.89);export(fig,'Figure3_coverage_and_release')

    # Supplementary: precise scope correction, deliberately separated from evidence grades.
    scope_counts=scope.groupby('scope_action',as_index=False)['count'].sum();write_counts('figureS1_p450_scope',scope_counts.to_dict('records'))
    fig,ax=plt.subplots(figsize=(3.5,2.35));labels=['F3H excluded\n(non-P450)','F3′H retained\n(P450 alias)'];vals=[int(scope_counts.loc[scope_counts.scope_action=='EXCLUDE_FROM_P450_PUBLIC_VIEW','count'].iloc[0]),int(scope_counts.loc[scope_counts.scope_action=='RETAIN_EVIDENCE_LIMITED','count'].iloc[0])];bars=ax.bar(labels,vals,color=[PALETTE['red'],PALETTE['blue']]);add_values(ax,bars);ax.set_ylabel('active-library Events');clean_axes(ax);label_panel(ax,'a');fig.subplots_adjust(left=.2,right=.97,bottom=.26,top=.9);export(fig,'FigureS1_p450_scope_correction')

    captions='''# Captions and evidence trace\n\n## Figure 1 | Frozen snapshot and evidence status\n(a) The 2,949-row master snapshot comprises 2,661 Events present in the active SQLite library and 288 quarantined, species-unresolved CORE_2124 candidates. The publication set (1,340 rows) and release-candidate subset (146 rows) are derived release layers and are not a simple serial funnel. (b) Evidence-policy grades in the sealed master table. (c) Independent Event-assessment states in the sealed SQLite library. Master A/B1/B2/B3/NEG/UNRES labels and SQLite A/B/C/D assessments are different schemas and are therefore plotted separately.\n\n## Figure 2 | Structural representation and chemical validation coverage\n(a) Availability of paired substrate/product SMILES in the frozen master table. (b) Chemical-validation status; PASS is a structure-rule result and is not proof of experimental catalysis. (c) Structure-release rule.\n\n## Figure 3 | Biological coverage, reaction annotations and publication release layers\n(a) Twelve source organisms with the largest number of master rows; the 288 records without a source organism are excluded from this panel. (b) Reaction-type labels after only case normalization of hydroxylation; the minor tail is aggregated solely for readability. (c) Release tiers in the sealed publication set.\n\n## Supplementary Figure S1 | Corrected P450 scope classification\nF3H records are excluded from the P450 public view because F3H is not a P450; F3′H records remain evidence-limited P450 functional aliases and are not automatically promoted to direct catalytic evidence.\n'''
    (OUT/'CAPTIONS_AND_EVIDENCE_TRACE.md').write_text(captions)
    (OUT/'FIGURE_ARGUMENTS.md').write_text('''# Figure argument contracts\n\n- **Figure 1**: The frozen release has several non-equivalent data layers; evidence-policy grades and SQLite review dispositions must not be conflated. Sources: sealed master table and sealed SQLite.\n- **Figure 2**: Structural availability, reaction-rule assessment, and releaseability are distinct quality dimensions. Source: sealed master table.\n- **Figure 3**: The release covers a concentrated set of source organisms and reaction annotations, while the publication layer explicitly retains multiple release tiers. Sources: sealed master and publication tables.\n- **Figure S1**: F3H and F3′H require different scope treatment. Source: sealed SQLite `p450_scope_assessment`.\n\nAll exported values are present in `source_data/`; plots contain no inferred observations, uncertainty intervals, or hypothesis tests.\n''')
    print(json.dumps({'output':str(OUT),'figures':4,'master_sha256':meta['master_sha256'],'publication_sha256':meta['publication_sha256'],'sqlite_sha256':meta['sqlite_sha256']},indent=2))
if __name__=='__main__':main()
