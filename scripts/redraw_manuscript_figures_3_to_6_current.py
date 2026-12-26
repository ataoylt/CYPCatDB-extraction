#!/usr/bin/env python3
"""Redraw manuscript Figures 3–6 from the audited current data snapshot."""
from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import sqlite3
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.colors import LinearSegmentedColormap
import networkx as nx
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Descriptors, Draw, rdMolDescriptors
from sklearn.decomposition import PCA

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
AN = Path("/Users/yangliantao/Desktop/PCYPCatDB_MODEL_CODE_V1_20261201/results_156_20261201/analysis")
OUT = ROOT / "outputs/manuscript_figures_20261202/redrawn_current"
SRC = OUT / "source_data"

BLUE = "#3B6EA8"; CYAN = "#4CB7B9"; GREEN = "#4B9B67"
ORANGE = "#E69F47"; RED = "#C95D63"; PURPLE = "#8B6FB3"
GOLD = "#D5A928"; NAVY = "#24445F"; GRAY = "#70757A"; LIGHT = "#E9EEF2"
PALETTE = [BLUE, ORANGE, GREEN, PURPLE, RED, CYAN, GOLD, "#8C6D5A", "#6F8F9D", "#B07AA1"]

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7.2,
    "axes.titlesize": 8.5, "axes.labelsize": 7.5,
    "xtick.labelsize": 6.7, "ytick.labelsize": 6.7,
    "legend.fontsize": 6.4, "axes.linewidth": 0.65,
    "svg.fonttype": "none", "pdf.fonttype": 42,
})


def rows(path):
    with Path(path).open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, records, fields):
    with Path(path).open("w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=fields)
        w.writeheader(); w.writerows(records)


def panel(ax, label):
    ax.text(-0.11, 1.06, label, transform=ax.transAxes, fontsize=10,
            fontweight="bold", va="top", ha="left")


def clean(ax, grid=False):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    if grid:
        ax.grid(axis="x", color="#D8DEE3", lw=0.45, zorder=0)
    else:
        ax.grid(False)


def export(fig, stem):
    for ext, kw in [("svg", {}), ("pdf", {}), ("png", {"dpi": 600}), ("preview.png", {"dpi": 180})]:
        name = f"{stem}.{ext}" if ext != "preview.png" else f"{stem}_preview.png"
        fig.savefig(OUT / name, bbox_inches="tight", facecolor="white", **kw)
    plt.close(fig)


def family(name):
    m = re.search(r"CYP\s*(\d+)", (name or "").upper())
    return f"CYP{m.group(1)}" if m else "Other / unassigned"


def db_snapshot():
    con = sqlite3.connect(DB)
    con.row_factory = sqlite3.Row
    events = [dict(r) for r in con.execute("select * from event where is_public_candidate=1")]
    assess = {r["event_id"]: dict(r) for r in con.execute("select * from event_assessment")}
    seq_enz = {r[0] for r in con.execute("select enzyme_id from formal_reference_sequence")}
    paper_events = {r[0] for r in con.execute("select distinct event_id from paper_event")}
    con.close()
    return events, assess, seq_enz, paper_events


def figure3(events, assess, seq_enz, paper_events):
    n = len(events)
    enz = len({r["enzyme_id"] for r in events})
    org = len({r["source_organism"] for r in events if r["source_organism"]})
    structs = sum(r["structure_released"] == "Y" for r in events)
    seq_events = sum(r["enzyme_id"] in seq_enz for r in events)
    paper_n = sum(r["event_id"] in paper_events for r in events)

    fig = plt.figure(figsize=(7.25, 7.0))
    gs = fig.add_gridspec(3, 2, height_ratios=[0.78, 1.25, 1.25], hspace=0.47, wspace=0.45)

    ax = fig.add_subplot(gs[0, :]); ax.axis("off"); panel(ax, "a")
    cards = [("Catalytic\nevents", n, BLUE), ("Enzyme\nidentities", enz, GREEN),
             ("Source\nlabels", org, ORANGE), ("Released\nstructures", structs, PURPLE),
             ("Events with\nreference sequence", seq_events, CYAN), ("Events linked\nto papers", paper_n, GOLD)]
    for i, (label, value, color) in enumerate(cards):
        x = 0.015 + i * 0.163
        ax.add_patch(plt.Rectangle((x, .17), .147, .67, fc="#F7F9FB", ec="#D6DEE5", lw=.7,
                                   transform=ax.transAxes, clip_on=False))
        ax.add_patch(plt.Rectangle((x, .17), .012, .67, fc=color, ec="none", transform=ax.transAxes))
        ax.text(x+.075, .59, f"{value:,}", transform=ax.transAxes, ha="center", va="center",
                fontsize=15, fontweight="bold", color=NAVY)
        ax.text(x+.075, .33, label, transform=ax.transAxes, ha="center", va="center", fontsize=5.8, linespacing=1.15)
    ax.text(.015, .04, "Current audited database snapshot · SHA256 7b5425cd…afe5c59 · 2,661 public-candidate events",
            transform=ax.transAxes, color=GRAY, fontsize=6.2)

    ax = fig.add_subplot(gs[1, 0]); panel(ax, "b")
    disp = Counter((assess.get(r["event_id"], {}).get("positive_disposition") or "NOT_ASSESSED") for r in events)
    order = ["NOT_ASSESSED", "LITERATURE_ASSOCIATION", "VERIFIED_CORE", "FUNCTIONAL_SUPPORT",
             "UNRESOLVED", "EXCLUDED_HISTORY", "HOLD_FOR_HUMAN"]
    labels = ["Not assessed", "Literature association", "Verified core", "Functional support",
              "Unresolved", "Excluded history", "Human hold"]
    vals = [disp[x] for x in order]
    yy = np.arange(len(order))[::-1]
    ax.hlines(yy, 0, vals, color="#D8E0E6", lw=2.2)
    ax.scatter(vals, yy, s=38, c=[GRAY, BLUE, GREEN, CYAN, ORANGE, RED, PURPLE], zorder=3)
    for y, v in zip(yy, vals): ax.text(v+28, y, f"{v:,}", va="center", fontsize=6.6)
    ax.set_yticks(yy, labels); ax.set_xlabel("Events"); ax.set_title("Evidence disposition", loc="left", fontweight="bold")
    ax.set_xlim(0, max(vals)*1.18); clean(ax, grid=True)

    ax = fig.add_subplot(gs[1, 1]); panel(ax, "c")
    rt = Counter((r["reaction_type"] or "Unspecified").strip() for r in events)
    top = rt.most_common(8); other = n - sum(v for _, v in top)
    labs = [x for x,_ in top] + (["Remaining types"] if other else [])
    vv = [v for _,v in top] + ([other] if other else [])
    idx = np.arange(len(vv))[::-1]
    ax.barh(idx, vv, color=[PALETTE[i % len(PALETTE)] for i in range(len(vv))], height=.68)
    for y,v in zip(idx,vv): ax.text(v+12,y,f"{v:,}",va="center",fontsize=6.3)
    ax.set_yticks(idx, labs); ax.set_xlabel("Events"); ax.set_title("Reported reaction types", loc="left", fontweight="bold")
    clean(ax, grid=True)

    ax = fig.add_subplot(gs[2, 0]); panel(ax, "d")
    fc = Counter(family(r["reported_enzyme"]) for r in events)
    fam = [(k,v) for k,v in fc.most_common(10) if k != "Other / unassigned"]
    f_labs = [x for x,_ in fam]; f_vals=[v for _,v in fam]
    y=np.arange(len(fam))[::-1]
    ax.barh(y, f_vals, color=BLUE, height=.64)
    for yy0,v in zip(y,f_vals): ax.text(v+8,yy0,f"{v:,}",va="center",fontsize=6.2)
    ax.set_yticks(y,f_labs); ax.set_xlabel("Events"); ax.set_title("Most represented CYP families",loc="left",fontweight="bold")
    clean(ax, grid=True)

    ax = fig.add_subplot(gs[2, 1]); panel(ax, "e")
    patterns = Counter()
    for r in events:
        s = r["structure_released"] == "Y"
        q = r["enzyme_id"] in seq_enz
        p = r["event_id"] in paper_events
        patterns[(s,q,p)] += 1
    pats = sorted(patterns, key=patterns.get, reverse=True)
    values=[patterns[x] for x in pats]; x=np.arange(len(pats))
    ax.bar(x, values, color=NAVY, width=.68)
    for xx,v in zip(x,values): ax.text(xx,v+18,f"{v:,}",ha="center",fontsize=6.0)
    ax.set_ylabel("Events"); ax.set_xticks(x, [""]*len(x)); ax.set_title("Data-completeness combinations",loc="left",fontweight="bold")
    clean(ax)
    inset=ax.inset_axes([0,-.30,1,.27]); inset.set_xlim(-.5,len(pats)-.5); inset.set_ylim(-.5,2.5); inset.axis("off")
    for j, lab in enumerate(["Structure", "Sequence", "Paper"]): inset.text(-.62,2-j,lab,ha="right",va="center",fontsize=6.1)
    for i,pat in enumerate(pats):
        for j,on in enumerate(pat):
            inset.scatter(i,2-j,s=17,fc=GREEN if on else "white",ec=GREEN if on else "#BFC7CE",lw=.6)
        ys=[2-j for j,on in enumerate(pat) if on]
        if len(ys)>1: inset.plot([i,i],[min(ys),max(ys)],color=GREEN,lw=1,zorder=0)

    fig.suptitle("Current composition and evidence state of PCYPCatDB", fontsize=11, fontweight="bold", y=.995)
    export(fig, "Figure3_current_database_landscape")
    write_tsv(SRC/"Figure3_summary.tsv", [{"metric":l,"value":v} for l,v,_ in cards], ["metric","value"])


def molecule_data():
    recs=rows(AN/"chemical/reaction_network_nodes.tsv")
    out=[]
    for r in recs:
        mol=Chem.MolFromSmiles(r["canonical_isomeric_smiles"])
        if mol is None: continue
        fp=AllChem.GetMorganGenerator(radius=2,fpSize=2048).GetFingerprint(mol)
        out.append((r,mol,fp))
    return out


def diverse_indices(fps, k=8):
    chosen=[int(np.argmax([fp.GetNumOnBits() for fp in fps]))]
    while len(chosen)<min(k,len(fps)):
        scores=[]
        for i,fp in enumerate(fps):
            if i in chosen: scores.append(-1); continue
            scores.append(min(1-DataStructs.TanimotoSimilarity(fp,fps[j]) for j in chosen))
        chosen.append(int(np.argmax(scores)))
    return chosen


def figure4():
    dat=molecule_data(); recs=[x[0] for x in dat]; mols=[x[1] for x in dat]; fps=[x[2] for x in dat]
    arr=np.array([list(fp) for fp in fps],dtype=float)
    xy=PCA(n_components=2,random_state=20261202).fit_transform(arr)
    roles=["substrate & product" if ";" in r["roles"] else r["roles"] for r in recs]
    role_colors={"substrate":BLUE,"product":ORANGE,"substrate & product":GREEN}
    allsim=[]
    for i in range(len(fps)):
        for j in range(i+1,len(fps)): allsim.append(DataStructs.TanimotoSimilarity(fps[i],fps[j]))
    scaff=Counter(r["murcko_scaffold"] or "Acyclic" for r in recs)
    ring=[rdMolDescriptors.CalcNumRings(m) for m in mols]
    fsp3=[rdMolDescriptors.CalcFractionCSP3(m) for m in mols]
    mw=[Descriptors.MolWt(m) for m in mols]
    heavy=[m.GetNumHeavyAtoms() for m in mols]

    fig=plt.figure(figsize=(7.25,7.25)); gs=fig.add_gridspec(3,2,height_ratios=[1.4,1.2,1],hspace=.42,wspace=.35)
    ax=fig.add_subplot(gs[0,:]); ax.axis("off"); panel(ax,"a")
    idx=diverse_indices(fps,8)
    for k,i in enumerate(idx):
        box=ax.inset_axes([.01+(k%4)*.247, .52-(k//4)*.49, .23, .43]); box.axis("off")
        img=Draw.MolToImage(mols[i],size=(360,250),kekulize=True)
        box.imshow(img)
        name=recs[i]["preferred_names"].split(" | ")[0]
        if len(name)>25: name=name[:23]+"…"
        box.text(.5,-.02,name,transform=box.transAxes,ha="center",va="top",fontsize=6.2,fontstyle="italic")
    ax.set_title("Diversity-selected representatives from 68 structure-qualified compounds",loc="left",fontweight="bold",pad=10)

    ax=fig.add_subplot(gs[1,0]); panel(ax,"b")
    for role in ["substrate","product","substrate & product"]:
        ii=[i for i,x in enumerate(roles) if x==role]
        ax.scatter(xy[ii,0],xy[ii,1],s=23,c=role_colors[role],label=f"{role.title()} (n={len(ii)})",alpha=.82,edgecolors="white",lw=.35)
    ax.set_xlabel("Morgan-fingerprint PC1"); ax.set_ylabel("PC2"); ax.set_title("Chemical-space projection",loc="left",fontweight="bold")
    ax.legend(frameon=False,loc="best"); clean(ax)

    ax=fig.add_subplot(gs[1,1]); panel(ax,"c")
    bins=np.linspace(0,1,21); ax.hist(allsim,bins=bins,color=PURPLE,alpha=.88,edgecolor="white",lw=.35)
    med=float(np.median(allsim)); ax.axvline(med,color=NAVY,lw=1.2,ls="--")
    ax.text(med+.025,ax.get_ylim()[1]*.88,f"median = {med:.2f}\n2,278 pairs",color=NAVY,fontsize=6.6)
    ax.set_xlabel("Morgan Tanimoto similarity"); ax.set_ylabel("Compound pairs"); ax.set_title("Pairwise structural similarity",loc="left",fontweight="bold")
    clean(ax)

    ax=fig.add_subplot(gs[2,0]); panel(ax,"d")
    ring_cat=Counter("≥4" if x>=4 else str(x) for x in ring); cats=["0","1","2","3","≥4"]
    vals=[ring_cat[x] for x in cats]
    ax.bar(np.arange(5),vals,color=[CYAN,BLUE,GREEN,ORANGE,PURPLE],width=.7)
    for i,v in enumerate(vals): ax.text(i,v+.7,str(v),ha="center",fontsize=6.3)
    ax.set_xticks(np.arange(5),cats); ax.set_xlabel("Ring count"); ax.set_ylabel("Compounds")
    ax.set_title("Molecular complexity",loc="left",fontweight="bold"); clean(ax)
    ia=ax.inset_axes([.47,.47,.49,.46])
    ia.hist(fsp3,bins=np.linspace(0,1,11),color=RED,alpha=.78,edgecolor="white",lw=.3)
    ia.set_xlabel("Fsp3",fontsize=5.6); ia.set_ylabel("Compounds",fontsize=5.6); ia.tick_params(labelsize=5.2)
    clean(ia)

    ax=fig.add_subplot(gs[2,1]); panel(ax,"e")
    sizes=sorted(scaff.values(),reverse=True); ax.plot(np.arange(1,len(sizes)+1),sizes,marker="o",ms=2.8,lw=1,color=GREEN)
    ax.fill_between(np.arange(1,len(sizes)+1),sizes,0,color=GREEN,alpha=.13)
    ax.set_xlabel("Murcko scaffold rank"); ax.set_ylabel("Compounds per scaffold")
    ax.set_title(f"Scaffold occupancy · {len(scaff)} scaffolds · {sum(v==1 for v in sizes)} singletons",loc="left",fontweight="bold")
    clean(ax)
    ax.text(.98,.93,f"MW {min(mw):.0f}–{max(mw):.0f}\nHeavy atoms {min(heavy)}–{max(heavy)}",transform=ax.transAxes,ha="right",va="top",fontsize=6.3,color=GRAY)

    fig.suptitle("Chemical diversity of the current evidence-qualified reaction set",fontsize=11,fontweight="bold",y=.995)
    export(fig,"Figure4_current_chemical_diversity")
    write_tsv(SRC/"Figure4_compounds.tsv",recs,list(recs[0]))


def figure5():
    nodes=rows(AN/"chemical/reaction_network_nodes.tsv"); edges=rows(AN/"chemical/reaction_network_edges.tsv")
    cand=rows(AN/"inputs/pathway_event_map_candidates.tsv"); cov=rows(AN/"chemical/pathway_coverage.tsv")
    name={r["compound_id"]:r["preferred_names"].split(" | ")[0] for r in nodes}
    G=nx.DiGraph()
    for r in nodes: G.add_node(r["compound_id"],role=r["roles"])
    for r in edges: G.add_edge(r["source_compound_id"],r["target_compound_id"],reaction=r["reaction_type"],enzyme=r["enzyme_name"])
    pos=nx.spring_layout(G,seed=20261202,k=.62,iterations=300)
    comps=sorted([len(x) for x in nx.weakly_connected_components(G)],reverse=True)

    fig=plt.figure(figsize=(7.25,6.7)); gs=fig.add_gridspec(2,2,height_ratios=[1.45,1],width_ratios=[1.5,1],hspace=.38,wspace=.32)
    ax=fig.add_subplot(gs[0,0]); panel(ax,"a")
    role_col={"substrate":BLUE,"product":ORANGE,"product;substrate":GREEN,"substrate;product":GREEN}
    nc=[role_col.get(G.nodes[n].get("role"),GRAY) for n in G.nodes]
    deg=np.array([G.degree(n) for n in G.nodes]); ns=18+deg*11
    nx.draw_networkx_edges(G,pos,ax=ax,edge_color="#AAB6BF",width=.55,alpha=.62,arrows=True,arrowsize=5,connectionstyle="arc3,rad=0.06")
    nx.draw_networkx_nodes(G,pos,ax=ax,node_color=nc,node_size=ns,edgecolors="white",linewidths=.35)
    top_nodes=sorted(G.nodes,key=lambda n:G.degree(n),reverse=True)[:7]
    for n in top_nodes:
        txt=name.get(n,n)
        if len(txt)>18: txt=txt[:16]+"…"
        x,y=pos[n]; ax.text(x,y+.035,txt,fontsize=4.9,ha="center",va="bottom",path_effects=[patheffects.withStroke(linewidth=1.8,foreground="white")])
    ax.set_title("Strict reaction network",loc="left",fontweight="bold")
    ax.text(0,1.005,"68 compounds · 100 directed events",transform=ax.transAxes,fontsize=6.3,color=GRAY,va="bottom")
    ax.axis("off")
    for lab,col,x in [("Substrate only",BLUE,.02),("Product only",ORANGE,.28),("Both roles",GREEN,.53)]:
        ax.scatter(x,.01,s=24,c=col,transform=ax.transAxes); ax.text(x+.025,.01,lab,transform=ax.transAxes,va="center",fontsize=6)

    ax=fig.add_subplot(gs[0,1]); panel(ax,"b")
    pathways={"bia_morphine":"BIA / morphine rule", "mia_vinblastine":"MIA / vinblastine rule", "taxol":"Paclitaxel rule"}
    pc=Counter(r["pathway_id"] for r in cand); labs=list(pathways); vals=[pc[x] for x in labs]
    y=np.arange(len(labs))[::-1]
    ax.barh(y,vals,color=[PURPLE,GREEN,ORANGE],height=.55)
    ax.set_yticks(y,[pathways[x] for x in labs]); ax.set_xlim(0,max(vals)+1.4); ax.set_xlabel("Rule candidates")
    for yy,v in zip(y,vals): ax.text(v+.08,yy,str(v),va="center",fontweight="bold")
    ax.set_title("Pathway-rule candidates",loc="left",fontweight="bold"); clean(ax,grid=True)
    ax.text(.98,.97,"0 CURATED · 6 RULE_CANDIDATE",transform=ax.transAxes,fontsize=6.5,
            fontweight="bold",color=RED,ha="right",va="top")

    ax=fig.add_subplot(gs[1,0]); panel(ax,"c")
    cc=Counter(comps); xx=sorted(cc); yy=[cc[x] for x in xx]
    ax.bar(xx,yy,color=CYAN,width=.72)
    ax.set_xlabel("Compounds per weakly connected component"); ax.set_ylabel("Components")
    ax.set_title(f"Network fragmentation · {len(comps)} components",loc="left",fontweight="bold"); clean(ax,grid=True)
    ax.text(.97,.92,f"Largest component: {max(comps)} compounds\nMedian component: {np.median(comps):.0f}",transform=ax.transAxes,ha="right",va="top",fontsize=6.5,color=NAVY)

    ax=fig.add_subplot(gs[1,1]); panel(ax,"d"); ax.axis("off")
    classes=Counter(r["biosynthetic_class"] for r in cov)
    ax.set_title("Curated denominator status for 10 target pathways",loc="left",fontweight="bold")
    y0=.84
    for i,(cl,n) in enumerate(sorted(classes.items())):
        y=y0-i*.16
        ax.add_patch(plt.Rectangle((.03,y-.055),.62,.095,fc="#F3F6F8",ec="#D4DCE2",lw=.6,transform=ax.transAxes))
        ax.text(.06,y,cl.replace("_"," ").title(),transform=ax.transAxes,va="center",fontsize=7)
        ax.text(.61,y,str(n),transform=ax.transAxes,va="center",ha="right",fontsize=8,fontweight="bold",color=NAVY)
    ax.text(.03,.12,"Coverage remains NA_NO_CURATED_DENOMINATOR\nfor all 10 pathways; no strict coverage percentage is plotted.",transform=ax.transAxes,fontsize=6.6,color=RED,
            bbox=dict(boxstyle="round,pad=.4",fc="#FFF7ED",ec="#F0C58F"))

    fig.suptitle("Current biosynthetic-network evidence and pathway-mapping readiness",fontsize=11,fontweight="bold",y=.995)
    export(fig,"Figure5_current_pathway_network_and_mapping")
    write_tsv(SRC/"Figure5_pathway_candidates.tsv",cand,list(cand[0])); write_tsv(SRC/"Figure5_pathway_denominators.tsv",cov,list(cov[0]))


@dataclass
class Node:
    name:str=""; length:float=0.0; children:list=field(default_factory=list); x:float=0.; y:float=0.


def parse_newick(text):
    text=text.strip().rstrip(";"); i=0
    def token(stops):
        nonlocal i
        s=i
        while i<len(text) and text[i] not in stops: i+=1
        return text[s:i]
    def subtree():
        nonlocal i
        node=Node()
        if text[i]=="(":
            i+=1
            while True:
                node.children.append(subtree())
                if text[i]==",": i+=1; continue
                if text[i]==")": i+=1; break
            node.name=token(":,()")
        else:
            node.name=token(":,()")
        if i<len(text) and text[i]==":":
            i+=1; v=token(",()")
            try: node.length=float(v)
            except ValueError: node.length=0.
        return node
    return subtree()


def layout_tree(root):
    leaves=[]
    def walk(n,depth):
        n.x=depth+n.length
        if not n.children:
            n.y=len(leaves); leaves.append(n)
        else:
            for c in n.children: walk(c,n.x)
            n.y=float(np.mean([c.y for c in n.children]))
    walk(root,0); return leaves


def figure6():
    seq=rows(AN/"inputs/sequences.tsv")
    byid={r["sequence_id"]:r for r in seq}
    fam=Counter(family(r["enzyme_name"]) for r in seq)
    clusters=[]
    for t in [30,40,50,60,70,80,90]:
        with (AN/f"sequence/cluster_{t:03d}_cluster.tsv").open() as fh:
            rr=list(csv.reader(fh,delimiter="\t"))
        clusters.append((t,len({r[0] for r in rr if r})))
    with (AN/"sequence/mmseqs_all_vs_all.tsv").open() as fh:
        mm=list(csv.reader(fh,delimiter="\t"))
    within=[]; between=[]
    for r in mm:
        if len(r)<3: continue
        q=r[0]; target=r[1]
        if q>=target: continue
        qid=q.split("|")[0]; tid=target.split("|")[0]
        if qid not in byid or tid not in byid: continue
        ident=float(r[2])
        (within if family(byid[qid]["enzyme_name"])==family(byid[tid]["enzyme_name"]) else between).append(ident)
    motif=[]
    rgx=re.compile(r"F..G...C.G")
    for r in seq:
        m=rgx.search(r["protein_sequence"])
        if m: motif.append(m.group())
    aa="ACDEFGHIKLMNPQRSTVWY"; mat=np.zeros((10,len(aa)))
    for s in motif:
        for j,ch in enumerate(s):
            if ch in aa: mat[j,aa.index(ch)]+=1
    if motif: mat/=len(motif)

    tree=parse_newick((AN/"sequence/cyp_reference.treefile").read_text()); leaves=layout_tree(tree)
    maxx=max(x.x for x in leaves)
    fam_order=[x for x,_ in fam.most_common(9) if x!="Other / unassigned"]
    fcol={f:PALETTE[i] for i,f in enumerate(fam_order)}

    fig=plt.figure(figsize=(7.25,7.0)); gs=fig.add_gridspec(2,2,height_ratios=[1.55,1],width_ratios=[1.25,1],hspace=.38,wspace=.36)
    ax=fig.add_subplot(gs[0,0]); panel(ax,"a")
    top=[x for x in fam.most_common(10) if x[0]!="Other / unassigned"][:9]
    labs=[x for x,_ in top]+["Other families"]; vals=[v for _,v in top]+[len(seq)-sum(v for _,v in top)]
    y=np.arange(len(vals))[::-1]; ax.barh(y,vals,color=PALETTE[:9]+[GRAY],height=.66)
    for yy,v in zip(y,vals): ax.text(v+.7,yy,str(v),va="center",fontsize=6.2)
    ax.set_yticks(y,labs); ax.set_xlabel("Unique reference sequences"); ax.set_title("CYP-family composition",loc="left",fontweight="bold"); clean(ax,grid=True)

    ax=fig.add_subplot(gs[0,1]); panel(ax,"b")
    def draw(n):
        if n.children:
            ys=[c.y for c in n.children]
            ax.plot([n.x,n.x],[min(ys),max(ys)],color="#B8C0C7",lw=.28)
            for c in n.children:
                ax.plot([n.x,c.x],[c.y,c.y],color="#B8C0C7",lw=.28); draw(c)
    draw(tree)
    for leaf in leaves:
        sid=leaf.name.split("|")[0]; f=family(byid.get(sid,{}).get("enzyme_name",""))
        ax.plot([leaf.x,maxx*1.025],[leaf.y,leaf.y],color=fcol.get(f,"#C9CED2"),lw=.55)
    ax.set_xlim(0,maxx*1.04); ax.set_ylim(-4,len(leaves)+3); ax.set_yticks([]); ax.set_xlabel("Substitutions per site")
    ax.set_title("IQ-TREE topology · 408 tips",loc="left",fontweight="bold"); clean(ax)

    ax=fig.add_subplot(gs[1,0]); panel(ax,"c")
    parts=ax.violinplot([within,between],positions=[1,2],showmedians=True,widths=.72)
    for body,col in zip(parts["bodies"],[BLUE,ORANGE]): body.set_facecolor(col); body.set_edgecolor("none"); body.set_alpha(.8)
    for k in ["cbars","cmins","cmaxes","cmedians"]: parts[k].set_color(NAVY); parts[k].set_linewidth(.7)
    ax.set_xticks([1,2],[f"Within family\n(n={len(within):,})",f"Between families\n(n={len(between):,})"])
    ax.set_ylabel("MMseqs2 sequence identity"); ax.set_title("Pairwise sequence divergence",loc="left",fontweight="bold"); clean(ax)
    ax2=ax.inset_axes([.59,.54,.38,.39]); ax2.plot([x for x,_ in clusters],[y for _,y in clusters],marker="o",ms=3,color=GREEN)
    ax2.set_xlabel("Identity threshold (%)",fontsize=5.6); ax2.set_ylabel("Clusters",fontsize=5.6); ax2.tick_params(labelsize=5.2); clean(ax2)

    ax=fig.add_subplot(gs[1,1]); panel(ax,"d")
    cmap=LinearSegmentedColormap.from_list("motif",["white",CYAN,NAVY])
    im=ax.imshow(mat.T,aspect="auto",origin="lower",cmap=cmap,vmin=0,vmax=1)
    ax.set_yticks(np.arange(len(aa)),list(aa)); ax.set_xticks(np.arange(10),list("FxxGxxxCxG"))
    ax.set_xlabel("Consensus motif position"); ax.set_ylabel("Amino acid")
    ax.set_title(f"Heme-binding motif · detected in {len(motif)}/{len(seq)} sequences",loc="left",fontweight="bold")
    cb=fig.colorbar(im,ax=ax,fraction=.046,pad=.03); cb.set_label("Residue frequency")

    fig.suptitle("Sequence diversity, phylogeny and conserved heme-binding motif",fontsize=11,fontweight="bold",y=.995)
    export(fig,"Figure6_current_sequence_phylogeny")
    write_tsv(SRC/"Figure6_sequences.tsv",seq,list(seq[0]))


def main():
    OUT.mkdir(parents=True,exist_ok=True); SRC.mkdir(exist_ok=True)
    events,assess,seq_enz,paper_events=db_snapshot()
    figure3(events,assess,seq_enz,paper_events); figure4(); figure5(); figure6()
    metadata={
        "database":str(DB), "database_sha256":hashlib.sha256(DB.read_bytes()).hexdigest(),
        "analysis_root":str(AN), "figures":[3,4,5,6],
        "snapshot_counts":{"events":len(events),"strict_chemical_events":100,"unique_compounds":68,"reference_sequences":408,"curated_pathway_mappings":0,"rule_candidates":6,"pathways_without_denominator":10},
    }
    (OUT/"DATA_PROVENANCE.json").write_text(json.dumps(metadata,indent=2)+"\n")
    files=sorted(p for p in OUT.rglob("*") if p.is_file() and p.name!="SHA256SUMS.json")
    man={str(p.relative_to(OUT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    (OUT/"SHA256SUMS.json").write_text(json.dumps(man,indent=2)+"\n")
    print(json.dumps(metadata["snapshot_counts"],indent=2))


if __name__=="__main__": main()
