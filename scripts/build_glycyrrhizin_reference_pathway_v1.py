#!/usr/bin/env python3
"""Create an independent, evidence-bounded glycyrrhizin reference pathway.

This builder is a companion to the artemisinin reference panel.  It does not
modify any frozen PCYPCatDB table or V3 ledger; two V3 Event IDs are displayed
only as read-only annotations on already mapped CYP reactions.
"""
from __future__ import annotations

import csv, hashlib, json, time, textwrap
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/reference_biosynthetic_pathway_panel_v1_20261203/glycyrrhizin_reference_pathway_v1"
RAW = OUT / "raw_pubchem"
MASTER = ROOT / "deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
MASTER_SHA = "d147db1b1f4188b18b9ee57a5adc9a62765a25083ed7e7d6f27527b1b8f17236"
plt.rcParams.update({"font.family": "Arial", "svg.fonttype": "none", "pdf.fonttype": 42})

INK, GRAY, TEAL, AMBER = "#1E3442", "#75808A", "#008675", "#C87910"
NODES = [
    ("G01", "2,3-Oxidosqualene", 5366020),
    ("G02", "β-Amyrin", 73145),
    ("G03", "11-Oxo-β-amyrin", 20055661),
    ("G04", "Glycyrrhetinic acid", 10114),
    ("G05", "Glycyrrhetinic acid 3-O-glucuronide", 161800),
    ("G06", "Glycyrrhizin", 14982),
]
SOURCES = [
    ("S01", "18779566", "10.1073/pnas.0803876105", "Primary enzyme experiment", "CYP88D6 catalyzes sequential C-11 oxidation of β-amyrin to 11-oxo-β-amyrin."),
    ("S02", "22128119", "10.1105/tpc.111.089177", "Primary enzyme experiment", "CYP72A154 performs three sequential C-30 oxidation steps from 11-oxo-β-amyrin to glycyrrhetinic acid."),
    ("S03", "31095780", "10.1111/tpj.14409", "Primary enzyme experiment", "UGT73P12 catalyzes the second glucuronosylation from glycyrrhetinic acid 3-O-monoglucuronide to glycyrrhizin."),
]
# source, target, label, class, evidence, V3 mapping, line style, limitation
EDGES = [
    ("E01", "G01", "G02", "β-Amyrin synthase", "NON_CYP_ENZYME", "ROUTE_CONTEXT", "NO_V3_EVENT", "solid_gray", "Upstream committed-scaffold step; this panel does not assert a separately verified β-AS Event."),
    ("E02", "G02", "G03", "CYP88D6", "CYP", "PRIMARY_DIRECT", "PCYP_EVT_47d556e5dcd015b8", "solid_teal", "C-11 sequential oxidation is represented as its experimentally supported net product."),
    ("E03", "G03", "G04", "CYP72A154", "CYP", "PRIMARY_DIRECT_NET", "PCYP_EVT_3fce6fd4f49d93d0", "solid_teal", "Three C-30 oxidations are represented as one source-supported net edge; unobserved intermediates are not drawn as resolved nodes."),
    ("E04", "G04", "G05", "First glucuronosyltransferase unresolved", "NON_CYP_UNRESOLVED", "UNRESOLVED", "NO_V3_EVENT", "dashed_amber", "The cited UGT73P12 study establishes the second, not the first, glucuronosylation."),
    ("E05", "G05", "G06", "UGT73P12 + UDP-glucuronic acid", "NON_CYP_ENZYME", "PRIMARY_DIRECT", "NO_V3_EVENT", "solid_gray", "Final second glucuronosylation."),
]
POS = {"G01":(.11,.65), "G02":(.35,.65), "G03":(.59,.65), "G04":(.20,.34), "G05":(.51,.34), "G06":(.82,.34)}

def sha(p: Path) -> str:
    h=hashlib.sha256(); h.update(p.read_bytes()); return h.hexdigest()

def write_tsv(path: Path, rows: list[dict[str,str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)

def get_cid(node_id: str, cid: int) -> dict[str,str]:
    url=f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IsomericSMILES,InChIKey/JSON"
    target=RAW/f"{node_id}_CID{cid}.json"
    err=target.with_suffix(".error.json")
    for attempt in range(3):
        try:
            with urlopen(url, timeout=45) as r: raw=r.read()
            target.write_bytes(raw); p=json.loads(raw)["PropertyTable"]["Properties"]
            if len(p)!=1: raise ValueError("non-unique property response")
            x=p[0]
            return {"PubChem_CID":str(x["CID"]), "Isomeric_SMILES":x["SMILES"], "InChIKey":x["InChIKey"], "Structure_Status":"PUBCHEM_CID_ARCHIVED", "Raw_File":str(target.relative_to(OUT)), "Raw_SHA256":sha(target), "Query_URL":url}
        except (HTTPError,URLError,KeyError,ValueError,json.JSONDecodeError) as exc:
            if attempt==2:
                err.write_text(json.dumps({"url":url,"error":str(exc),"retrieved_utc":datetime.now(timezone.utc).isoformat()},indent=2),encoding="utf-8")
                return {"PubChem_CID":str(cid),"Isomeric_SMILES":"","InChIKey":"","Structure_Status":"PUBCHEM_UNRESOLVED","Raw_File":str(err.relative_to(OUT)),"Raw_SHA256":sha(err),"Query_URL":url}
            time.sleep(1.5*(attempt+1))
    raise AssertionError

def mol_image(smiles: str, node_id: str):
    mol=Chem.MolFromSmiles(smiles)
    if mol is None: raise ValueError(node_id)
    rdDepictor.Compute2DCoords(mol)
    d=Draw.MolDraw2DSVG(500,280); d.drawOptions().bondLineWidth=1.35; d.drawOptions().addStereoAnnotation=False; d.DrawMolecule(mol); d.FinishDrawing()
    (OUT/"molecule_svgs"/f"{node_id}.svg").write_text(d.GetDrawingText(),encoding="utf-8")
    return Draw.MolToImage(mol,size=(500,280),kekulize=True)

def render(nodes: list[dict[str,str]]) -> None:
    lookup={r["Node_ID"]:r for r in nodes}; fig=plt.figure(figsize=(14.5,7.9),facecolor="white")
    fig.text(.04,.955,"Glycyrrhizin biosynthesis | Independent reference pathway",fontsize=24,weight="bold",color=INK,va="top")
    fig.text(.04,.910,"Glycyrrhiza uralensis  •  2,3-oxidosqualene to glycyrrhizin  •  evidence-bounded net oxidation steps",fontsize=11.5,style="italic",color=INK,va="top")
    fig.text(.04,.875,"Upstream isoprenoid context is not expanded. CYP88D6 and CYP72A154 reactions are shown as experimentally supported net conversions.",fontsize=9.2,color=GRAY,va="top")
    fig.patches.append(FancyBboxPatch((.035,.49),.93,.30,transform=fig.transFigure,boxstyle="round,pad=.008,rounding_size=.014",facecolor="#F1F5F2",edgecolor="none",zorder=0))
    fig.patches.append(FancyBboxPatch((.035,.17),.93,.27,transform=fig.transFigure,boxstyle="round,pad=.008,rounding_size=.014",facecolor="#F5F3EF",edgecolor="none",zorder=0))
    fig.text(.055,.765,"01  Triterpene scaffold and CYP oxidation",fontsize=10,weight="bold",color="#586B72",va="top")
    fig.text(.055,.415,"02  Sequential glucuronidation",fontsize=10,weight="bold",color="#586B72",va="top")
    for e in EDGES:
        eid,a,b,label,cls,tier,mapping,style,lim=e; sx,sy=POS[a]; tx,ty=POS[b]
        c=TEAL if style=="solid_teal" else AMBER if style=="dashed_amber" else GRAY
        dash="--" if "dashed" in style else "-"
        annotation=("V3 Event " + mapping.replace("PCYP_EVT_", "")) if mapping.startswith("PCYP_EVT_") else f"{eid} · {tier}"
        if eid == "E03":
            # A dedicated right-hand channel keeps the long CYP72A154 net
            # conversion visibly separate from the two mapped CYP88D6 labels.
            route=[(sx+.09,sy),(.91,sy),(.91,.455),(tx,.455)]
            for p,q in zip(route[:-2],route[1:-1]):
                fig.add_artist(plt.Line2D([p[0],q[0]],[p[1],q[1]],transform=fig.transFigure,color=c,lw=2,linestyle=dash,zorder=2))
            fig.patches.append(FancyArrowPatch(route[-2],route[-1],transform=fig.transFigure,arrowstyle="-|>",mutation_scale=14,lw=2,color=c,linestyle=dash,zorder=2))
            fig.text(.91,.555,"CYP72A154",ha="center",va="bottom",fontsize=7.2,color=c,weight="bold")
            fig.text(.91,.535,annotation,ha="center",va="top",fontsize=5.8,color=c)
            continue
        arrow=FancyArrowPatch((sx+.09,sy),(tx-.09,ty),transform=fig.transFigure,arrowstyle="-|>",mutation_scale=14,lw=2,color=c,linestyle=dash,zorder=2)
        fig.patches.append(arrow)
        label_y=sy+.080 if sy>.5 else sy+.085
        note_y=sy-.105 if sy>.5 else sy-.095
        fig.text((sx+tx)/2,label_y,textwrap.fill(label, 28),ha="center",va="bottom",fontsize=7.0,color=c,weight="bold")
        fig.text((sx+tx)/2,note_y,annotation,ha="center",va="top",fontsize=5.8,color=c)
    for nid,(x,y) in POS.items():
        row=lookup[nid]; ax=fig.add_axes([x-.09,y-.10,.18,.16],zorder=3); ax.set_axis_off()
        if row["Isomeric_SMILES"]: ax.imshow(mol_image(row["Isomeric_SMILES"],nid),aspect="auto")
        else: ax.text(.5,.5,"structure\nunresolved",ha="center",va="center",color=AMBER)
        fig.text(x,y-.115,textwrap.fill(row["Node_Name"], 27),ha="center",va="top",fontsize=8.2,color=INK,weight="bold" if nid=="G06" else "normal")
    leg=[(TEAL,"-","Frozen V3 CYP mapping (annotation only)"),(GRAY,"-","Non-CYP enzyme"),(AMBER,"--","Unresolved enzyme identity")]
    for i,(c,st,lab) in enumerate(leg):
        x=.06+i*.30; fig.add_artist(plt.Line2D([x,x+.03],[.095,.095],transform=fig.transFigure,color=c,lw=2,linestyle=st)); fig.text(x+.038,.095,lab,fontsize=7.4,color=INK,va="center")
    fig.text(.04,.025,"Independent reference figure only. It does not modify V3, create Events, or report coverage/ablation. Dashed amber E04 preserves the unresolved first glucuronosyltransferase.\nSee EDGES.tsv, SOURCES.tsv, MAPPING.tsv and LIMITATIONS.md for provenance and evidence boundaries.",fontsize=7.1,color=GRAY,va="bottom")
    for ext in ("svg","pdf"): fig.savefig(OUT/f"PATHWAY.{ext}",bbox_inches="tight",facecolor="white")
    fig.savefig(OUT/"PATHWAY.png",dpi=500,bbox_inches="tight",facecolor="white"); fig.savefig(OUT/"PATHWAY_preview.png",dpi=170,bbox_inches="tight",facecolor="white"); plt.close(fig)

def main():
    OUT.mkdir(parents=True,exist_ok=True); RAW.mkdir(exist_ok=True); (OUT/"molecule_svgs").mkdir(exist_ok=True)
    if sha(MASTER)!=MASTER_SHA: raise RuntimeError("frozen master SHA256 drift")
    nodes=[]
    for nid,name,cid in NODES: nodes.append({"Node_ID":nid,"Node_Name":name,**get_cid(nid,cid)})
    write_tsv(OUT/"NODES.tsv",nodes)
    by={r["Node_ID"]:r for r in nodes}; edges=[]
    for e in EDGES:
        eid,a,b,label,cls,tier,mapping,style,lim=e
        edges.append({"Reference_Edge_ID":eid,"Substrate_Node_ID":a,"Substrate":by[a]["Node_Name"],"Product_Node_ID":b,"Product":by[b]["Node_Name"],"Catalyst_or_Process":label,"Catalyst_Class":cls,"Evidence_Boundary":tier,"Visual_Semantics":style,"V3_Mapping_Annotation":mapping,"Reference_Species":"Glycyrrhiza uralensis","Limitation":lim})
    write_tsv(OUT/"EDGES.tsv",edges)
    sources=[{"Source_ID":a,"PMID":b,"DOI":c,"Evidence_Type":d,"Evidence_Summary":e,"PubMed_URL":f"https://pubmed.ncbi.nlm.nih.gov/{b}/"} for a,b,c,d,e in SOURCES]
    write_tsv(OUT/"SOURCES.tsv",sources)
    mappings=[{"Reference_Edge_ID":x["Reference_Edge_ID"],"V3_Mapping_Annotation":x["V3_Mapping_Annotation"],"Mapping_Status":"FROZEN_EVENT_ANNOTATION" if x["V3_Mapping_Annotation"].startswith("PCYP") else "NO_FROZEN_EVENT_ASSERTED"} for x in edges]
    write_tsv(OUT/"MAPPING.tsv",mappings)
    (OUT/"LIMITATIONS.md").write_text("# Limitations\n\n- E03 is a source-supported **net** CYP72A154 oxidation: three sequential C-30 oxidation steps are not redrawn as independent resolved intermediates.\n- The first glucuronosyltransferase (E04) remains unresolved; UGT73P12 establishes only the second glucuronosylation (E05).\n- The two PCYPCatDB Event IDs are read-only V3 annotations. This external reference pathway neither adds Events nor produces V3 coverage or ablation values.\n",encoding="utf-8")
    render(nodes)
    (OUT/"README.md").write_text(f"# Glycyrrhizin Reference Pathway V1\n\nIndependent external-reference layer for *Glycyrrhiza uralensis*. Frozen-master SHA256 checked read-only: `{MASTER_SHA}`.\n\nRun: `/opt/anaconda3/bin/python3 scripts/build_glycyrrhizin_reference_pathway_v1.py`\n",encoding="utf-8")
    files=sorted(p for p in OUT.rglob("*") if p.is_file() and p.name!="SHA256SUMS")
    (OUT/"SHA256SUMS").write_text("".join(f"{sha(p)}  {p.relative_to(OUT)}\n" for p in files),encoding="utf-8")
    print(f"Created {OUT}")
if __name__=="__main__": main()
