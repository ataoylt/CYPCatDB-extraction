#!/usr/bin/env python3
"""Independent, evidence-bounded Sesamin Reference Pathway V1 (no V3 writes)."""
from __future__ import annotations
import csv, hashlib, json, time
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import urlopen
from urllib.error import HTTPError, URLError
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from rdkit import Chem
from rdkit.Chem import Draw, rdDepictor

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"outputs/reference_biosynthetic_pathway_panel_v1_20261203/sesamin_reference_pathway_v1"; RAW=OUT/"raw_pubchem"
MASTER=ROOT/"deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv"
SHA="d147db1b1f4188b18b9ee57a5adc9a62765a25083ed7e7d6f27527b1b8f17236"
plt.rcParams.update({"font.family":"Arial","svg.fonttype":"none","pdf.fonttype":42})
INK,GRAY,TEAL,AMBER="#1E3442","#75808A","#008675","#C87910"
NODES=[("S01","Coniferyl alcohol",1549095),("S02","(+)-Pinoresinol",73399),("S03","(+)-Piperitol",10247670),("S04","(+)-Sesamin",72307)]
EDGES=[
 ("E01","S01","S02","Oxidative coupling / dirigent context","NON_CYP_UNRESOLVED","ROUTE_CONTEXT","NO_V3_EVENT","dashed_amber","Specific sesame coupling catalyst is not asserted as a direct-edge identity."),
 ("E02","S02","S03","CYP81Q1","CYP","PRIMARY_DIRECT","PCYP_EVT_43d09ec5c89df69f","solid_teal","First methylenedioxy bridge."),
 ("E03","S03","S04","CYP81Q1","CYP","PRIMARY_DIRECT","PCYP_EVT_6b81cdef09280498","solid_teal","Second methylenedioxy bridge."),
]
SOURCES=[
 ("S01","16785429","10.1104/pp.106.085910","Primary enzyme experiment","CYP81Q1 alone makes (+)-sesamin from (+)-pinoresinol via (+)-piperitol by two methylenedioxy-bridge formations."),
 ("S02","33562414","10.3390/molecules26040926","Review route context","Sesame furofuran lignan formation begins with coniferyl-alcohol dimerization followed by dioxole formation."),
]

def h(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def tsv(p,rows):
 with p.open("w",newline="",encoding="utf-8") as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t");w.writeheader();w.writerows(rows)
def pc(n,cid):
 url=f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IsomericSMILES,InChIKey/JSON"; out=RAW/f"{n}_CID{cid}.json"
 for i in range(3):
  try:
   with urlopen(url,timeout=45) as r: raw=r.read()
   out.write_bytes(raw);x=json.loads(raw)["PropertyTable"]["Properties"][0]
   return {"PubChem_CID":str(x["CID"]),"Isomeric_SMILES":x["SMILES"],"InChIKey":x["InChIKey"],"Structure_Status":"PUBCHEM_CID_ARCHIVED","Raw_File":str(out.relative_to(OUT)),"Raw_SHA256":h(out),"Query_URL":url}
  except (HTTPError,URLError,KeyError,ValueError,json.JSONDecodeError) as e:
   if i==2:
    err=out.with_suffix(".error.json");err.write_text(json.dumps({"url":url,"error":str(e),"retrieved_utc":datetime.now(timezone.utc).isoformat()},indent=2),encoding="utf-8")
    return {"PubChem_CID":str(cid),"Isomeric_SMILES":"","InChIKey":"","Structure_Status":"PUBCHEM_UNRESOLVED","Raw_File":str(err.relative_to(OUT)),"Raw_SHA256":h(err),"Query_URL":url}
   time.sleep(1.5*(i+1))
def img(s,n):
 m=Chem.MolFromSmiles(s)
 if not m: raise ValueError(n)
 rdDepictor.Compute2DCoords(m);d=Draw.MolDraw2DSVG(480,280);d.drawOptions().bondLineWidth=1.35;d.drawOptions().addStereoAnnotation=False;d.DrawMolecule(m);d.FinishDrawing();(OUT/"molecule_svgs"/f"{n}.svg").write_text(d.GetDrawingText(),encoding="utf-8");return Draw.MolToImage(m,size=(480,280),kekulize=True)
def plot(rows):
 by={r["Node_ID"]:r for r in rows};pos={"S01":.12,"S02":.37,"S03":.62,"S04":.87};fig=plt.figure(figsize=(14.5,6.3),facecolor="white")
 fig.text(.04,.95,"Sesamin biosynthesis | Independent reference pathway",fontsize=24,weight="bold",color=INK,va="top")
 fig.text(.04,.905,"Sesamum indicum  •  coniferyl alcohol to (+)-sesamin  •  evidence-bounded lignan branch",fontsize=11.5,style="italic",color=INK,va="top")
 fig.text(.04,.87,"The wider phenylpropanoid pathway is not expanded; the first oxidative coupling retains an explicit enzyme-identity limitation.",fontsize=9.2,color=GRAY,va="top")
 fig.patches.append(FancyBboxPatch((.035,.20),.93,.57,transform=fig.transFigure,boxstyle="round,pad=.008,rounding_size=.014",facecolor="#F3F1EC",edgecolor="none",zorder=0))
 fig.text(.055,.75,"01  Lignan coupling and sequential CYP81Q1 methylenedioxy-bridge formation",fontsize=10,weight="bold",color="#586B72",va="top")
 for eid,a,b,label,cls,tier,mapid,style,lim in EDGES:
  x1,x2=pos[a],pos[b];c=TEAL if style=="solid_teal" else AMBER;dash="-" if style=="solid_teal" else "--"
  fig.patches.append(FancyArrowPatch((x1+.09,.52),(x2-.09,.52),transform=fig.transFigure,arrowstyle="-|>",mutation_scale=14,lw=2,color=c,linestyle=dash,zorder=2))
  fig.text((x1+x2)/2,.61,label,ha="center",va="bottom",fontsize=8,color=c,weight="bold")
  note=("V3 Event "+mapid.replace("PCYP_EVT_","")) if mapid.startswith("PCYP") else f"{eid} · {tier}"
  fig.text((x1+x2)/2,.41,note,ha="center",va="top",fontsize=5.9,color=c)
 for nid,x in pos.items():
  r=by[nid];ax=fig.add_axes([x-.09,.43,.18,.17],zorder=3);ax.set_axis_off();ax.imshow(img(r["Isomeric_SMILES"],nid),aspect="auto") if r["Isomeric_SMILES"] else ax.text(.5,.5,"structure\nunresolved",ha="center")
  fig.text(x,.395,r["Node_Name"],ha="center",va="top",fontsize=8.5,color=INK,weight="bold" if nid=="S04" else "normal")
 for i,(c,st,lab) in enumerate([(TEAL,"-","Frozen V3 CYP mapping (annotation only)"),(AMBER,"--","Unresolved catalyst identity")]):
  x=.07+i*.43;fig.add_artist(plt.Line2D([x,x+.035],[.12,.12],transform=fig.transFigure,color=c,lw=2,linestyle=st));fig.text(x+.045,.12,lab,fontsize=7.4,color=INK,va="center")
 fig.text(.04,.045,"Independent reference figure only. It does not modify V3, create Events, or report coverage/ablation. The coniferyl-alcohol coupling edge is retained as route context, not as a named sesame enzyme claim.",fontsize=7.1,color=GRAY,va="bottom")
 for ext in ("svg","pdf"):fig.savefig(OUT/f"PATHWAY.{ext}",bbox_inches="tight",facecolor="white")
 fig.savefig(OUT/"PATHWAY.png",dpi=500,bbox_inches="tight",facecolor="white");fig.savefig(OUT/"PATHWAY_preview.png",dpi=170,bbox_inches="tight",facecolor="white");plt.close(fig)
def main():
 OUT.mkdir(parents=True,exist_ok=True);RAW.mkdir(exist_ok=True);(OUT/"molecule_svgs").mkdir(exist_ok=True)
 if h(MASTER)!=SHA:raise RuntimeError("frozen master SHA256 drift")
 rows=[{"Node_ID":n,"Node_Name":name,**pc(n,cid)} for n,name,cid in NODES];tsv(OUT/"NODES.tsv",rows);by={r["Node_ID"]:r for r in rows}
 edges=[]
 for e in EDGES:
  eid,a,b,label,cls,tier,mapid,style,lim=e;edges.append({"Reference_Edge_ID":eid,"Substrate_Node_ID":a,"Substrate":by[a]["Node_Name"],"Product_Node_ID":b,"Product":by[b]["Node_Name"],"Catalyst_or_Process":label,"Catalyst_Class":cls,"Evidence_Boundary":tier,"V3_Mapping_Annotation":mapid,"Visual_Semantics":style,"Reference_Species":"Sesamum indicum","Limitation":lim})
 tsv(OUT/"EDGES.tsv",edges);tsv(OUT/"SOURCES.tsv",[{"Source_ID":a,"PMID":b,"DOI":c,"Evidence_Type":d,"Evidence_Summary":e,"PubMed_URL":f"https://pubmed.ncbi.nlm.nih.gov/{b}/"} for a,b,c,d,e in SOURCES]);tsv(OUT/"MAPPING.tsv",[{"Reference_Edge_ID":x["Reference_Edge_ID"],"V3_Mapping_Annotation":x["V3_Mapping_Annotation"],"Mapping_Status":"FROZEN_EVENT_ANNOTATION" if x["V3_Mapping_Annotation"].startswith("PCYP") else "NO_FROZEN_EVENT_ASSERTED"} for x in edges])
 (OUT/"LIMITATIONS.md").write_text("# Limitations\n\n- The coniferyl-alcohol to (+)-pinoresinol coupling is reference-route context; a specific sesame coupling enzyme is not asserted.\n- CYP81Q1 reactions are supported as sequential methylenedioxy-bridge steps.\n- PCYPCatDB mappings are read-only V3 annotations; this panel does not produce coverage or ablation results.\n",encoding="utf-8");plot(rows)
 (OUT/"README.md").write_text(f"# Sesamin Reference Pathway V1\n\nIndependent external reference layer. Frozen-master SHA256 checked read-only: `{SHA}`.\n\nRun: `/opt/anaconda3/bin/python3 scripts/build_sesamin_reference_pathway_v1.py`\n",encoding="utf-8")
 fs=sorted(p for p in OUT.rglob("*") if p.is_file() and p.name!="SHA256SUMS");(OUT/"SHA256SUMS").write_text("".join(f"{h(p)}  {p.relative_to(OUT)}\n" for p in fs),encoding="utf-8");print(f"Created {OUT}")
if __name__=="__main__":main()
