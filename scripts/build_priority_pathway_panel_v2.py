#!/usr/bin/env python3
"""Initialize the versioned reference layer for complete-pathway coverage.

No frozen record is changed. Existing V1 edge decisions are imported, while
new pathway candidates begin in an explicit unresolved state rather than being
treated as pathway maps or coverage denominators.
"""
from __future__ import annotations
import csv, hashlib, json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
MASTER=ROOT/'deliverables/PCYPCatDB_MODEL_CODE_V1/datasets/FROZEN_MASTER_2949.tsv'
V1=ROOT/'outputs/important_pathway_reference_panel_v1_20261203/priority_reference_edges/PRIORITY_REFERENCE_EDGE_LEDGER.tsv'
OUT=ROOT/'outputs/priority_biosynthetic_pathway_panel_v2_20261203'

PATHWAYS=[
 ('paclitaxel','Paclitaxel biosynthesis','diterpenoid','Taxus spp.','geranylgeranyl diphosphate','paclitaxel','UNRESOLVED','https://pubmed.ncbi.nlm.nih.gov/15157877/; https://pubmed.ncbi.nlm.nih.gov/40696759/','Freeze current Taxus species, a single main route, and the permitted late side-chain branches.'),
 ('artemisinin','Artemisinin biosynthesis','sesquiterpenoid','Artemisia annua','farnesyl diphosphate','artemisinin','PARTIAL','https://pubmed.ncbi.nlm.nih.gov/16458889/','Close independent source citations and structures for the non-CYP reference edges.'),
 ('glycyrrhizin','Glycyrrhizin biosynthesis','triterpenoid saponin','Glycyrrhiza uralensis','2,3-oxidosqualene','glycyrrhizin','PARTIAL','https://pubmed.ncbi.nlm.nih.gov/22128119/; https://pubmed.ncbi.nlm.nih.gov/31095780/','Resolve serial versus net CYP72A154 oxidation edges and add glycosylation steps.'),
 ('ginsenoside_ppt','Protopanaxatriol-type ginsenoside aglycone branch','triterpenoid saponin','Panax ginseng','2,3-oxidosqualene','protopanaxatriol','PARTIAL','https://pubmed.ncbi.nlm.nih.gov/22039120/; https://pubmed.ncbi.nlm.nih.gov/22875608/','Add skeleton formation and define whether glycosylated end products enter this pathway scope.'),
 ('tanshinone_iia','Tanshinone IIA biosynthesis','diterpenoid','Salvia miltiorrhiza','geranylgeranyl diphosphate','tanshinone IIA','UNRESOLVED','https://pubmed.ncbi.nlm.nih.gov/26682704/; https://pubmed.ncbi.nlm.nih.gov/33514704/','Freeze target endpoint and resolve confirmed branches before graph extraction.'),
 ('sesamin','Sesamin biosynthesis','lignan','Sesamum indicum','L-phenylalanine','(+)-sesamin','PARTIAL','https://pubmed.ncbi.nlm.nih.gov/16785429/','Add phenylpropanoid and pinoresinol-forming steps with edge-specific sources.'),
 ('luteolin','Luteolin biosynthesis','flavonoid','species to be selected','L-phenylalanine','luteolin','UNRESOLVED','CYP75B Event sources in frozen release','Freeze one representative species and a canonical main route.'),
 ('isoflavonoid_genistein','Genistein biosynthesis','isoflavonoid','legume species to be selected','L-phenylalanine','genistein','UNRESOLVED','https://pubmed.ncbi.nlm.nih.gov/10557230/; https://pubmed.ncbi.nlm.nih.gov/17452423/','Freeze species/end product; distinguish IFS reaction from spontaneous or enzymatic dehydration.'),
 ('berberine','Berberine biosynthesis','benzylisoquinoline alkaloid','species to be selected','L-tyrosine','berberine','UNRESOLVED','https://www.kegg.jp/module/M00945','Freeze a native species-specific main route; do not use engineered bypasses as the reference route.'),
 ('mia_vindoline_catharanthine','Monoterpene indole alkaloid biosynthesis','alkaloid','Catharanthus roseus','tryptophan + secologanin','vindoline/catharanthine','UNRESOLVED','https://www.kegg.jp/module/M00965','Separate the vindoline and catharanthine branches; choose one terminal target per reference graph.'),
 ('brassinolide','Brassinolide biosynthesis','plant hormone','Arabidopsis thaliana','campesterol','brassinolide','PARTIAL','https://pubmed.ncbi.nlm.nih.gov/16024588/','Add the upstream campesterol route and state early/late C-6 oxidation branch convention.'),
 ('indole_glucosinolate','Indole glucosinolate biosynthesis','defense metabolite','Arabidopsis thaliana','L-tryptophan','glucobrassicin','UNRESOLVED','https://www.kegg.jp/module/M00370','Extract the complete glucobrassicin reference graph before searching CYP79B/CYP83B/CYP81F Event matches.'),
]

def digest(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def write(path,rows):
 with path.open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)

def main():
 OUT.mkdir(parents=True,exist_ok=True)
 pathways=[]; gaps=[]
 for pid,name,klass,species,start,end,status,source,note in PATHWAYS:
  pathways.append({'Pathway_ID':pid,'Pathway_Name':name,'Class':klass,'Species':species,'Start_Compound':start,'Final_Product':end,
                    'Curated_Edges_To_Date':'','Mapped_Events_To_Date':'','Total_Reference_Edges':'','CYP_Reference_Edges':'','Mapped_Frozen_Events':'','Unmapped_CYP_Edges':'','Unresolved_Edges':'',
                    'Completeness_Status':status,'Reference_Source':source,'Scope_Note':note,'Coverage_Status':'NOT_EVALUABLE'})
  if status!='PARTIAL':
   gaps.append({'Pathway_ID':pid,'Gap_Type':'REFERENCE_GRAPH_NOT_EXTRACTED','Priority':'HIGH','Required_Evidence':'Versioned, directed external reaction graph with per-edge source and representative-species scope','Current_Status':status,'Resolution_Condition':'All reference edges curated; CYP/non-CYP identity and structures verified.'})
 for pid in ('artemisinin','glycyrrhizin','ginsenoside_ppt','sesamin','brassinolide'):
  gaps.append({'Pathway_ID':pid,'Gap_Type':'PARTIAL_ROUTE_NOT_COVERAGE_READY','Priority':'HIGH','Required_Evidence':'Complete external route, explicit branch convention, and all non-CYP/catalytic context edges','Current_Status':'PARTIAL','Resolution_Condition':'No unresolved edge affecting start-to-end connectivity or CYP-step denominator.'})
 v1=[]
 with V1.open(encoding='utf-8',newline='') as f:
  for r in csv.DictReader(f,delimiter='\t'):
   r['Mapping_Decision']='ACCEPTED_FROZEN_EVENT' if r['edge_status']=='MAPPED_FROZEN_EVENT' else 'REFERENCE_ONLY'
   r['Coverage_Eligible']='N'
   v1.append(r)
 # Additional exact, source-linked CYP edges discovered during V2 review.
 # They improve the mapping ledger but do not make their pathways complete.
 for pathway,step,sub,prod,enzyme,event,pmid,grade,chem,note in [
  ('indole_glucosinolate','IG01','tryptophan','indole-3-acetaldoxime','CYP79B2','PCYP_EVT_0f015993612fa0ec','10681464','A','PASS','Initial IAOx-forming CYP step; downstream graph remains unresolved.'),
  ('indole_glucosinolate','IG02','indole-3-acetaldoxime','1-aci-nitro-2-indolyl-ethane','CYP83B1','PCYP_EVT_4c42acdcd645d551','11805067','B2','PASS','CYP83B1 reaction intermediate; source pathway graph and subsequent steps remain to be curated.'),
  ('mia_vindoline_catharanthine','MIA01','tabersonine','16-hydroxytabersonine','CYP71D351','PCYP_EVT_7d63aff8ed8537f8','24108213','A','PASS','T16H2 starts the foliar vindoline route; the remaining route is not yet complete.'),
 ]:
  v1.append({'pathway_id':pathway,'reference_step_id':step,'substrate':sub,'product':prod,'enzyme_label':enzyme,
             'frozen_event_id':event,'edge_status':'MAPPED_FROZEN_EVENT','reference_source':f'PMID:{pmid}',
             'event_pmid':pmid,'frozen_evidence_grade':grade,'chemical_validation':chem,'note':note,
             'Mapping_Decision':'ACCEPTED_FROZEN_EVENT','Coverage_Eligible':'N'})
 # Counts with the ``To_Date`` suffix are deliberately not denominators.
 by_path={}
 for row in v1:
  by_path.setdefault(row['pathway_id'],[]).append(row)
 for row in pathways:
  edges=by_path.get(row['Pathway_ID'],[])
  row['Curated_Edges_To_Date']=str(len(edges))
  row['Mapped_Events_To_Date']=str(sum(x['Mapping_Decision']=='ACCEPTED_FROZEN_EVENT' for x in edges))
 write(OUT/'PATHWAY_COMPLETENESS_LEDGER.tsv',pathways)
 write(OUT/'REFERENCE_EDGE_LEDGER.tsv',v1)
 write(OUT/'UNRESOLVED_EVIDENCE_GAPS.tsv',gaps)
 # External-source ledger makes the next extraction reproducible and prevents
 # pathway names from being mistaken for curated reaction graphs.
 sources=[
  ('artemisinin','PMID:16458889','primary','CYP71AV1 acts on the artemisinin precursor oxidation series','https://pubmed.ncbi.nlm.nih.gov/16458889/'),
  ('glycyrrhizin','PMID:22128119','primary','CYP72A154 triterpene oxidation in licorice','https://pubmed.ncbi.nlm.nih.gov/22128119/'),
  ('ginsenoside_ppt','PMID:22039120','primary','CYP716A47: dammarenediol-II to protopanaxadiol','https://pubmed.ncbi.nlm.nih.gov/22039120/'),
  ('ginsenoside_ppt','PMID:22875608','primary','CYP716A53v2: protopanaxadiol to protopanaxatriol','https://pubmed.ncbi.nlm.nih.gov/22875608/'),
  ('sesamin','PMID:16785429','primary','CYP81Q1 two methylenedioxy bridges','https://pubmed.ncbi.nlm.nih.gov/16785429/'),
  ('brassinolide','PMID:16024588','primary','CYP85A2 late brassinolide oxidation','https://pubmed.ncbi.nlm.nih.gov/16024588/'),
  ('tanshinone_iia','PMID:26682704','primary','CYP76AH3/CYP76AK1 bifurcating tanshinone route','https://pubmed.ncbi.nlm.nih.gov/26682704/'),
  ('tanshinone_iia','PMID:33514704','primary','CYP71D branch functions in tanshinone biosynthesis','https://pubmed.ncbi.nlm.nih.gov/33514704/'),
  ('paclitaxel','PMID:38360800','primary','Early paclitaxel network reconstruction','https://pubmed.ncbi.nlm.nih.gov/38360800/'),
  ('paclitaxel','PMID:38490987','primary','Taxol highly oxygenated core reaction order','https://pubmed.ncbi.nlm.nih.gov/38490987/'),
  ('mia_vindoline_catharanthine','PMID:25918424','primary','Seven-step tabersonine to vindoline reconstruction','https://pubmed.ncbi.nlm.nih.gov/25918424/'),
  ('indole_glucosinolate','KEGG:M00370','curated_module','Tryptophan to glucobrassicin module','https://www.kegg.jp/module/M00370'),
  ('berberine','KEGG:M00945','curated_module','Reticuline to sanguinarine module; not yet a native berberine reference graph','https://www.kegg.jp/module/M00945'),
 ]
 write(OUT/'SOURCE_RESEARCH_LOG.tsv',[{'Pathway_ID':x[0],'Source_ID':x[1],'Source_Type':x[2],'Scope':x[3],'URL':x[4]} for x in sources])
 readme='''# Priority Biosynthetic Pathway Panel V2\n\nThis directory is the independent, versioned reference layer for building a future complete-pathway coverage figure. It does **not** alter the frozen PCYPCatDB release and it reports **no coverage statistic**.\n\n`PATHWAY_COMPLETENESS_LEDGER.tsv` holds one record per nominated pathway. `REFERENCE_EDGE_LEDGER.tsv` imports the 14 first-pass edges from V1. A green mapping is allowed only for `ACCEPTED_FROZEN_EVENT`; it is not a pathway-coverage result. `UNRESOLVED_EVIDENCE_GAPS.tsv` is the mandatory queue before coverage or ablation analysis.\n\nA route becomes coverage-eligible only when its species, start, end, directed external reference edges, structures, CYP identity, branch rules, and frozen Event mappings are all recorded and the completeness status is `COMPLETE` or explicitly `BRANCHED` with a frozen branch convention.\n'''
 (OUT/'README.md').write_text(readme,encoding='utf-8')
 summary={'frozen_master_sha256':digest(MASTER),'pathways':len(pathways),'reference_edges_imported':len(v1),'accepted_frozen_event_mappings':sum(x['Mapping_Decision']=='ACCEPTED_FROZEN_EVENT' for x in v1),'coverage_eligible_pathways':0,'coverage_calculated':False}
 (OUT/'SUMMARY.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
 print(json.dumps(summary,ensure_ascii=False))
if __name__=='__main__':main()
