#!/usr/bin/env python3
"""Directed reaction network, pathway coverage and chemical-space analysis."""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import math
from collections import Counter, defaultdict
from pathlib import Path

from common import read_tsv, write_json, write_tsv


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--catalog", type=Path, required=True)
    ap.add_argument("--similarity-threshold", type=float, default=0.5)
    ap.add_argument("--accept-rule-candidates", action="store_true")
    args = ap.parse_args(); args.out.mkdir(parents=True, exist_ok=True)
    try:
        from rdkit import Chem, DataStructs, rdBase
        from rdkit.Chem import Descriptors, rdFingerprintGenerator
        from rdkit.Chem.Scaffolds import MurckoScaffold
    except ImportError as exc: raise SystemExit("RDKit is required") from exc

    events = [r for r in read_tsv(args.input / "events.tsv") if r["chemical_eligible"] == "Y"]
    catalog = read_tsv(args.catalog)
    maps = read_tsv(args.input / "pathway_event_map.tsv")
    accepted = {"CURATED"}
    if args.accept_rule_candidates: accepted.add("RULE_CANDIDATE")
    map_by_event = defaultdict(list)
    for r in maps:
        if r.get("mapping_status") in accepted: map_by_event[r["event_id"]].append(r)

    compounds, invalid = {}, []
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    for e in events:
        for role in ("substrate", "product"):
            smi = e[f"{role}_smiles"].strip(); mol = Chem.MolFromSmiles(smi)
            if mol is None:
                invalid.append({"event_id": e["event_id"], "role": role, "smiles": smi, "reason": "RDKIT_PARSE_FAILED"}); continue
            can = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            cid = "CMP_" + hashlib.sha256(can.encode()).hexdigest()[:20]
            if cid not in compounds:
                scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=True)
                compounds[cid] = {"compound_id": cid, "canonical_isomeric_smiles": can,
                  "molecular_weight": Descriptors.MolWt(mol), "heavy_atom_count": mol.GetNumHeavyAtoms(),
                  "murcko_scaffold": scaffold or "ACYCLIC_NO_MURCKO", "fingerprint": gen.GetFingerprint(mol),
                  "names": set(), "roles": set(), "pathways": set(), "kingdoms": set()}
            compounds[cid]["names"].add(e[f"{role}_name"]); compounds[cid]["roles"].add(role)
            compounds[cid]["kingdoms"].add(e["kingdom_group"])
            for m in map_by_event[e["event_id"]]: compounds[cid]["pathways"].add(m["pathway_id"])
            e[f"{role}_id"] = cid

    edge_rows=[]
    for e in events:
        if not e.get("substrate_id") or not e.get("product_id"): continue
        pathways = map_by_event.get(e["event_id"]) or [{"pathway_id":"UNMAPPED","step_id":"","mapping_status":"UNMAPPED"}]
        for m in pathways:
            edge_rows.append({"event_id":e["event_id"],"source_compound_id":e["substrate_id"],"target_compound_id":e["product_id"],
              "enzyme_id":e["enzyme_id"],"enzyme_name":e["enzyme_name"],"source_organism":e["source_organism"],
              "kingdom_group":e["kingdom_group"],"reaction_type":e["reaction_type"],"pathway_id":m["pathway_id"],
              "step_id":m.get("step_id", ""),"mapping_status":m.get("mapping_status", "")})
    write_tsv(args.out/"reaction_network_edges.tsv",edge_rows)
    node_rows=[]
    for x in compounds.values():
        node_rows.append({"compound_id":x["compound_id"],"preferred_names":" | ".join(sorted(n for n in x["names"] if n)),
          "canonical_isomeric_smiles":x["canonical_isomeric_smiles"],"molecular_weight":f"{x['molecular_weight']:.6f}",
          "heavy_atom_count":x["heavy_atom_count"],"murcko_scaffold":x["murcko_scaffold"],
          "roles":";".join(sorted(x["roles"])),"pathways":";".join(sorted(x["pathways"])),"kingdom_groups":";".join(sorted(x["kingdoms"]))})
    write_tsv(args.out/"reaction_network_nodes.tsv",node_rows)
    write_tsv(args.out/"invalid_structures.tsv",invalid,["event_id","role","smiles","reason"])

    # Sparse pair output plus group distributions; full square matrix is intentionally avoided.
    sim_edges=[]; group_stats=defaultdict(list); vals=list(compounds.values())
    for a,b in itertools.combinations(vals,2):
        sim=float(DataStructs.TanimotoSimilarity(a["fingerprint"],b["fingerprint"]))
        shared_path=sorted(a["pathways"] & b["pathways"])
        shared_kingdom=sorted(a["kingdoms"] & b["kingdoms"])
        group_stats["WITHIN_PATHWAY" if shared_path else "BETWEEN_OR_UNMAPPED_PATHWAY"].append(sim)
        group_stats["WITHIN_KINGDOM" if shared_kingdom else "BETWEEN_KINGDOM"].append(sim)
        if sim >= args.similarity_threshold:
            sim_edges.append({"compound_id_1":a["compound_id"],"compound_id_2":b["compound_id"],"tanimoto":f"{sim:.6f}",
                              "shared_pathways":";".join(shared_path),"shared_kingdoms":";".join(shared_kingdom)})
    write_tsv(args.out/"chemical_similarity_edges.tsv",sim_edges)
    stats=[]
    for group,v in group_stats.items():
        v=sorted(v); n=len(v)
        if not n: continue
        stats.append({"comparison_group":group,"n_pairs":n,"mean":sum(v)/n,"median":v[n//2],
                      "q05":v[int(.05*(n-1))],"q95":v[int(.95*(n-1))]})
    write_tsv(args.out/"chemical_similarity_summary.tsv",stats)

    scaffold_rows=[]
    for group, items in itertools.chain(
        (("ALL",vals),),
        (("PATHWAY:"+p,[x for x in vals if p in x["pathways"]]) for p in sorted({p for x in vals for p in x["pathways"]})),
        (("KINGDOM:"+k,[x for x in vals if k in x["kingdoms"]]) for k in sorted({k for x in vals for k in x["kingdoms"]}))):
        sc=Counter(x["murcko_scaffold"] for x in items); n=len(items)
        scaffold_rows.append({"group":group,"n_compounds":n,"n_scaffolds":len(sc),
          "scaffold_diversity":(len(sc)/n if n else ""),"singleton_scaffold_fraction":(sum(v==1 for v in sc.values())/len(sc) if sc else "")})
    write_tsv(args.out/"murcko_scaffold_summary.tsv",scaffold_rows)

    cat={r["pathway_id"]:r for r in catalog}; cov=[]
    for pid,c in cat.items():
        pe=[x for x in edge_rows if x["pathway_id"]==pid]
        observed={x["step_id"] for x in pe if x["step_id"]}
        total=int(c["total_steps"]) if c.get("total_steps","").isdigit() else None
        total_cyp=int(c["total_cyp_steps"]) if c.get("total_cyp_steps","").isdigit() else None
        obs_cyp=len(observed)
        cov.append({"pathway_id":pid,"pathway_name":c.get("pathway_name"),"biosynthetic_class":c.get("biosynthetic_class"),
          "recorded_events":len({x["event_id"] for x in pe}),"recorded_step_ids":len(observed),"total_steps":total or "",
          "total_cyp_steps":total_cyp or "","pathway_step_coverage":(len(observed)/total if total else "NA_NO_CURATED_DENOMINATOR"),
          "cyp_step_coverage":(obs_cyp/total_cyp if total_cyp else "NA_NO_CURATED_DENOMINATOR"),
          "complete_cyp_steps":"Y" if total_cyp and obs_cyp==total_cyp else ("N" if total_cyp else "NA_NO_CURATED_DENOMINATOR")})
    write_tsv(args.out/"pathway_coverage.tsv",cov)
    write_json(args.out/"chemical_analysis_summary.json",{"rdkit_version":rdBase.rdkitVersion,"eligible_events":len(events),
      "network_edges":len(edge_rows),"unique_compounds":len(compounds),"invalid_structures":len(invalid),
      "similarity_threshold":args.similarity_threshold,"similarity_edges":len(sim_edges),
      "pathway_mapping_policy":"CURATED only" if not args.accept_rule_candidates else "CURATED + explicitly requested RULE_CANDIDATE",
      "coverage_policy":"NA when curated pathway denominator is absent"})


if __name__=="__main__": main()

