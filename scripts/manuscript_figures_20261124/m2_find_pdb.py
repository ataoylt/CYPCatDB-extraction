#!/usr/bin/env python3
"""Find PDB entries whose protein sequence matches the CYPCatDB formal
reference sequences, using the RCSB sequence-search API.

This gives the PyMOL panel a defensible basis: every structure rendered is
matched to a sequence that is actually in the database, and the identity is
reported (percent identity, coverage) so the figure caption can state it.

    venv/bin/python scripts/manuscript_figures_20261124/m2_find_pdb.py
"""
from __future__ import annotations

import json
import sqlite3
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "outputs/manuscript_figures_20261124"
SEQSEARCH = "https://search.rcsb.org/rcsbsearch/v2/sequence"

# Organisms that count as "plant" for this manuscript.
PLANT_ORG = [
    "Arabidopsis thaliana", "Oryza sativa", "Zea mays", "Glycine max",
    "Solanum lycopersicum", "Solanum tuberosum", "Populus trichocarpa",
    "Medicago truncatula", "Nicotiana tabacum", "Triticum aestivum",
    "Hordeum vulgare", "Fragaria ananassa", "Vitis vinifera",
    "Cannabis sativa", "Camellia sinensis", "Physcomitrium patens",
    "Brassica napus", "Brassica rapa", "Malus domestica", "Prunus persica",
    "Cucumis sativus", "Capsicum annuum", "Petunia x hybrida",
    "Brachypodium distachyon", "Chlamydomonas reinhardtii",
    "Chlorella vulgaris", "Cyanidioschyzon merolae", "Lathyrus sativus",
    "Lupinus luteus", "Pueraria lobata", "Glycyrrhiza uralensis",
    "Angelica sinensis", "Coptis chinensis", "Rhododendron kanehirai",
    "Lavandula angustifolia", "Artemisia annua", "Strychnos nux-vomica",
    "Catharanthus roseus", "Theobroma cacao", "Coffea arabica",
    "Erythrina variegata", "Lotus japonicus", "Parthenium argentatum",
    "Withania somnifera", "Crataegus pinnatifida", "Nelumbo nucifera",
    "Houttuynia cordata", "Coptis japonica", "Stephania yunnanensis",
    "Papaver somniferum", "Eschscholzia californica", "Sinomenium acutum",
    "Corydalis yanhusuo", "Coptis trifolia", "Salvia miltiorrhiza",
    "Isatis indigotica", "Scutellaria baicalensis", "Glycyrrhiza glabra",
    "Rheum palmatum", "Cassia angustifolia", "Senna obtusifolia",
    "Aloe vera", "Ginseng", "Panax ginseng", "Panax japonicus",
    "Olea europaea", "Quercus", "Eucalyptus", "Betula pendula",
    "Pseudotsuga menziesii", "Picea abies", "Nicotiana benthamiana",
]


def seq_search(seq: str, identity_cut: float = 0.30,
               rows: int = 25) -> list:
    payload = {
        "query": {
            "type": "terminal",
            "service": "sequence",
            "parameters": {
                "evalue_cutoff": 1,
                "identity_cutoff": identity_cut,
                "sequence_type": "protein",
                "value": seq,
            },
        },
        "return_type": "polymer_entity",
        "request_options": {
            "scoring_strategy": "sequence",
            "paginate": {"start": 0, "rows": rows},
        },
    }
    req = urllib.request.Request(
        SEQSEARCH,
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
    )
    try:
        with urllib.request.urlopen(req, timeout=45) as r:
            d = json.load(r)
    except Exception:
        return []
    out = []
    for hit in d.get("result_set", []):
        svc = hit.get("services", [{}])[0]
        nodes = svc.get("nodes", [])
        if not nodes:
            continue
        p = nodes[0].get("match_context", [{}])[0]
        out.append({
            "entity_id": hit.get("identifier"),
            "entry_id": hit.get("entry_id") or svc.get("entry_id"),
            "score": hit.get("score"),
            "identity": p.get("sequence_identity"),
            "evalue": p.get("evalue"),
            "coverage": p.get("query_coverage"),
        })
    return out


def fetch_entry_meta(entry_id: str) -> dict:
    try:
        with urllib.request.urlopen(
                f"https://data.rcsb.org/rest/v1/core/entry/{entry_id}",
                timeout=20) as r:
            e = json.load(r)
    except Exception:
        return {}
    meta = {
        "entry_id": entry_id,
        "title": e.get("struct", {}).get("title", ""),
        "resolution": (e.get("rcsb_entry_info", {})
                       .get("resolution_combined") or [None])[0],
        "method": e.get("rcsb_entry_info", {}).get("experimental_method"),
    }
    # entity 1 metadata
    try:
        with urllib.request.urlopen(
                f"https://data.rcsb.org/rest/v1/core/polymer_entity/"
                f"{entry_id}/1", timeout=20) as r:
            ent = json.load(r)
        meta["organism"] = [o.get("scientific_name")
                            for o in ent.get("rcsb_entity_source_organism", [])]
        meta["description"] = ent.get("rcsb_polymer_entity", {}) \
            .get("pdbx_description", "")
        meta["uniprot"] = ent.get("rcsb_polymer_entity_container_identifiers", {}) \
            .get("uniprot_ids")
    except Exception:
        pass
    # ligands (non-water, non-ion)
    try:
        with urllib.request.urlopen(
                f"https://data.rcsb.org/rest/v1/core/entry/{entry_id}",
                timeout=20) as r:
            e = json.load(r)
        lig = e.get("rcsb_entry_container_identifiers", {}) \
            .get("non_polymer_entity_ids", [])
        names = []
        for l in lig[:12]:
            with urllib.request.urlopen(
                    f"https://data.rcsb.org/rest/v1/core/nonpolymer_entity/"
                    f"{entry_id}/{l}", timeout=15) as r:
                le = json.load(r)
            comp = le.get("pdbx_entity_nonpoly", {}).get("comp_id")
            nm = le.get("rcsb_nonpolymer_entity", {}).get("pdbx_description", "")
            if comp and comp not in ("HOH", "WAT"):
                names.append({"comp_id": comp, "name": nm})
        meta["ligands"] = names
    except Exception:
        meta["ligands"] = []
    return meta


def main():
    c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    c.row_factory = sqlite3.Row
    rows = list(c.execute("""
        select f.enzyme_id, f.frozen_cyp_name, f.organism, f.aa_length,
               f.protein_sequence
        from formal_reference_sequence f
        where f.protein_sequence is not null
          and length(f.protein_sequence) between 300 and 600
        order by f.aa_length desc"""))
    print(f"reference sequences to query: {len(rows)}")

    found = []
    seen_entries = {}
    for i, r in enumerate(rows):
        if i >= 90:          # keep the search bounded
            break
        hits = seq_search(r["protein_sequence"])
        for h in hits:
            eid = h.get("entry_id")
            if not eid:
                continue
            ident = h.get("identity") or 0
            cov = h.get("coverage") or 0
            if ident < 0.40 or cov < 0.60:
                continue
            key = (r["enzyme_id"], eid)
            if key in seen_entries:
                continue
            seen_entries[key] = True
            found.append({
                "db_enzyme_id": r["enzyme_id"],
                "db_cyp_name": r["frozen_cyp_name"],
                "db_organism": r["organism"],
                "db_length": r["aa_length"],
                "pdb_entry": eid,
                "identity": round(ident, 4),
                "coverage": round(cov, 4),
                "evalue": h.get("evalue"),
                "entity_id": h.get("entity_id"),
            })
        if (i + 1) % 10 == 0:
            print(f"  queried {i+1}/{len(rows)}; hits so far {len(found)}")
        time.sleep(0.25)

    print(f"\nraw hits: {len(found)}")

    # keep the best hit per DB sequence, then attach entry metadata
    best = {}
    for f in found:
        k = f["db_enzyme_id"]
        if k not in best or f["identity"] > best[k]["identity"]:
            best[k] = f
    cand = list(best.values())

    enriched = []
    for f in cand:
        meta = fetch_entry_meta(f["pdb_entry"])
        if not meta:
            continue
        orgs = meta.get("organism") or []
        f.update(meta)
        f["is_plant"] = any(o in PLANT_ORG for o in orgs)
        f["plant_match"] = [o for o in orgs if o in PLANT_ORG]
        enriched.append(f)
        print(f"  {f['db_cyp_name']:12s} {f['db_organism'][:28]:30s} "
              f"-> {f['pdb_entry']}  id={f['identity']:.2f} cov={f['coverage']:.2f} "
              f"{orgs}")

    (OUT / "pymol").mkdir(parents=True, exist_ok=True)
    (OUT / "pymol" / "pdb_matches.json").write_text(
        json.dumps(enriched, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nsaved {len(enriched)} matched pairs -> pymol/pdb_matches.json")
    print(f"  plant-organism matches: {sum(1 for e in enriched if e['is_plant'])}")


if __name__ == "__main__":
    main()
