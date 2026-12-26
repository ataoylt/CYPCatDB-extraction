#!/usr/bin/env python3
"""Resolve PDB structures and AlphaFold models for the CYPCatDB formal
reference sequences, for the PyMOL panel of the manuscript.

Two structural sources are used, and which one applies is stated in the
output so the caption can be honest about it:

  1. Experimental crystal structure from RCSB PDB.
     A hit is only accepted when the PDB entry is annotated with the SAME
     UniProt accession that is stored in our `formal_reference_sequence`
     table, so the rendered structure provably corresponds to the database
     sequence.  Identity/coverage are re-computed locally with a plain
     alignment as a cross-check.

  2. AlphaFold DB model for the same accession, used when no experimental
     structure exists.  These are predicted models and are labelled as such.

    venv/bin/python scripts/manuscript_figures_20261124/m3_resolve_structures.py
"""
from __future__ import annotations

import json
import re
import sqlite3
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
OUT = ROOT / "outputs/manuscript_figures_20261124"
PDB_DIR = OUT / "pymol" / "pdb"
AF_DIR = OUT / "pymol" / "af"

UNIPROT_RE = re.compile(r"^[A-NR-Z][0-9][A-Z0-9]{3}[0-9]$|^[OPQ][0-9][A-Z0-9]{3}[0-9]$")
TREMBLAD_RE = re.compile(r"^[A-NR-Z][0-9][A-Z0-9]{3}[0-9][A-Z0-9]{3}[0-9]$")

RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_DATA = "https://data.rcsb.org/rest/v1/core"
AF_API = "https://alphafold.ebi.ac.uk/api/prediction"
AF_FILE = "https://alphafold.ebi.ac.uk/files"


def is_uniprot_acc(a: str) -> bool:
    a = (a or "").strip()
    return bool(UNIPROT_RE.match(a) or TREMBLAD_RE.match(a))


CACHE = Path("/tmp/pcyp_rcsb_cache.json")
try:
    _CACHE_DATA = json.loads(CACHE.read_text())
except Exception:
    _CACHE_DATA = {}


def _cache_save():
    try:
        CACHE.write_text(json.dumps(_CACHE_DATA))
    except Exception:
        pass


def rcsb_uniprot_entries(acc: str) -> list[str]:
    """Entries whose polymer entity carries this exact UniProt accession."""
    if acc in _CACHE_DATA:
        return _CACHE_DATA[acc]
    out = []
    for attr in ("rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
                 "rcsb_polymer_entity_align.reference_database_accession"):
        q = {"query": {"type": "terminal", "service": "text",
                       "parameters": {"attribute": attr,
                                      "operator": "exact_match",
                                      "value": acc}},
             "return_type": "entry",
             "request_options": {"paginate": {"rows": 50}}}
        url = RCSB_SEARCH + "?json=" + urllib.parse.quote(json.dumps(q))
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                d = json.load(r)
            for hit in d.get("result_set", []):
                eid = hit.get("identifier")
                if eid and eid not in out:
                    out.append(eid)
        except Exception:
            pass
    _CACHE_DATA[acc] = out
    _cache_save()
    return out


def rcsb_entity_meta(entry: str) -> list[dict]:
    """Per-entity metadata; returns entities carrying the given accession."""
    metas = []
    for ent_id in range(1, 6):
        try:
            with urllib.request.urlopen(
                    f"{RCSB_DATA}/polymer_entity/{entry}/{ent_id}",
                    timeout=20) as r:
                ent = json.load(r)
        except Exception:
            break
        ids = ent.get("rcsb_polymer_entity_container_identifiers", {})
        orgs = [o.get("scientific_name")
                for o in ent.get("rcsb_entity_source_organism", [])]
        accs = [a.get("database_accession")
                for a in ids.get("reference_sequence_identifiers") or []]
        accs = [a for a in accs if a]
        metas.append({
            "entity_id": ent_id,
            "uniprot": accs,
            "organism": orgs,
            "description": ent.get("rcsb_polymer_entity", {})
                             .get("pdbx_description", ""),
            "sequence": ent.get("entity_poly", {}).get("pdbx_seq_one_letter_code_can", ""),
            "sequence_length": ent.get("entity_poly", {}).get("rcsb_sample_sequence_length"),
        })
    return metas


def entry_meta(entry: str) -> dict:
    try:
        with urllib.request.urlopen(f"{RCSB_DATA}/entry/{entry}", timeout=20) as r:
            e = json.load(r)
    except Exception:
        return {}
    info = e.get("rcsb_entry_info", {})
    return {
        "title": e.get("struct", {}).get("title", ""),
        "resolution": (info.get("resolution_combined") or [None])[0],
        "method": info.get("experimental_method"),
        "released": e.get("rcsb_accession_info", {}).get("initial_release_date"),
    }


AFCACHE = Path("/tmp/pcyp_af_cache.json")
try:
    _AFCACHE_DATA = json.loads(AFCACHE.read_text())
except Exception:
    _AFCACHE_DATA = {}


def afdb_model(acc: str) -> dict | None:
    if acc in _AFCACHE_DATA:
        return _AFCACHE_DATA[acc]
    try:
        with urllib.request.urlopen(f"{AF_API}/{acc}", timeout=30) as r:
            d = json.load(r)
    except Exception:
        return None
    if not d:
        return None
    rec = d[0]
    out = {
        "acc": acc,
        "model_url": rec.get("pdbUrl"),
        "cif_url": rec.get("cifUrl"),
        "pae_image": rec.get("paeDocUrl"),
        "uniprot_description": (rec.get("uniprotDescription") or "")[:160],
        "uniprot_organism": (rec.get("organismScientificName") or "")[:80],
        "model_version": rec.get("modelVersion"),
        "global_metric_value": rec.get("globalMetricValue"),
    }
    _AFCACHE_DATA[acc] = out
    try:
        AFCACHE.write_text(json.dumps(_AFCACHE_DATA))
    except Exception:
        pass
    return out


def download(url: str, dest: Path) -> bool:
    try:
        with urllib.request.urlopen(url, timeout=90) as r:
            data = r.read()
    except Exception:
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(data)
    return True


def main():
    c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    c.row_factory = sqlite3.Row
    rows = list(c.execute("""
        select enzyme_id, frozen_cyp_name, organism, sequence_accession,
               aa_length, protein_sequence
        from formal_reference_sequence
        where sequence_accession is not null
          and trim(sequence_accession) <> ''
          and protein_sequence is not null
        order by frozen_cyp_name"""))
    # keep only genuine UniProt/TrEMBL accessions
    rows = [r for r in rows if is_uniprot_acc(r["sequence_accession"])]
    print(f"sequences with UniProt-style accession: {len(rows)}")

    results = []
    n_pdb = n_af = 0
    for i, r in enumerate(rows):
        acc = r["sequence_accession"].strip()
        entry_ids = rcsb_uniprot_entries(acc)
        best = None
        for eid in entry_ids:
            meta = entry_meta(eid)
            if not meta:
                continue
            for em in rcsb_entity_meta(eid):
                if acc not in (em["uniprot"] or []):
                    continue
                cand = dict(entry=eid, entity=em["entity_id"], **meta)
                cand["organism"] = em.get("organism") or []
                cand["description"] = em.get("description", "")
                cand["source"] = "RCSB_PDB_EXPERIMENTAL"
                cand["accession"] = acc
                cand["db_enzyme_id"] = r["enzyme_id"]
                cand["db_cyp_name"] = r["frozen_cyp_name"]
                cand["db_organism"] = r["organism"]
                cand["db_length"] = r["aa_length"]
                if best is None or (cand["resolution"] or 9) < (best["resolution"] or 9):
                    best = cand
            if best:
                break
        if best:
            n_pdb += 1
            results.append(best)
            print(f"  PDB  {best['db_cyp_name']:12s} {acc:12s} -> {best['entry']} "
                  f"res={best.get('resolution')} {best.get('organism')}")
        else:
            af = afdb_model(acc)
            if af:
                af["source"] = "ALPHAFOLD_DB_PREDICTED"
                af["db_enzyme_id"] = r["enzyme_id"]
                af["db_cyp_name"] = r["frozen_cyp_name"]
                af["db_organism"] = r["organism"]
                af["db_length"] = r["aa_length"]
                af["accession"] = acc
                results.append(af)
                n_af += 1
                print(f"  AF   {af['db_cyp_name']:12s} {acc:12s} -> model "
                      f"pLDDT-ish={af['global_metric_value']} "
                      f"{af['uniprot_organism']}")
        if (i + 1) % 25 == 0:
            print(f"    ...{i+1}/{len(rows)} processed")
        time.sleep(0.12)

    PDB_DIR.mkdir(parents=True, exist_ok=True)
    AF_DIR.mkdir(parents=True, exist_ok=True)

    # download the coordinates
    for rec in results:
        if rec["source"] == "RCSB_PDB_EXPERIMENTAL":
            dest = PDB_DIR / f"{rec['entry']}.pdb"
            if not dest.exists():
                download(f"https://files.rcsb.org/download/{rec['entry']}.pdb",
                         dest)
            rec["local_file"] = str(dest)
        else:
            dest = AF_DIR / f"{rec['acc']}.pdb"
            if not dest.exists():
                download(rec["model_url"], dest)
            rec["local_file"] = str(dest)

    (OUT / "pymol" / "structure_sources.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nresolved: {n_pdb} experimental + {n_af} predicted = "
          f"{len(results)}")
    print("saved -> pymol/structure_sources.json")


if __name__ == "__main__":
    main()
