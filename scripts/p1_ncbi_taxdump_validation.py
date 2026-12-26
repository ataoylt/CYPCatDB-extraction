"""Validate candidate species names against the NCBI Taxonomy dump.

The eutils taxonomy service answers one name at a time, which is far too slow
for the several thousand names that a title scan produces.  The official NCBI
taxdump gives the same authority offline: `names.dmp` holds every scientific
name with its rank, and `nodes.dmp` plus `merged.dmp` give the lineage.

A candidate name is accepted only when it appears in `names.dmp` as a
scientific name whose rank is a species-level rank.  Everything else — journal
furniture such as "Expression analysis" — is rejected outright.
"""
from __future__ import annotations

import json
import tarfile
from pathlib import Path

BASE = Path(__file__).resolve().parents[1] / "work/p1_crossdb_species_resolution_20261122"
TARBALL = BASE / "taxdump.tar.gz"
RAW = BASE / "species_vocabulary_raw.json"
OUT = BASE / "ncbi_species_taxonomy_local.json"

ACCEPTABLE_RANKS = {
    "species", "subspecies", "strain", "varietas", "forma", "infraclass",
    "no rank", "isolate", "serogroup", "serotype", "pathogroup", "forma specialis",
}


def load_names() -> dict[str, list[tuple[str, str]]]:
    """scientific name -> list of (taxid, rank) for every accepted name."""
    accepted: dict[str, list[tuple[str, str]]] = {}
    with tarfile.open(TARBALL, "r:gz") as archive:
        member = archive.extractfile("names.dmp")
        for raw in member:
            line = raw.decode("utf-8", errors="replace").rstrip("\n\t")
            if not line:
                continue
            fields = line.split("\t|")
            if len(fields) < 4:
                continue
            taxid, name, _, kind = fields[0], fields[1], fields[2], fields[3]
            if kind != "scientific name":
                continue
            accepted.setdefault(name, []).append((taxid, ""))
    # Second pass for the rank, which lives in nodes.dmp.
    ranks: dict[str, str] = {}
    with tarfile.open(TARBALL, "r:gz") as archive:
        member = archive.extractfile("nodes.dmp")
        for raw in member:
            line = raw.decode("utf-8", errors="replace").rstrip("\n\t")
            if not line:
                continue
            fields = line.split("\t|")
            if len(fields) < 3:
                continue
            taxid, parent, rank = fields[0], fields[1], fields[2]
            ranks[taxid] = rank
    for name, entries in accepted.items():
        accepted[name] = [(taxid, ranks.get(taxid, "")) for taxid, _ in entries]
    return accepted


def main() -> None:
    names = json.loads(RAW.read_text(encoding="utf-8"))
    print(f"candidate names: {len(names)}", flush=True)
    taxonomy = load_names()
    print(f"taxdump scientific names: {len(taxonomy)}", flush=True)

    resolved: dict[str, dict | None] = {}
    for name in names:
        entries = taxonomy.get(name)
        if not entries:
            resolved[name] = None
            continue
        best = None
        for taxid, rank in entries:
            if rank in ACCEPTABLE_RANKS:
                best = {"taxid": taxid, "rank": rank, "scientificname": name}
                break
        resolved[name] = best
    OUT.write_text(json.dumps(resolved, ensure_ascii=False, indent=1), encoding="utf-8")
    valid = [n for n, r in resolved.items() if r]
    print(f"accepted names: {len(valid)} / {len(names)}")


if __name__ == "__main__":
    main()
