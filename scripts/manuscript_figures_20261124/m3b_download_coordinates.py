#!/usr/bin/env python3
"""Download the structure coordinates resolved by m3_resolve_structures.py.

Split out from the resolver so the download can be run (and resumed)
independently of the metadata lookup.

    python scripts/manuscript_figures_20261124/m3b_download_coordinates.py
"""
from __future__ import annotations

import json
import time
import urllib.request
from pathlib import Path

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
OUT = ROOT / "outputs/manuscript_figures_20261124"
PY = OUT / "pymol"
PDB_DIR = PY / "pdb"
AF_DIR = PY / "af"


def download(url: str, dest: Path, tries: int = 3) -> bool:
    if dest.exists() and dest.stat().st_size > 1000:
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                data = r.read()
            if len(data) < 500:
                raise ValueError("too small")
            dest.write_bytes(data)
            return True
        except Exception as e:
            if i == tries - 1:
                print(f"    [fail] {dest.name}: {str(e)[:70]}")
                return False
            time.sleep(2 + 3 * i)
    return False


def main():
    src = PY / "structure_sources.json"
    if not src.exists():
        print("run m3_resolve_structures.py first")
        return
    recs = json.loads(src.read_text(encoding="utf-8"))
    print(f"records: {len(recs)}")

    n_pdb = n_af = 0
    for i, r in enumerate(recs):
        acc = r.get("accession")
        if r["source"] == "RCSB_PDB_EXPERIMENTAL":
            entry = r.get("entry")
            if not entry:
                continue
            dest = PDB_DIR / f"{entry}.pdb"
            if download(f"https://files.rcsb.org/download/{entry}.pdb", dest):
                n_pdb += 1
        else:
            url = r.get("model_url")
            if not url:
                continue
            dest = AF_DIR / f"{acc}.pdb"
            if download(url, dest):
                n_af += 1
        if (i + 1) % 50 == 0:
            print(f"  ...{i+1}/{len(recs)}  (pdb={n_pdb} af={n_af})")
        time.sleep(0.1)

    print(f"downloaded: {n_pdb} PDB + {n_af} AlphaFold = {n_pdb+n_af}")


if __name__ == "__main__":
    main()
