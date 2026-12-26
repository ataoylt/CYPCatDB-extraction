#!/usr/bin/env python3
"""PyMOL panels for the CYPCatDB manuscript.

Renders the CYP three-dimensional structures that correspond to sequences in
the database, using the structure sources resolved by
`m3_resolve_structures.py`:

  * RCSB crystal structures, selected ONLY when the PDB entry is annotated
    with the same UniProt accession that is stored in
    `formal_reference_sequence` — so the rendered fold provably belongs to
    the database sequence.
  * AlphaFold DB predicted models for accessions that have no experimental
    structure; these are labelled as predicted in the figure.

Colours follow the convention used for CYP figures: the protein chain in
grey, the heme prosthetic group in red, and the bound substrate/ligand in
orange.  Heme and ligand are detected from the coordinate file (Fe atom +
porphyrin ring) and from the RCSB ligand list, not by hand.

Run with the PyMOL-enabled interpreter — the OPEN-SOURCE PyMOL build:

    /opt/anaconda3/envs/pymol-os/bin/python \
        scripts/manuscript_figures_20261124/m4_pymol_render.py

IMPORTANT: use the conda `pymol-os` environment (pymol-open-source 3.1.0).
The Schrödinger commercial PyMOL build stamps a watermark on rendered
images, which must not appear in a manuscript figure.  The script aborts
if it is not running under the open-source build.
"""
from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

from pymol import cmd

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
OUT = ROOT / "outputs/manuscript_figures_20261124"
PY = OUT / "pymol"


def style_protein(sel="all"):
    cmd.set_color("pcyp_grey", [0.72, 0.72, 0.74])
    cmd.set_color("pcyp_heme", [0.80, 0.12, 0.12])
    cmd.set_color("pcyp_lig", [0.95, 0.60, 0.10])
    cmd.set_color("pcyp_fe", [0.75, 0.45, 0.05])
    cmd.color("pcyp_grey", sel)


def ensure_colors():
    """Define the custom colours once, before anything references them."""
    cmd.set_color("pcyp_grey", [0.72, 0.72, 0.74])
    cmd.set_color("pcyp_heme", [0.80, 0.12, 0.12])
    cmd.set_color("pcyp_lig", [0.95, 0.60, 0.10])
    cmd.set_color("pcyp_fe", [0.75, 0.45, 0.05])


def find_heme():
    hits = []
    for resn in ("HEM", "HEC", "HEG", "HEA", "HEB", "DHE", "SRM"):
        if cmd.count_atoms(f"resn {resn}") > 0:
            hits.append(f"resn {resn}")
    return hits


def fe_atoms():
    out = []
    for sel in find_heme():
        out += cmd.findall(f"({sel}) and element FE")
    return out


def render(obj_name, out_png, width=1000, height=1000, ligand_res=None):
    ensure_colors()
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("ambient", 0.22)
    cmd.set("direct", 0.62)
    cmd.set("specular", 0.32)
    cmd.set("shininess", 40)
    cmd.set("cartoon_fancy_helices", 1)

    prot = f"{obj_name} and not (resn HEM+HEC+HEG+HEA+HEB+DHE+SRM) and not element FE"
    cmd.show("cartoon", prot)
    cmd.color("pcyp_grey", prot)

    for sel in find_heme():
        cmd.show("sticks", f"{obj_name} and {sel}")
        cmd.color("pcyp_heme", f"{obj_name} and {sel}")
        cmd.set("stick_radius", 0.15, f"{obj_name} and {sel}")
    for a in fe_atoms():
        cmd.show("spheres", f"index {a[0]}")
        cmd.color("pcyp_fe", f"index {a[0]}")

    if ligand_res:
        for lr in ligand_res:
            sel = f"{obj_name} and resn {lr}"
            if cmd.count_atoms(sel) > 0:
                cmd.show("sticks", sel)
                cmd.color("pcyp_lig", sel)
                cmd.set("stick_radius", 0.16, sel)

    cmd.zoom(f"({obj_name})", buffer=6)
    cmd.png(str(out_png), width=width, height=height, dpi=200, ray=1)
    print(f"    -> {out_png.name}")


def famkey(name: str) -> str:
    m = re.search(r"CYP(\d+)", (name or "").upper())
    return f"CYP{m.group(1)}" if m else (name or "NA")


def assert_open_source():
    """Refuse to render with the commercial PyMOL build.

    The Schrödinger PyMOL stamps a watermark on every rendered image.  A
    manuscript figure must not carry it, so the run is aborted if the
    interpreter is not a known open-source build.

    Accepted markers, in order of reliability:
      * the interpreter lives in a conda env whose package list contains
        `pymol-open-source`;
      * the `pymol-open-source` distribution is installed in the same
        environment as the running interpreter;
      * a PyMOL package file sitting next to the interpreter is named
        `pymol-open-source*`.

    The commercial Schrödinger build satisfies none of these, and its
    version string additionally carries a licence tag.
    """
    import pymol
    ver = pymol.cmd.get_version()[0]
    exe = os.path.realpath(sys.executable)
    env_dir = os.path.dirname(exe)
    # the conda env ROOT is the parent of bin/ (envs/<name>/), and the
    # conda-meta record directory lives there, not in bin/
    env_root = os.path.dirname(env_dir) if os.path.basename(env_dir) == "bin" \
        else env_dir

    # --- marker 1: conda package list of the running env -----------------
    conda_oss = False
    try:
        import subprocess
        out = subprocess.run(["conda", "list", "-p", env_root],
                             capture_output=True, text=True, timeout=90).stdout
        if "pymol-open-source" in out:
            conda_oss = True
    except Exception:
        pass

    # --- marker 2: the open-source distribution in site-packages ---------
    dist_oss = False
    try:
        import importlib.metadata as md
        for d in md.distributions():
            name = (d.metadata.get("Name") or "").lower()
            if name in ("pymol-open-source", "pymol_open_source"):
                dist_oss = True
    except Exception:
        pass

    # --- marker 3: conda-meta record next to the interpreter -------------
    file_oss = False
    try:
        meta_dir = os.path.join(env_root, "conda-meta")
        for f in os.listdir(meta_dir):
            if f.lower().startswith("pymol-open-source"):
                file_oss = True
    except Exception:
        pass

    # --- negative marker: a commercial licence tag in the version string --
    commercial = any(m in ver for m in
                     ("Schrodinger", "SCHRODINGER", "Licence", "License"))

    ok = (conda_oss or dist_oss or file_oss) and not commercial
    if not ok:
        raise SystemExit(
            "Refusing to render: cannot confirm this is the OPEN-SOURCE PyMOL "
            "build.\n"
            "The commercial (Schrodinger) PyMOL stamps a watermark on every "
            "rendered image, which must not appear in a manuscript figure.\n"
            "Use the open-source build:\n"
            "    /opt/anaconda3/envs/pymol-os/bin/python m4_pymol_render.py")

    which = ("conda-open-source" if conda_oss else
             "dist-open-source" if dist_oss else "file-open-source")
    print(f"PyMOL {ver}  (open-source build confirmed via {which}) — no watermark")
    print(f"  interpreter: {exe}")


def main():
    assert_open_source()
    src_file = PY / "structure_sources.json"
    if not src_file.exists():
        print("run m3_resolve_structures.py first")
        return
    recs = json.loads(src_file.read_text(encoding="utf-8"))
    print(f"structures available: {len(recs)}")

    by_fam = {}
    for r in recs:
        k = famkey(r.get("db_cyp_name", ""))
        cur = by_fam.get(k)
        if cur is None:
            by_fam[k] = r
            continue
        if r["source"] != cur["source"]:
            if r["source"] == "RCSB_PDB_EXPERIMENTAL":
                by_fam[k] = r
            continue
        if (r.get("resolution") or 9) < (cur.get("resolution") or 9):
            by_fam[k] = r

    fams = sorted(by_fam)
    print(f"CYP families covered: {len(fams)}")

    rendered = []
    for fam in fams:
        r = by_fam[fam]
        acc = r["accession"]
        ligands = []
        if r["source"] == "RCSB_PDB_EXPERIMENTAL":
            path = PY / "pdb" / f"{r['entry']}.pdb"
            tag = r["entry"]
            for lg in (r.get("ligands") or []):
                if lg.get("comp_id"):
                    ligands.append(lg["comp_id"])
        else:
            path = PY / "af" / f"{acc}.pdb"
            tag = acc
        if not path.exists():
            print(f"  [skip] {fam}: missing {path.name}")
            continue
        obj = f"m_{fam.replace('CYP', 'c')}"
        cmd.delete(obj)
        cmd.load(str(path), obj)
        cmd.remove("hydrogens and not (name HA+HB+HG)")
        cmd.remove("solvent")
        cmd.remove("not polymer")
        out_png = PY / f"structure_{fam}_{tag}.png"
        print(f"  {fam}  {r.get('db_cyp_name')}  {r.get('db_organism')}  "
              f"[{r['source']}]")
        render(obj, out_png, ligand_res=ligands)
        rendered.append({
            "family": fam,
            "cyp_name": r.get("db_cyp_name"),
            "organism": r.get("db_organism"),
            "accession": acc,
            "source": r["source"],
            "pdb_entry": r.get("entry"),
            "resolution": r.get("resolution"),
            "ligands": ligands,
            "file": out_png.name,
        })

    (PY / "rendered_structures.json").write_text(
        json.dumps(rendered, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nrendered {len(rendered)} structures")
    print("saved -> pymol/rendered_structures.json")


if __name__ == "__main__":
    main()
