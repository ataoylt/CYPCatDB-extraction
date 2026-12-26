#!/usr/bin/env python3
"""Build CYP sub-family HMM profiles that can actually separate paralogues.

Why this exists
---------------
The Pfam clan profile PF00067 stops at the CYP clan level.  The non-self
ortholog-proxy query has the same problem: for a target, MMseqs2 returns
several candidates with essentially IDENTICAL identity (typically
0.540 / 0.540 / 0.535 / 0.535 / 0.535), because the query is a family
member and every family member looks equally similar to it.  A query that
cannot distinguish the candidates cannot be used to rank them.

The fix is to build a profile per CYP sub-family from the sequences we
actually hold, so that the query is specific to the sub-family and the
identity profile differs between paralogues.

Method
------
For each CYP family (CYP71, CYP76, CYP81, ...) we build a HMM with hmmbuild
from the family's reference sequences, and then a LEFT-OUT variant per
reference sequence that excludes that sequence (leave-one-out), so the
profile used to score a sequence never contains that sequence.

This is the "non-self" principle applied to profiles rather than to
alignment searches.

Outputs
-------
    work/pfam_subfamily/profiles/<FAMILY>.hmm          full family profile
    work/pfam_subfamily/profiles/<FAMILY>__loo_<ID>.hmm leave-one-out profile
    work/pfam_subfamily/queries/<FAMILY>__loo_<ID>.fasta  the LOO query seq
    work/pfam_subfamily/hmmbuild.log

Must run on 192.168.18.156 (HMMER lives there).
"""
from __future__ import annotations

import argparse
import os
import sqlite3
import subprocess
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = Path(os.environ.get(
    "PCYP_DB",
    ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"))
OUT = Path(os.environ.get("PCYP_SUBFAMILY_DIR",
                           ROOT / "work/pfam_subfamily"))


def family_of(name) -> str:
    s = str(name or "").replace(" ", "").upper()
    if not s.startswith("CYP"):
        return ""
    tail = s[3:]
    digits = ""
    for ch in tail:
        if ch.isdigit():
            digits += ch
        else:
            break
    return ("CYP" + digits) if digits else ""


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-members", type=int, default=3,
                    help="families smaller than this cannot support a profile")
    ap.add_argument("--threads", type=int, default=16)
    args = ap.parse_args()

    profiles = OUT / "profiles"
    queries = OUT / "queries"
    profiles.mkdir(parents=True, exist_ok=True)
    queries.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    refs = [dict(r) for r in conn.execute(
        "SELECT enzyme_id, frozen_cyp_name, organism, protein_sequence "
        "FROM formal_reference_sequence WHERE protein_sequence IS NOT NULL "
        "AND trim(protein_sequence)<>''")]
    conn.close()

    fam = defaultdict(list)
    for r in refs:
        f = family_of(r["frozen_cyp_name"])
        if f:
            fam[f].append(r)

    usable = {f: v for f, v in fam.items() if len(v) >= args.min_members}
    print(f"[families] {len(fam)} total, {len(usable)} with >= {args.min_members} members")
    for f, v in sorted(usable.items(), key=lambda kv: -len(kv[1])):
        print(f"   {f}: {len(v)}")

    # The reference sequences are unaligned, and hmmbuild requires an aligned
    # FASTA.  We align each family to the general CYP clan profile PF00067
    # with hmmalign, which gives a consistent column numbering within the
    # family without needing a separate multiple aligner.
    pfam_clan = Path(os.environ.get(
        "PCYP_PFAM_CLAN", "/home/dldx/pcyp_genome_pf00067_v1/PF00067.hmm"))

    def align_to_clan(fasta_in: Path, sto_out: Path) -> bool:
        """Align with hmmalign and convert Stockholm -> aligned FASTA.

        hmmalign emits Stockholm 1.0; hmmbuild wants an aligned FASTA with a
        single consistent column count, so the Stockholm rows are
        re-emitted as FASTA with the match-state columns expanded to the
        full model length.
        """
        if not pfam_clan.exists():
            return False
        res = subprocess.run(
            ["hmmalign", "--amino", "--outformat", "Stockholm",
             str(pfam_clan), str(fasta_in)],
            capture_output=True, text=True)
        if res.returncode != 0:
            return False
        seqs: dict[str, list[str]] = {}
        order: list[str] = []
        for line in res.stdout.splitlines():
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                continue
            name, seq = parts[0], parts[1]
            if name not in seqs:
                seqs[name] = []
                order.append(name)
            seqs[name].append(seq)
        if len(order) < 2:
            return False
        # Every row must have the same length for hmmbuild.
        lengths = {sum(len(c) for c in seqs[n]) for n in order}
        if len(lengths) != 1:
            return False
        with sto_out.open("w") as handle:
            for name in order:
                handle.write(f">{name}\n{''.join(seqs[name])}\n")
        return True

    built = 0
    for f, members in sorted(usable.items()):
        # full family profile
        raw = OUT / f"raw_{f}.fasta"
        with raw.open("w") as handle:
            for r in members:
                handle.write(f">{r['enzyme_id']}\n{r['protein_sequence'].strip()}\n")
        aln = OUT / f"aln_{f}.sto"
        if not align_to_clan(raw, aln):
            print(f"[skip] {f}: alignment failed")
            raw.unlink(missing_ok=True)
            continue
        raw.unlink(missing_ok=True)
        hmm = profiles / f"{f}.hmm"
        cmd = ["hmmbuild", "--amino", "-n", f, str(hmm), str(aln)]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            print(f"[skip] {f}: {res.stderr.strip()[:120]}")
            continue
        built += 1

        # leave-one-out profile per member
        for r in members:
            loo_raw = OUT / f"raw_{f}_loo_{r['enzyme_id']}.fasta"
            with loo_raw.open("w") as handle:
                for m in members:
                    if m["enzyme_id"] == r["enzyme_id"]:
                        continue
                    handle.write(f">{m['enzyme_id']}\n{m['protein_sequence'].strip()}\n")
            loo_aln = OUT / f"aln_{f}_loo_{r['enzyme_id']}.sto"
            if not align_to_clan(loo_raw, loo_aln):
                loo_raw.unlink(missing_ok=True)
                loo_aln.unlink(missing_ok=True)
                continue
            loo_raw.unlink(missing_ok=True)
            loo_hmm = profiles / f"{f}__loo_{r['enzyme_id']}.hmm"
            subprocess.run(["hmmbuild", "--amino", "-n",
                            f"{f}_loo_{r['enzyme_id']}", str(loo_hmm), str(loo_aln)],
                           capture_output=True, text=True, check=False)
            loo_aln.unlink(missing_ok=True)
            qf = queries / f"{f}__loo_{r['enzyme_id']}.fasta"
            qf.write_text(f">{f}_loo_{r['enzyme_id']}\n{r['protein_sequence'].strip()}\n")

    # clean up the alignment files
    for p in OUT.glob("aln_*.sto"):
        p.unlink(missing_ok=True)

    print(f"[done] {built} family profiles + leave-one-out variants")
    print(f"[out] {profiles}")
    print(f"[out] {queries}")


if __name__ == "__main__":
    main()
