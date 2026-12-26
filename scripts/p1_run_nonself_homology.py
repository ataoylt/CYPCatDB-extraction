#!/usr/bin/env python3
"""Non-self homology evidence for the Artificial Missing Sequence Benchmark.

Runs on the GPU host (192.168.18.156).  Two independent, leakage-free
evidence sources, both usable at deployment time:

  A. Pfam profile search
     hmmsearch of the CYP clan profile PF00067 against every sequence we
     hold.  The profile is built from a generic CYP alignment, NOT from the
     target, so this is exactly the evidence a recovery run can have when
     it knows only "this is a CYP, family unknown".

  B. Non-self target queries
     The V4 candidate table was produced by searching each target's genome
     with the target's OWN published reference sequence as the query.  Its
     identity_pct therefore measures the very information the deployment
     scenario lacks.  Here the same searches are redone with queries that
     are NOT the target:
        ORTHOLOG_PROXY      - a same-family reference from a different genus
        FAMILY_CONSENSUS_LOO - the family consensus built leave-one-out
     These are legitimate recovery inputs: they are derived from other
     members of the family, never from the target itself.

Backend priority: hmmsearch (already present, fast, GPU host) -> MMseqs2 ->
Diamond -> blastp.

Outputs (under work/model4_sequence_ranker/benchmark_hits/):
    nonself_hits.tsv                 target, query_type, hit, identity, evalue
    nonself_hits_candidates.tsv      same, against the V4 candidate library
    pfam_hits.tsv                    PF00067 domain hits per sequence
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WORK = Path(os.environ.get("PCYP_WORK", ROOT / "work/model4_sequence_ranker"))
QUERIES = Path(os.environ.get("PCYP_QUERIES",
                              WORK / "benchmark_queries/nonself_queries.tsv"))
FASTA_DIR = WORK / "benchmark_fasta"
HITS_DIR = WORK / "benchmark_hits"
PFAM_HMM = Path(os.environ.get("PCYP_PFAM_HMM",
                               Path.home() / "pcyp_genome_pf00067_v1/PF00067.hmm"))

# HMMSER/BLAST search is CPU work; this is a single-threaded-per-job tool, so
# the parallelism is managed here.
MMSEQS = Path(os.environ.get("PCYP_MMSEQS", "/tmp/mmseqs/bin/mmseqs"))


def load_queries(path: Path):
    header = None
    rows = []
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if header is None:
                header = parts
                continue
            rows.append(dict(zip(header, parts)))
    return rows


def write_fastas():
    import sqlite3
    FASTA_DIR.mkdir(parents=True, exist_ok=True)
    db = os.environ.get(
        "PCYP_DB",
        str(ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"))
    conn = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row

    ref_path = FASTA_DIR / "references.fasta"
    with ref_path.open("w") as handle:
        for r in conn.execute(
                "SELECT enzyme_id, frozen_cyp_name, organism, protein_sequence "
                "FROM formal_reference_sequence WHERE protein_sequence IS NOT NULL "
                "AND trim(protein_sequence)<>''"):
            handle.write(f">REF::{r['enzyme_id']}::{r['frozen_cyp_name']}|{r['organism']}\n")
            handle.write(r["protein_sequence"].strip() + "\n")

    cand_path = FASTA_DIR / "candidates.fasta"
    with cand_path.open("w") as handle:
        for r in conn.execute(
                "SELECT candidate_sequence_id, cyp_name, labeled_organism, protein_sequence "
                "FROM pcyp_v4_phase2_sequence_candidate WHERE protein_sequence IS NOT NULL "
                "AND trim(protein_sequence)<>''"):
            handle.write(f">CAND::{r['candidate_sequence_id']}::{r['cyp_name'] or ''}"
                         f"|{r['labeled_organism'] or ''}\n")
            handle.write(r["protein_sequence"].strip() + "\n")
    conn.close()
    return ref_path, cand_path


def write_query_fastas(rows):
    qdir = FASTA_DIR / "queries"
    qdir.mkdir(parents=True, exist_ok=True)
    path = qdir / "queries.fasta"
    with path.open("w") as handle:
        for i, row in enumerate(rows):
            handle.write(f">Q{i:05d}|{row['target_enzyme_id']}|{row['query_type']}\n")
            handle.write(row["query_sequence"].strip() + "\n")
    return path


# --------------------------------------------------------------------------
# Pfam profile search
# --------------------------------------------------------------------------
def run_pfam(fasta: Path, out_tsv: Path, threads: int) -> bool:
    if not PFAM_HMM.exists():
        print(f"[pfam] profile not found at {PFAM_HMM}; skipping")
        return False
    hmmsearch = shutil.which("hmmsearch")
    if hmmsearch is None:
        print("[pfam] hmmsearch not on PATH; skipping")
        return False
    domtbl = out_tsv.with_suffix(".domtbl")
    cmd = [hmmsearch, "--cut_ga", "--cpu", str(threads), "--domtblout", str(domtbl),
           str(PFAM_HMM), str(fasta)]
    print("[pfam]", " ".join(cmd))
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    rows = []
    with domtbl.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split()
            if len(p) < 20:
                continue
            # target, query, accession, tlen, qlen, evalue, bits, ...
            rows.append([p[0], p[2], p[4], p[5], p[6], p[7], p[8], p[9], p[12], p[15]])
    cols = ["target_id", "target_accession", "query_len", "evalue", "bitscore",
            "hmm_start", "hmm_end", "ali_start", "ali_end", "hmm_score"]
    with out_tsv.open("w") as handle:
        handle.write("\t".join(cols) + "\n")
        for r in rows:
            handle.write("\t".join(r) + "\n")
    domtbl.unlink(missing_ok=True)
    print(f"[pfam] {len(rows)} domain hits -> {out_tsv}")
    return True


# --------------------------------------------------------------------------
# Non-self target queries
# --------------------------------------------------------------------------
def pick_backend():
    if MMSEQS.exists() and os.access(MMSEQS, os.X_OK):
        return "mmseqs"
    for tool in ("diamond", "blastp"):
        if shutil.which(tool):
            return tool
    return None


def run_backend(backend: str, qfasta: Path, db: Path, out_tsv: Path, threads: int) -> None:
    if backend == "mmseqs":
        tmp = out_tsv.parent / (out_tsv.stem + "_tmp")
        if tmp.exists():
            shutil.rmtree(tmp)
        cmd = [str(MMSEQS), "easy-search", str(qfasta), str(db), str(out_tsv), str(tmp),
               "--format-output", "query,target,fident,evalue,bits,alnlen,qaln,taln",
               "-e", "1e-3", "--max-seqs", "200", "--threads", str(threads),
               "-s", "7.5", "--cov-mode", "0", "--min-seq-id", "0.3"]
        print("[mmseqs]", " ".join(cmd))
        subprocess.run(cmd, check=True)
        shutil.rmtree(tmp, ignore_errors=True)
    elif backend == "diamond":
        tmp = out_tsv.with_suffix(".diamond")
        cmd = ["diamond", "blastp", "--query", str(qfasta), "--db", str(db),
               "--out", str(tmp), "--outfmt", "6", "qseqid", "sseqid", "pident",
               "evalue", "bitscore", "length", "--threads", str(threads),
               "--max-target-seqs", "200", "--evalue", "1e-3", "--id", "30"]
        print("[diamond]", " ".join(cmd))
        subprocess.run(cmd, check=True)
        rows = []
        with tmp.open() as handle:
            for line in handle:
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                rows.append("\t".join([p[0], p[1], p[2], p[3], p[4], p[5], p[2], p[5]]))
        out_tsv.write_text("\n".join(rows) + ("\n" if rows else ""))
        tmp.unlink(missing_ok=True)
    else:
        tmp = out_tsv.with_suffix(".blast")
        cmd = ["blastp", "-query", str(qfasta), "-db", str(db), "-outfmt", "6",
               "qseqid", "sseqid", "pident", "evalue", "bitscore", "length",
               "-evalue", "1e-3", "-num_threads", str(threads), "-max_target_seqs", "200"]
        print("[blastp]", " ".join(cmd))
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        rows = []
        with tmp.open() as handle:
            for line in handle:
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                rows.append("\t".join([p[0], p[1], p[2], p[3], p[4], p[5], p[2], p[5]]))
        out_tsv.write_text("\n".join(rows) + ("\n" if rows else ""))
        tmp.unlink(missing_ok=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--skip-pfam", action="store_true")
    ap.add_argument("--skip-queries", action="store_true")
    args = ap.parse_args()

    HITS_DIR.mkdir(parents=True, exist_ok=True)

    rows = load_queries(QUERIES)
    print(f"[queries] {len(rows)} non-self queries")
    ref_path, cand_path = write_fastas()
    qfasta = write_query_fastas(rows)
    print(f"[fasta] {ref_path}\n[fasta] {cand_path}\n[fasta] {qfasta}")

    if not args.skip_pfam:
        run_pfam(ref_path, HITS_DIR / "pfam_hits_references.tsv", args.threads)
        run_pfam(cand_path, HITS_DIR / "pfam_hits_candidates.tsv", args.threads)

    if args.skip_queries:
        return

    backend = pick_backend()
    if backend is None:
        print("!! no sequence search backend available "
              "(tried mmseqs, diamond, blastp); Pfam hits are still written")
        sys.exit(4)
    print(f"[backend] {backend}")

    run_backend(backend, qfasta, ref_path, HITS_DIR / "nonself_hits.tsv", args.threads)
    run_backend(backend, qfasta, cand_path,
                HITS_DIR / "nonself_hits_candidates.tsv", args.threads)

    n = sum(1 for _ in (HITS_DIR / "nonself_hits.tsv").open())
    print(f"[done] {n} reference hits")
    n2 = sum(1 for _ in (HITS_DIR / "nonself_hits_candidates.tsv").open())
    print(f"[done] {n2} candidate hits")


if __name__ == "__main__":
    main()
