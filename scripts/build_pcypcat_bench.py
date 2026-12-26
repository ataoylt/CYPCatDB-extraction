#!/usr/bin/env python3
"""Build PCYPCat-Bench v1.0 tables from SUB-v0.1 freeze.

This script exports the supervised subset, a sequence manifest, and three
independent splits. It does not train models.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from chem_validation_router import _NOT_P450_STEP, route_family

try:
    from rdkit import Chem
    from rdkit.Chem.Scaffolds import MurckoScaffold
except ImportError as exc:  # pragma: no cover
    raise SystemExit("RDKit is required. Use plant_cyp450_crew/venv.") from exc

MIN_AA = 50
CYP_LEN_LO = 280
CYP_LEN_HI = 750
GOLD_TEST_FRACTION = 0.20
SEED = 42

BAN_SOURCE = {"inferred"}
BAN_METHOD = {"uniprot_family_inference"}
BAN_CONF = {"SEQ_T3", "SEQ_NONE", ""}

LIT_SOURCE = {
    "literature_accession_fetch",
    "literature_accession",
    "tier1_ncbi_accession",
    "tier1_uniprot_accession",
}
LIT_METHOD = {
    "literature_accession",
    "literature_accession_fetch",
    "pdf_accession_ncbi",
    "pdf_accession_uniprot",
}

SWISS_RE = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$", re.I)
CYP_FAM_RE = re.compile(r"CYP(\d+)", re.I)


def _aa(row: dict[str, str]) -> str:
    ps = re.sub(r"[^A-Za-z]", "", row.get("protein_sequence") or "")
    if ps:
        return ps.upper()
    fa = row.get("enzyme_fasta") or ""
    if fa.startswith(">"):
        ps = re.sub(r"[^A-Za-z]", "", "".join(fa.split("\n")[1:]))
    else:
        ps = re.sub(r"[^A-Za-z]", "", fa)
    return ps.upper()


def _swiss(acc: str) -> bool:
    return bool(SWISS_RE.fullmatch((acc or "").split(".")[0].strip()))


def _source_rank(row: dict[str, str]) -> tuple[int, str]:
    src = (row.get("sequence_source") or "").strip()
    method = (row.get("sequence_retrieval_method") or "").strip()
    acc = (row.get("sequence_accession") or row.get("uniprot_accession") or "").strip()
    if src in LIT_SOURCE or method in LIT_METHOD:
        return 0, "literature_accession"
    if _swiss(acc) or _swiss(row.get("uniprot_accession") or ""):
        return 1, "uniprot_reviewed_like"
    if src in {"uniprot", "known_cyp_uniprot", "fasta:plant_cyp_uniprot.fasta"} or method in {
        "uniprot_api",
        "known_cyp_uniprot",
        "local_fasta_match",
        "pdf_accession_uniprot",
    }:
        return 2, "uniprot_unreviewed_or_local"
    if src in {"ncbi_genbank"} or method in {"ncbi_genbank", "pdf_accession_ncbi"}:
        return 3, "ncbi_genbank"
    if src in {"tier2_ncbi_reverse"} or method in {"ncbi_reverse_name_organism"}:
        return 4, "ncbi_reverse"
    if src in {"uniprot_gene_only"} or method in {"uniprot_gene_only"}:
        return 5, "uniprot_gene_only"
    return 6, src or method or "other"


def _allowed_seq_row(row: dict[str, str], seq: str) -> bool:
    if len(seq) < MIN_AA:
        return False
    src = (row.get("sequence_source") or "").strip()
    method = (row.get("sequence_retrieval_method") or "").strip()
    conf = (row.get("sequence_confidence") or "").strip()
    if src in BAN_SOURCE or method in BAN_METHOD or conf in BAN_CONF:
        return False
    return True


def _enz_key(name: str, species: str) -> tuple[str, str]:
    return (name or "").strip().upper(), (species or "").strip().lower()


def reaction_family(reaction_type: str) -> str:
    s = (reaction_type or "").strip().lower().replace("_", " ")
    if any(k in s for k in _NOT_P450_STEP):
        return "incompatible"
    name = route_family(reaction_type).name
    return "other" if name == "pending" else name


def oxygenation_label(family: str) -> str:
    return "oxygenation" if family == "oxygenation" else "non_oxygenation"


def cyp_family(enzyme: str) -> str:
    m = CYP_FAM_RE.search(enzyme or "")
    if m:
        return f"CYP{m.group(1)}"
    return f"ALIAS:{(enzyme or '').strip() or 'unknown'}"


def murcko(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return f"INVALID:{smiles}"
    try:
        sc = MurckoScaffold.GetScaffoldForMol(mol)
        if sc is None or sc.GetNumAtoms() == 0:
            return f"NOSCAFFOLD:{Chem.MolToSmiles(mol)}"
        return Chem.MolToSmiles(sc)
    except Exception:
        return f"NOSCAFFOLD:{smiles}"


def canonical_smiles(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return ""
    return Chem.MolToSmiles(mol)


@dataclass
class SeqPick:
    enzyme_name: str
    species: str
    sequence: str
    accession: str
    sequence_source: str
    retrieval_method: str
    confidence: str
    selection_reason: str
    n_candidates: int
    n_distinct_sequences: int


def pick_sequence(cands: list[dict[str, str]]) -> SeqPick | None:
    scored = []
    for row in cands:
        seq = _aa(row)
        if not _allowed_seq_row(row, seq):
            continue
        rank, reason = _source_rank(row)
        n = len(seq)
        in_range = 0 if CYP_LEN_LO <= n <= CYP_LEN_HI else 1
        acc = (
            (row.get("sequence_accession") or "").strip()
            or (row.get("uniprot_accession") or "").strip()
            or (row.get("genbank_id") or "").strip()
        )
        scored.append(
            (
                rank,
                in_range,
                -n,
                acc,
                seq,
                reason,
                row,
            )
        )
    if not scored:
        return None
    scored.sort(key=lambda t: t[:5])
    rank, in_range, neg_n, acc, seq, reason, row = scored[0]
    distinct = {item[4] for item in scored}
    enzyme = (row.get("酶") or "").strip()
    species = (row.get("source_organism") or "").strip()
    note = reason
    if len(distinct) > 1:
        note += f";chose_1_of_{len(distinct)}_distinct_sequences"
    if in_range:
        note += ";length_outside_280_750"
    return SeqPick(
        enzyme_name=enzyme,
        species=species,
        sequence=seq,
        accession=acc,
        sequence_source=(row.get("sequence_source") or "").strip(),
        retrieval_method=(row.get("sequence_retrieval_method") or "").strip(),
        confidence=(row.get("sequence_confidence") or "").strip(),
        selection_reason=note,
        n_candidates=len(scored),
        n_distinct_sequences=len(distinct),
    )


class UnionFind:
    def __init__(self) -> None:
        self.p: dict[str, str] = {}

    def add(self, x: str) -> None:
        self.p.setdefault(x, x)

    def find(self, x: str) -> str:
        self.add(x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a: str, b: str) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


def grouped_split(
    rows: list[dict[str, str]],
    group_key: str,
    seed: int,
    gold_frac: float,
    prefer_small: bool = False,
    max_group_frac: float | None = None,
) -> dict[str, str]:
    """Assign train/test/exclude per event. Test is Gold-only; group leakage banned."""

    def sort_key(g: str) -> tuple[int, str]:
        h = hashlib.sha256(f"{seed}:{g}".encode()).hexdigest()
        return (int(h[:8], 16), g)

    groups = sorted({r[group_key] for r in rows}, key=sort_key)
    gold_n = sum(r["evidence_tier"] == "Gold" for r in rows)
    target = max(1, int(round(gold_n * gold_frac)))
    gold_per_g = Counter(r[group_key] for r in rows if r["evidence_tier"] == "Gold")
    nox_per_g = Counter(
        r[group_key]
        for r in rows
        if r["evidence_tier"] == "Gold" and r["oxygenation_label"] == "non_oxygenation"
    )
    gold_nox_n = sum(
        r["evidence_tier"] == "Gold" and r["oxygenation_label"] == "non_oxygenation" for r in rows
    )
    max_nox_test = max(1, int(round(gold_nox_n * 0.40)))
    max_group = int(gold_n * max_group_frac) if max_group_frac else gold_n

    test_groups: set[str] = set()
    gold_test = 0
    nox_test = 0
    if prefer_small:
        ordered = sorted(
            groups,
            key=lambda g: (0 if nox_per_g[g] else 1, gold_per_g[g], sort_key(g)),
        )
    else:
        ordered = sorted(
            groups,
            key=lambda g: (-nox_per_g[g], -gold_per_g[g], sort_key(g)),
        )
    for g in ordered:
        if gold_per_g[g] == 0:
            continue
        if gold_per_g[g] > max_group:
            continue
        if nox_per_g[g] and nox_test >= max_nox_test:
            continue
        if gold_test >= target and nox_test >= 1:
            continue
        if gold_test + gold_per_g[g] > max(target * 1.35, target + 8) and gold_test >= target * 0.8 and nox_test >= 1:
            continue
        test_groups.add(g)
        gold_test += gold_per_g[g]
        nox_test += nox_per_g[g]

    assign: dict[str, str] = {}
    for r in rows:
        g = r[group_key]
        if g in test_groups:
            assign[r["event_id"]] = "test" if r["evidence_tier"] == "Gold" else "exclude"
        else:
            assign[r["event_id"]] = "train"
    return assign


def _counts(rows: list[dict], pred) -> dict:
    sub = [r for r in rows if pred(r)]
    return {
        "n": len(sub),
        "gold": sum(r["evidence_tier"] == "Gold" for r in sub),
        "silver": sum(r["evidence_tier"] == "Silver" for r in sub),
        "oxygenation": sum(r["oxygenation_label"] == "oxygenation" for r in sub),
        "non_oxygenation": sum(r["oxygenation_label"] == "non_oxygenation" for r in sub),
        "n_cyp_family": len({r["cyp_family"] for r in sub}),
        "n_scaffold": len({r["scaffold"] for r in sub}),
        "n_enzyme": len({r["enzyme_name"] for r in sub}),
        "n_pmid": len({p for r in sub for p in r["pmids"].split("|") if p}),
        "reaction_family": dict(Counter(r["reaction_class"] for r in sub)),
        "cyp_family_top": dict(Counter(r["cyp_family"] for r in sub).most_common(12)),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--out",
        type=Path,
        default=REPO / "output/pcypcat_bench_v1.0",
    )
    args = ap.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)

    events_path = REPO / "output/submission_freeze_v0.1/events_submission.tsv"
    claims_path = REPO / "output/submission_freeze_v0.1/claims_submission.tsv"
    pdf_path = REPO / "output/reactions_from_downloaded_pdfs.csv"

    events = list(csv.DictReader(events_path.open(encoding="utf-8"), delimiter="\t"))
    claims = list(csv.DictReader(claims_path.open(encoding="utf-8"), delimiter="\t"))
    pdf = list(csv.DictReader(pdf_path.open(encoding="utf-8-sig")))

    pmids_by_event: dict[str, list[str]] = defaultdict(list)
    for c in claims:
        eid = (c.get("event_id") or "").strip()
        pmid = (c.get("pmid") or "").strip()
        if eid and pmid and pmid.lower() not in {"na", "none", "null"} and pmid not in pmids_by_event[eid]:
            pmids_by_event[eid].append(pmid)

    cand_by_key: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for r in pdf:
        seq = _aa(r)
        if not _allowed_seq_row(r, seq):
            continue
        cand_by_key[_enz_key(r.get("酶") or "", r.get("source_organism") or "")].append(r)

    picks: dict[tuple[str, str], SeqPick] = {}
    for key, cands in cand_by_key.items():
        pick = pick_sequence(cands)
        if pick:
            picks[key] = pick

    n_release = len(events)
    n_structure = sum(bool((e.get("substrate_smiles") or "").strip()) for e in events)
    n_seq_aligned_any = 0
    n_seq_aligned_allowed = 0
    # any-seq including inferred, for README delta
    any_key = set()
    for r in pdf:
        seq = _aa(r)
        if len(seq) >= MIN_AA:
            any_key.add(_enz_key(r.get("酶") or "", r.get("source_organism") or ""))
    for e in events:
        if not (e.get("substrate_smiles") or "").strip():
            continue
        k = _enz_key(e["enzyme"], e.get("source_organism") or "")
        if k in any_key:
            n_seq_aligned_any += 1
        if k in picks:
            n_seq_aligned_allowed += 1

    bench_rows: list[dict[str, str]] = []
    skipped_invalid_smi = 0
    for e in events:
        if e["release_tier"] not in {"Gold", "Silver"}:
            continue
        smi = (e.get("substrate_smiles") or "").strip()
        if not smi:
            continue
        can = canonical_smiles(smi)
        if not can:
            skipped_invalid_smi += 1
            continue
        k = _enz_key(e["enzyme"], e.get("source_organism") or "")
        pick = picks.get(k)
        if not pick:
            continue
        fam = reaction_family(e.get("reaction_type") or "")
        pmids = pmids_by_event.get(e["event_id"], [])
        seq_id = "seq_" + hashlib.sha256(pick.sequence.encode()).hexdigest()[:12]
        bench_rows.append(
            {
                "event_id": e["event_id"],
                "pmid": pmids[0] if pmids else "",
                "pmids": "|".join(pmids),
                "enzyme_name": e["enzyme"],
                "species": (e.get("source_organism") or "").strip(),
                "protein_accession": pick.accession,
                "protein_sequence": pick.sequence,
                "sequence_id": seq_id,
                "sequence_source": pick.sequence_source,
                "sequence_selection_reason": pick.selection_reason,
                "substrate_smiles": can,
                "product_smiles": (e.get("product_smiles") or "").strip(),
                "reaction_class": fam,
                "oxygenation_label": oxygenation_label(fam),
                "label_source": "inherited_from_event_reaction_type",
                "evidence_tier": e["release_tier"],
                "sample_weight": "1.0",
                "cyp_family": cyp_family(e["enzyme"]),
                "scaffold": murcko(can),
                "assay_system": (e.get("assay_system") or "").strip(),
            }
        )

    # paper components
    uf = UnionFind()
    for r in bench_rows:
        uf.add(r["event_id"])
        pmids = [p for p in r["pmids"].split("|") if p]
        if not pmids:
            continue
        anchor = f"PMID:{pmids[0]}"
        uf.add(anchor)
        uf.union(r["event_id"], anchor)
        for p in pmids[1:]:
            node = f"PMID:{p}"
            uf.add(node)
            uf.union(r["event_id"], node)
    for r in bench_rows:
        r["paper_group"] = uf.find(r["event_id"])

    split_scaffold = grouped_split(
        bench_rows,
        "scaffold",
        SEED,
        GOLD_TEST_FRACTION,
        prefer_small=True,
        max_group_frac=0.12,
    )
    split_family = grouped_split(
        bench_rows,
        "cyp_family",
        SEED + 1,
        GOLD_TEST_FRACTION,
        prefer_small=False,
    )
    split_paper = grouped_split(
        bench_rows,
        "paper_group",
        SEED + 2,
        GOLD_TEST_FRACTION,
        prefer_small=True,
    )
    for r in bench_rows:
        r["split_scaffold"] = split_scaffold[r["event_id"]]
        r["split_enzyme_family"] = split_family[r["event_id"]]
        r["split_paper"] = split_paper[r["event_id"]]

    gold_n = sum(r["evidence_tier"] == "Gold" for r in bench_rows)
    silver_n = sum(r["evidence_tier"] == "Silver" for r in bench_rows)

    csv_fields = [
        "event_id",
        "pmid",
        "pmids",
        "enzyme_name",
        "species",
        "protein_accession",
        "protein_sequence",
        "sequence_id",
        "sequence_source",
        "sequence_selection_reason",
        "substrate_smiles",
        "product_smiles",
        "reaction_class",
        "oxygenation_label",
        "label_source",
        "evidence_tier",
        "sample_weight",
        "cyp_family",
        "scaffold",
        "split_scaffold",
        "split_enzyme_family",
        "split_paper",
        "assay_system",
    ]
    bench_path = out / "PCYPCat-Bench_v1.0.csv"
    with bench_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=csv_fields, extrasaction="ignore")
        w.writeheader()
        for r in sorted(bench_rows, key=lambda x: x["event_id"]):
            w.writerow(r)

    man_fields = [
        "enzyme_name",
        "species",
        "sequence_id",
        "accession",
        "sequence_source",
        "retrieval_method",
        "confidence",
        "sequence_length",
        "selection_reason",
        "n_candidates",
        "n_distinct_sequences",
        "protein_sequence",
    ]
    used_keys = {_enz_key(r["enzyme_name"], r["species"]) for r in bench_rows}
    man_path = out / "enzyme_sequence_manifest.tsv"
    with man_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=man_fields, delimiter="\t")
        w.writeheader()
        for key in sorted(used_keys):
            pick = picks[key]
            sid = "seq_" + hashlib.sha256(pick.sequence.encode()).hexdigest()[:12]
            w.writerow(
                {
                    "enzyme_name": pick.enzyme_name or key[0],
                    "species": pick.species or key[1],
                    "sequence_id": sid,
                    "accession": pick.accession,
                    "sequence_source": pick.sequence_source,
                    "retrieval_method": pick.retrieval_method,
                    "confidence": pick.confidence,
                    "sequence_length": len(pick.sequence),
                    "selection_reason": pick.selection_reason,
                    "n_candidates": pick.n_candidates,
                    "n_distinct_sequences": pick.n_distinct_sequences,
                    "protein_sequence": pick.sequence,
                }
            )

    cand_path = out / "enzyme_sequence_candidates.tsv"
    cand_fields = [
        "enzyme_name",
        "species",
        "accession",
        "sequence_source",
        "retrieval_method",
        "confidence",
        "sequence_length",
        "source_rank_reason",
        "selected",
    ]
    with cand_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cand_fields, delimiter="\t")
        w.writeheader()
        for key in sorted(used_keys):
            pick = picks[key]
            for row in cand_by_key[key]:
                seq = _aa(row)
                if not _allowed_seq_row(row, seq):
                    continue
                _, reason = _source_rank(row)
                acc = (
                    (row.get("sequence_accession") or "").strip()
                    or (row.get("uniprot_accession") or "").strip()
                    or (row.get("genbank_id") or "").strip()
                )
                w.writerow(
                    {
                        "enzyme_name": (row.get("酶") or "").strip() or key[0],
                        "species": (row.get("source_organism") or "").strip() or key[1],
                        "accession": acc,
                        "sequence_source": (row.get("sequence_source") or "").strip(),
                        "retrieval_method": (row.get("sequence_retrieval_method") or "").strip(),
                        "confidence": (row.get("sequence_confidence") or "").strip(),
                        "sequence_length": len(seq),
                        "source_rank_reason": reason,
                        "selected": "Y" if seq == pick.sequence else "N",
                    }
                )

    def leak_check(split_col: str, group_col: str) -> dict:
        train_g = {r[group_col] for r in bench_rows if r[split_col] == "train"}
        test_g = {r[group_col] for r in bench_rows if r[split_col] == "test"}
        silver_test = sum(r[split_col] == "test" and r["evidence_tier"] == "Silver" for r in bench_rows)
        return {
            "group_overlap": sorted(train_g & test_g),
            "n_silver_in_test": silver_test,
            "n_test_non_gold": sum(r[split_col] == "test" and r["evidence_tier"] != "Gold" for r in bench_rows),
        }

    split_stats = {}
    for name, col, gcol in [
        ("scaffold", "split_scaffold", "scaffold"),
        ("enzyme_family", "split_enzyme_family", "cyp_family"),
        ("paper", "split_paper", "paper_group"),
    ]:
        split_stats[name] = {
            "train": _counts(bench_rows, lambda r, c=col: r[c] == "train"),
            "test": _counts(bench_rows, lambda r, c=col: r[c] == "test"),
            "exclude": _counts(bench_rows, lambda r, c=col: r[c] == "exclude"),
            "leak_check": leak_check(col, gcol),
        }

    layers = {
        "definition": (
            "PCYPCat-Bench: a curated benchmark for learning representations "
            "of experimentally reported plant CYP catalytic events"
        ),
        "definition_zh": "用于学习已报道植物 CYP 催化事件表示的标准化基准集。",
        "primary_task": "oxygenation_recognition",
        "labels": ["oxygenation", "non_oxygenation"],
        "metrics": ["MCC", "Macro-F1", "balanced_accuracy", "minority_F1"],
        "silver_weight_grid": [0.0, 0.25, 0.5, 1.0],
        "sample_weight_column": "nominal 1.0; apply W1–W4 at training time; do not freeze a single Silver weight",
        "sequence_policy": {
            "min_aa": MIN_AA,
            "prefer_length": [CYP_LEN_LO, CYP_LEN_HI],
            "priority": [
                "literature_accession",
                "uniprot_reviewed_like",
                "uniprot_unreviewed_or_local",
                "ncbi_genbank",
                "ncbi_reverse",
                "uniprot_gene_only",
            ],
            "forbidden": ["family_inferred", "SEQ_T3"],
        },
        "layers": {
            "PCYPCatDB_release": n_release,
            "structure_available": n_structure,
            "sequence_aligned_including_inferred": n_seq_aligned_any,
            "sequence_aligned_allowed": n_seq_aligned_allowed,
            "supervised_benchmark": len(bench_rows),
            "supervised_gold": gold_n,
            "supervised_silver": silver_n,
            "skipped_invalid_substrate_smiles": skipped_invalid_smi,
        },
        "note_on_1318": (
            "Gold+Silver sequence-aligned including family-inferred sequences was 1318 "
            "(Gold 784). v1.0 drops SEQ_T3/inferred family fills."
        ),
        "split_seed": SEED,
        "gold_test_fraction_target": GOLD_TEST_FRACTION,
        "models_not_trained": True,
    }
    (out / "layer_counts.json").write_text(json.dumps(layers, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (out / "split_stats.json").write_text(json.dumps(split_stats, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # flat stats table
    stat_path = out / "split_stats.tsv"
    with stat_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "split",
                "subset",
                "n",
                "gold",
                "silver",
                "oxygenation",
                "non_oxygenation",
                "n_cyp_family",
                "n_scaffold",
                "n_enzyme",
                "n_pmid",
            ],
            delimiter="\t",
        )
        w.writeheader()
        for split_name, block in split_stats.items():
            for subset in ("train", "test", "exclude"):
                c = block[subset]
                w.writerow(
                    {
                        "split": split_name,
                        "subset": subset,
                        "n": c["n"],
                        "gold": c["gold"],
                        "silver": c["silver"],
                        "oxygenation": c["oxygenation"],
                        "non_oxygenation": c["non_oxygenation"],
                        "n_cyp_family": c["n_cyp_family"],
                        "n_scaffold": c["n_scaffold"],
                        "n_enzyme": c["n_enzyme"],
                        "n_pmid": c["n_pmid"],
                    }
                )

    readme = f"""# PCYPCat-Bench v1.0

**PCYPCat-Bench: a curated benchmark for learning representations of experimentally reported plant CYP catalytic events**

中文：用于学习已报道植物 CYP 催化事件表示的标准化基准集。

对象不是未知反应预测，而是

`(enzyme sequence, substrate structure) → oxygenation / non-oxygenation`

是否捕获已报道催化事件中的可学习模式。

数据库主体仍是 PCYPCatDB。本目录只提供计算评价用的监督子集。本版本**不包含训练好的模型**。

## 数据层级

| 层级 | 数量 | 用途 |
| --- | ---: | --- |
| PCYPCatDB release | {n_release} | 数据库 |
| Structure-available | {n_structure} | 可构图的底物 |
| Sequence-aligned（含家族推断） | {n_seq_aligned_any} | 对照口径，不作为 v1.0 监督集 |
| Sequence-aligned（禁止家族补序列） | {n_seq_aligned_allowed} | 联合表示输入 |
| Supervised benchmark | {len(bench_rows)} | 训练池（Gold+Silver） |
| Gold evaluation | {gold_n} | 最终评价 |
| Silver in training pool | {silver_n} | 仅训练，可做权重敏感性 |

先前口头口径 Gold+Silver=1318 / Gold=784 包含 `SEQ_T3` / `inferred` 家族补序列。v1.0 按审稿口径剔除后，监督集为 **{len(bench_rows)}**（Gold **{gold_n}** + Silver **{silver_n}**）。

Rare transformation classes remain in PCYPCatDB but are not independent supervised classes.

## 任务

Primary task: **oxygenation preference recognition**（不是 reaction / product prediction，也不是 CYP family classification）。

标签来源：`label_source=inherited_from_event_reaction_type`。`oxygenation_label` 由 Event.`reaction_type` 经 `chem_validation_router` 映射得到，不是人工另标，也不是 inactive 筛选。

### Negative label definition

`non-oxygenation` **不是** inactive enzyme/substrate，也不是负底物。

它表示：该行仍是已报道 CatalyticEvent，但其转化类别不属于 oxygenation（如 cyclization、chain_trim、other 等）。PCYPCat-Bench v1.0 没有 inactive 对。

评价只在 Gold 且 `split_* == test` 的行上计算：

- MCC
- Macro-F1
- balanced accuracy
- minority F1（non-oxygenation）

不要把 Accuracy 作为主指标。不要声称二分类已平衡。

## Silver 权重

`sample_weight` 列名义值为 1.0。训练时再扫：

| 方案 | Silver weight |
| --- | ---: |
| W1 | 0 |
| W2 | 0.25 |
| W3 | 0.5 |
| W4 | 1 |

看 Gold test 的 MCC 与 balanced accuracy，判断 Silver 是增加覆盖还是增加噪声。

## 序列规则

见 `enzyme_sequence_manifest.tsv`。优先级：

1. 文献 accession
2. UniProt reviewed-like（Swiss-Prot 型 accession）
3. UniProt unreviewed / 本地 curated FASTA
4. NCBI GenBank
5. NCBI 名称+物种反向检索（SEQ_T2）
6. UniProt gene-only

禁止：家族代表序列、`sequence_source=inferred`、`SEQ_T3`。

同一酶名+物种多条序列时只保留一条，理由写在 `selection_reason`。候选见 `enzyme_sequence_candidates.tsv`。

## Splits

三套划分是三个独立实验，禁止交叉使用（例如用 scaffold 的 train 去测 paper 的 test）。

| 列 | 含义 |
| --- | --- |
| `split_scaffold` | 底物 Bemis–Murcko 骨架 |
| `split_enzyme_family` | CYP 数字家族（别名为 `ALIAS:酶名`） |
| `split_paper` | 文献连通分量（多 PMID Event 并入同一分量） |

取值：

- `train`：可训练（Gold 或 Silver）
- `test`：**仅 Gold**
- `exclude`：该组已进入 test，对应 Silver 既不能训也不能评，防止泄漏

目标：每种划分约 20% 的 Gold 进入 test，并尽量保证 test 含少数类。骨架划分会把过大的通用 Murcko 核（例如苯环）留在 train，避免 test 被单一粗骨架占满。

统计见 `split_stats.tsv`。

## 建议模型顺序

1. Morgan + RF（底物）— 先跑
2. ESM-2 + MLP（序列）
3. GNN substrate-only
4. ESM + GNN fusion

比较的是信息来源，不是排行榜。CYP family 只用于 `split_enzyme_family`，不作预测目标，也不作主模型输入特征。

训练时 evidence weight（W1–W4）与 class weight 正交：前者处理 Gold/Silver，后者处理加氧偏斜。

## 文件

- `PCYPCat-Bench_v1.0.csv`
- `enzyme_sequence_manifest.tsv`
- `enzyme_sequence_candidates.tsv`
- `layer_counts.json`
- `split_stats.tsv` / `split_stats.json`
"""
    (out / "README.md").write_text(readme, encoding="utf-8")
    print(json.dumps(layers["layers"], indent=2))
    print("wrote", out)


if __name__ == "__main__":
    main()
