#!/usr/bin/env python3
"""Freeze split-specific P450Rdb plant external-pretrain manifests.

Does not train. Does not rewrite PCYPCat-Bench splits or Fig. 6 numbers.

Family keys reuse build_pcypcat_bench.cyp_family (ALIAS:C4H stays ALIAS:C4H).
Scaffold keys reuse MurckoScaffold.GetScaffoldForMol as in that script.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from collections import Counter
from datetime import date
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import inchi
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

REPO = Path(__file__).resolve().parents[1]
BENCH_CSV = REPO / "output/pcypcat_bench_v1.0/PCYPCat-Bench_v1.0.csv"
P450RDB = Path("/Users/yangliantao/Desktop/p450rdb")
OUT = REPO / "output/pcypcat_bench_v1.0/external_p450rdb_pretrain"

CYP_FAM_RE = re.compile(r"CYP(\d+)", re.I)
OXY_TYPES = {"Oxidation", "Demethylation"}
LABEL_SOURCE = "P450Rdb_v2"
BLANK = {"", "/", "NA", "na", "None", "null", "-"}


def blank(v: str | None) -> bool:
    return str(v or "").strip() in BLANK


def norm_pmid(x: str | None) -> str:
    s = re.sub(r"[^0-9]", "", str(x or "").strip())
    return s.lstrip("0") if s else ""


def aa_only(seq: str | None) -> str:
    return re.sub(r"[^A-Za-z]", "", seq or "").upper()


def sequence_hash(seq: str | None) -> str:
    s = aa_only(seq)
    if not s:
        return ""
    return hashlib.sha256(s.encode("ascii")).hexdigest()


def cyp_family(enzyme: str) -> str:
    m = CYP_FAM_RE.search(enzyme or "")
    if m:
        return f"CYP{m.group(1)}"
    return f"ALIAS:{(enzyme or '').strip() or 'unknown'}"


def murcko(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None:
        return f"INVALID:{smiles or ''}"
    try:
        sc = MurckoScaffold.GetScaffoldForMol(mol)
        if sc is None or sc.GetNumAtoms() == 0:
            return f"NOSCAFFOLD:{Chem.MolToSmiles(mol)}"
        return Chem.MolToSmiles(sc)
    except Exception:
        return f"NOSCAFFOLD:{smiles}"


def substrate_inchikey(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None:
        return ""
    try:
        key = inchi.MolToInchiKey(mol)
        return key or ""
    except Exception:
        return ""


def external_oxygenation_label(reaction_type: str) -> str:
    if (reaction_type or "").strip() in OXY_TYPES:
        return "oxygenation"
    return "non_oxygenation"


def collect_test_keys(bench: list[dict[str, str]], split_col: str) -> dict[str, set[str]]:
    pmids: set[str] = set()
    seqs: set[str] = set()
    families: set[str] = set()
    scaffolds: set[str] = set()
    inchikeys: set[str] = set()
    for r in bench:
        if (r.get(split_col) or "").strip().lower() != "test":
            continue
        for part in re.split(r"[;,|\s]+", (r.get("pmids") or "") + " " + (r.get("pmid") or "")):
            p = norm_pmid(part)
            if p:
                pmids.add(p)
        h = sequence_hash(r.get("protein_sequence"))
        if h:
            seqs.add(h)
        fam = (r.get("cyp_family") or "").strip()
        if fam:
            families.add(fam)
        stored = (r.get("scaffold") or "").strip()
        if stored:
            scaffolds.add(stored)
        smi = (r.get("substrate_smiles") or "").strip()
        recomputed = murcko(smi) if smi else ""
        if recomputed and not recomputed.startswith(("INVALID:", "NOSCAFFOLD:")):
            scaffolds.add(recomputed)
        ik = substrate_inchikey(smi) if smi else ""
        if ik:
            inchikeys.add(ik)
    return {
        "pmid": pmids,
        "sequence": seqs,
        "family": families,
        "scaffold": scaffolds,
        "inchikey": inchikeys,
    }


def reasons_for(row: dict[str, str], split: str, keys: dict[str, set[str]]) -> list[str]:
    reasons: list[str] = []
    if blank(row["Sequence"]):
        reasons.append("missing_sequence")
    if blank(row["sub_Smiles1"]):
        reasons.append("missing_substrate_smiles")
    pmid = row["pmid_norm"]
    if pmid and pmid in keys["pmid"]:
        reasons.append("test PMID")
    if row["sequence_hash"] and row["sequence_hash"] in keys["sequence"]:
        reasons.append("test sequence")
    if split == "scaffold":
        sc = row["murcko_scaffold"]
        if sc.startswith("INVALID:"):
            reasons.append("unparseable_substrate")
        elif sc and sc in keys["scaffold"]:
            reasons.append("test scaffold")
        if row["substrate_InChIKey"] and row["substrate_InChIKey"] in keys["inchikey"]:
            reasons.append("test substrate InChIKey")
    if split == "family":
        fam = row["cyp_family"]
        if fam and fam in keys["family"]:
            reasons.append("test CYP family")
    return reasons


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    with BENCH_CSV.open(encoding="utf-8-sig", newline="") as f:
        bench = list(csv.DictReader(f))
    with (P450RDB / "1. Reactions.csv").open(encoding="latin-1", newline="") as f:
        rxn = list(csv.DictReader(f))

    plant = []
    for i, r in enumerate(rxn, start=1):
        if (r.get("Species") or "").strip().lower() != "plant":
            continue
        enzyme = (r.get("Symbol") or r.get("Name") or "").strip()
        smi = (r.get("sub_Smiles1") or "").strip()
        seq = r.get("Sequence") or ""
        rtype = (r.get("Reaction Type") or "").strip()
        plant.append(
            {
                "p450rdb_reaction_id": f"P450RDB_RXN_{i:04d}",
                "Symbol": (r.get("Symbol") or "").strip(),
                "Name": (r.get("Name") or "").strip(),
                "species_name": (r.get("Species name") or "").strip(),
                "Uniprot_ID": "" if blank(r.get("Uniprot ID")) else (r.get("Uniprot ID") or "").strip(),
                "PMID": "" if blank(r.get("PMID")) else (r.get("PMID") or "").strip(),
                "pmid_norm": norm_pmid(r.get("PMID")),
                "DOI": "" if blank(r.get("DOI")) else (r.get("DOI") or "").strip(),
                "protein_sequence": aa_only(seq),
                "sequence_hash": sequence_hash(seq),
                "substrate_smiles": smi,
                "product_smiles": "" if blank(r.get("pro_Smiles1")) else (r.get("pro_Smiles1") or "").strip(),
                "substrate_InChIKey": substrate_inchikey(smi) if not blank(smi) else "",
                "murcko_scaffold": murcko(smi) if not blank(smi) else "",
                "cyp_family": cyp_family(enzyme),
                "external_reaction_type": rtype,
                "external_oxygenation_label": external_oxygenation_label(rtype),
                "label_source": LABEL_SOURCE,
                "Sequence": seq,
                "sub_Smiles1": smi,
            }
        )

    split_map = {
        "paper": "split_paper",
        "scaffold": "split_scaffold",
        "family": "split_enzyme_family",
    }
    test_keys = {name: collect_test_keys(bench, col) for name, col in split_map.items()}

    train_fields = [
        "p450rdb_reaction_id",
        "Symbol",
        "Name",
        "species_name",
        "Uniprot_ID",
        "PMID",
        "DOI",
        "protein_sequence",
        "sequence_hash",
        "substrate_smiles",
        "product_smiles",
        "substrate_InChIKey",
        "murcko_scaffold",
        "cyp_family",
        "external_reaction_type",
        "external_oxygenation_label",
        "label_source",
        "split",
    ]
    excl_fields = [
        "p450rdb_reaction_id",
        "PMID",
        "Uniprot_ID",
        "sequence_hash",
        "substrate_InChIKey",
        "murcko_scaffold",
        "cyp_family",
        "external_reaction_type",
        "external_oxygenation_label",
        "label_source",
        "exclude_reason",
        "split",
        "Symbol",
        "species_name",
        "substrate_smiles",
    ]

    summary: dict[str, dict] = {}
    for split, keys in test_keys.items():
        train_rows = []
        excl_rows = []
        reason_counter: Counter[str] = Counter()
        for row in plant:
            reasons = reasons_for(row, split, keys)
            if reasons:
                rec = {k: row.get(k, "") for k in excl_fields if k != "exclude_reason"}
                rec["exclude_reason"] = "|".join(reasons)
                rec["split"] = split
                excl_rows.append(rec)
                for rs in reasons:
                    reason_counter[rs] += 1
            else:
                rec = {k: row.get(k, "") for k in train_fields}
                rec["split"] = split
                train_rows.append(rec)

        def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
            with path.open("w", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
                w.writeheader()
                w.writerows(rows)

        write_tsv(OUT / f"p450rdb_plant_{split}_train.tsv", train_fields, train_rows)
        write_tsv(OUT / f"p450rdb_plant_{split}_excluded.tsv", excl_fields, excl_rows)

        def n_label(rows: list[dict[str, str]], lab: str) -> int:
            return sum(1 for r in rows if r["external_oxygenation_label"] == lab)

        summary[split] = {
            "n_plant_universe": len(plant),
            "n_train": len(train_rows),
            "n_excluded": len(excl_rows),
            "train_oxygenation": n_label(train_rows, "oxygenation"),
            "train_non_oxygenation": n_label(train_rows, "non_oxygenation"),
            "exclude_reason_row_counts": dict(reason_counter),
            "test_n_pmid": len(keys["pmid"]),
            "test_n_sequence": len(keys["sequence"]),
            "test_n_family": len(keys["family"]),
            "test_n_scaffold": len(keys["scaffold"]),
            "test_n_inchikey": len(keys["inchikey"]),
            "test_families": sorted(keys["family"]) if split == "family" else None,
        }

    protocol = {
        "experiment_layer": "External P450 reaction pretraining",
        "label_source": LABEL_SOURCE,
        "date": str(date.today()),
        "does_not_modify": [
            "PCYPCat-Bench n=1183",
            "Gold eval n=689",
            "frozen split_* columns",
            "Fig. 6 W1 results",
        ],
        "universe": "P450Rdb Reactions.csv Species==Plant (n computed below)",
        "n_plant": len(plant),
        "external_oxygenation_rule": "Oxidation and Demethylation → oxygenation; all other Reaction Type → non_oxygenation",
        "family_rule": "build_pcypcat_bench.cyp_family: CYP\\d+ → CYPn; else ALIAS:<symbol>. ALIAS:C4H is not mapped to CYP73.",
        "scaffold_rule": "Exclude if P450Rdb Bemis–Murcko SMILES is in the union of frozen Bench test `scaffold` values and Murcko recomputed from Gold test substrate SMILES. Acyclic NOSCAFFOLD keys are kept unless that exact key is in the test set. Also exclude exact substrate InChIKey, exact sequence hash, and test PMID. INVALID SMILES are excluded from scaffold-split train.",
        "paper_rule": "Exclude test PMID and exact sequence hash of Gold test rows.",
        "family_split_rule": "Exclude frozen test cyp_family values, exact sequence hash, and test PMID.",
        "transfer_protocol": "P450Rdb split-specific external train → pretrain head → PCYPCat Gold train fine-tune → frozen Gold test. Do not share checkpoints across splits.",
        "sources": {
            "p450rdb_reactions": str(P450RDB / "1. Reactions.csv"),
            "bench": str(BENCH_CSV),
        },
        "summary": summary,
    }
    (OUT / "protocol.json").write_text(json.dumps(protocol, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    print("wrote", OUT)


if __name__ == "__main__":
    sys.exit(main())
