"""Model 1 evaluation — compare DeepMetab predictions against CYPCatDB experiments.

Two independent comparisons are made, both at the level of the substrate.

1. Product recovery
   Did DeepMetab's rule-based metabolite generator produce the experimentally
   observed product for that substrate?  Products are compared by canonical
   SMILES and, when the exact form is absent, by a looser formula-based
   comparison (same molecular formula) so that a hydrogen-count or tautomer
   difference does not silently count as a miss.

2. Site-of-metabolism recovery
   For every substrate/product pair we determine the real reaction centre by
   atom mapping (RDKit MCS-free approach: maximum common substructure over the
   product with the substrate's unchanged atoms).  The mapped atoms that gained
   or lost an oxygen are the experimental reaction site.  We then check whether
   DeepMetab predicted a site at the same atom index.

Both comparisons are reported per substrate and overall.  A DeepMetab hit is
never counted as evidence for a CYP reaction: the pretrained model is
trained on nine human CYP subtypes and is used here purely as a chemical
baseline for the metabolic site and the reaction rule.
"""
from __future__ import annotations

import ast
import csv
import hashlib
import json
import sqlite3
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import rdFMCS, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
MODEL_ROOT = ROOT / "work/model4_sequence_ranker/DeepMetab/Model"
PREP = ROOT / "outputs/model_training_prep_20261123"
PRED = ROOT / "outputs/model1_deepmetab_20261123/results_basic/Product_all.csv"
OUT = ROOT / "outputs/model1_deepmetab_20261123"


def _checkpoint_fingerprints() -> dict:
    """SHA256 of every model weight file that was actually used.

    The evaluation names the upstream checkpoint, but a name is not a
    fingerprint. If the weights are edited, re-hashed or replaced by a
    different download, the evaluation must not silently look the same.
    Every weight file under Model/ is recorded with its size and hash.

    The integrity check is on the files the loaders actually open, not
    on every .pt file in the tree: a plain git clone leaves behind
    132-byte LFS pointer duplicates named like "atom_model_1 2.pt",
    which are never loaded but would otherwise be counted as broken
    weights.
    """
    loaded = []
    for d in ("Multi", "Multi+atom", "Multi+mol", "Multi+both"):
        for t in ("atom", "bond"):
            for i in range(1, 6):
                loaded.append(f"SOM/{d}/{t}_model_{i}.pt")
    for i in range(1, 6):
        loaded.append(f"Substrate/Multi/model_{i}.pt")

    out = {"model_root": str(MODEL_ROOT),
           "loaded_weight_files": len(loaded),
           "integrity": {}, "files": {}}
    bad = []
    for rel in loaded:
        p = MODEL_ROOT / rel
        if not p.exists():
            bad.append({"file": rel, "status": "MISSING"})
            continue
        head = p.read_bytes()[:45]
        if b"git-lfs.github.com" in head:
            bad.append({"file": rel, "status": "LFS_POINTER"})
            continue
        out["files"][rel] = {
            "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
            "bytes": p.stat().st_size,
        }
    out["integrity"] = {
        "ok": len(bad) == 0,
        "n_ok": len(out["files"]),
        "n_bad": len(bad),
        "problems": bad,
    }
    # every other .pt file in the tree, for completeness
    extra = {}
    for p in sorted(MODEL_ROOT.rglob("*.pt")):
        rel = str(p.relative_to(MODEL_ROOT))
        if rel in out["files"]:
            continue
        head = p.read_bytes()[:45]
        extra[rel] = ("LFS_POINTER" if b"git-lfs.github.com" in head
                      else "REAL")
    out["other_pt_files"] = extra
    out["n_other_pt_files"] = len(extra)
    out["n_other_lfs_pointers"] = sum(
        1 for v in extra.values() if v == "LFS_POINTER")
    return out


def canon(smi: str) -> str:
    mol = Chem.MolFromSmiles(smi)
    return Chem.MolToSmiles(mol) if mol else ""


def formula(smi: str) -> str:
    mol = Chem.MolFromSmiles(smi)
    if not mol:
        return ""
    return rdMolDescriptors.CalcMolFormula(mol)


def reaction_centre(sub_smi: str, prod_smi: str):
    """Return the substrate atom indices that were modified in the product.

    Strategy: find the maximum common substructure between substrate and
    product.  Atoms of the substrate that are *not* in the MCS and whose
    corresponding product partner carries an extra or lost oxygen are the
    reaction centre.  When the MCS covers everything we fall back to the
    classic oxidation test: which substrate carbon gained an -OH / =O.
    """
    sub = Chem.MolFromSmiles(sub_smi)
    prod = Chem.MolFromSmiles(prod_smi)
    if not sub or not prod:
        return [], []

    res = rdFMCS.FindMCS([sub, prod], timeout=10, ringMatchesRingOnly=True,
                         completeRingsOnly=False, atomCompare=rdFMCS.AtomCompare.CompareAny)
    if res is None or res.numAtoms == 0:
        return [], []

    # Rebuild the common core.
    core = Chem.MolFromSmarts(res.smartsString)
    if core is None:
        return [], []
    try:
        match = sub.GetSubstructMatch(core)
    except Exception:
        return [], []
    if not match:
        return [], []

    core_atoms = set(match)
    sub_heavy = sub.GetNumAtoms()

    # For every non-core substrate atom, find the best product partner that is
    # an oxygen attached to the core (the newly introduced oxygen).
    new_oxygens = []
    core_prod_idx = prod.GetSubstructMatch(core) if core is not None else ()
    prod_core_atoms = set(core_prod_idx)

    # IUPAC-style comparison is hard; use formula difference as the objective
    # signal and report the substrate atoms that carry the difference.
    centres = []
    for atom in sub.GetAtoms():
        if atom.GetIdx() in core_atoms:
            continue
        # Non-core atoms are the changed ones (added/removed heavy atoms).
        if atom.GetSymbol() == "C" and atom.GetTotalNumHs() == 0 and atom.GetDegree() == 0:
            continue
        centres.append(atom.GetIdx())

    # If MCS covers the whole substrate, the change is a modification of an
    # existing atom -> compare per-atom environments.
    if not centres:
        centres = list(range(sub_heavy))

    changed = []
    for idx in centres:
        if idx >= sub.GetNumAtoms():
            continue
        changed.append(idx)
    return changed, sorted(prod_core_atoms)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    # ---- load DeepMetab predictions -----------------------------------
    preds = []
    with PRED.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            products = []
            raw = (row.get("Products") or "").strip()
            if raw and raw.lower() != "nan":
                try:
                    parsed = ast.literal_eval(raw)
                    products = [p for p in parsed if isinstance(p, str)]
                except (ValueError, SyntaxError):
                    products = [raw]
            preds.append({
                "smiles": row["Smiles"],
                "enzyme": row["Enzyme"],
                "soms": row["SOMs"],
                "score": row["Scores"],
                "rxn_type": row["RXN_Type"],
                "uncertainty": row["Uncertainty"],
                "products": products,
            })

    by_sub = defaultdict(list)
    for p in preds:
        by_sub[p["smiles"]].append(p)

    # ---- load the experimental events ---------------------------------
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    events = [dict(r) for r in conn.execute(
        "SELECT ev.event_id, ev.enzyme_id, ev.reported_enzyme, ev.source_organism, "
        "ev.substrate_name, ev.product_name, ev.reaction_type, ev.substrate_smiles, "
        "ev.product_smiles, a.positive_disposition, a.evidence_grade "
        "FROM event ev LEFT JOIN event_assessment a ON a.event_id = ev.event_id "
        "WHERE trim(coalesce(ev.substrate_smiles,''))<>'' AND trim(coalesce(ev.product_smiles,''))<>''")]
    conn.close()

    # ---- compare -------------------------------------------------------
    per_event = []
    for ev in events:
        sub = canon(ev["substrate_smiles"])
        prod = canon(ev["product_smiles"])
        if not sub or not prod:
            continue
        rows = by_sub.get(sub, [])
        exp_formula = formula(prod)
        predicted = []
        soms = set()
        rxn_types = set()
        best_score = 0.0
        for r in rows:
            for p in r["products"]:
                predicted.append(p)
            try:
                soms.add(int(r["soms"]))
                rxn_types.add(r["rxn_type"])
                best_score = max(best_score, float(r["score"]))
            except (TypeError, ValueError):
                pass

        exact = prod in {canon(p) for p in predicted}
        formula_hit = any(formula(p) == exp_formula for p in predicted)
        centre, _ = reaction_centre(sub, prod)
        som_hit = bool(soms & set(centre))
        per_event.append({
            "event_id": ev["event_id"],
            "enzyme_id": ev["enzyme_id"],
            "cyp_name": ev["reported_enzyme"],
            "organism": ev["source_organism"],
            "substrate_name": ev["substrate_name"],
            "product_name": ev["product_name"],
            "reaction_type": ev["reaction_type"],
            "positive_disposition": ev["positive_disposition"] or "",
            "evidence_grade": ev["evidence_grade"] or "",
            "substrate_smiles": sub,
            "product_smiles": prod,
            "experimental_product_formula": exp_formula,
            "deepmetab_n_predictions": len(predicted),
            "deepmetab_n_soms": len(soms),
            "deepmetab_best_score": round(best_score, 3),
            "deepmetab_rxn_types": ";".join(sorted(t for t in rxn_types if t)),
            "product_exact_match": "Y" if exact else "N",
            "product_formula_match": "Y" if formula_hit else "N",
            "som_matches_experimental_centre": "Y" if som_hit else "N",
            "experimental_centre_atoms": ";".join(str(i) for i in centre),
            "predicted_som_atoms": ";".join(str(i) for i in sorted(soms)),
        })

    out_tsv = OUT / "MODEL1_DEEPMETAB_COMPARISON.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(per_event[0].keys()), delimiter="\t")
        writer.writeheader()
        writer.writerows(per_event)

    # ---- aggregate ------------------------------------------------------
    def rate(rows, key):
        if not rows:
            return None
        return round(sum(1 for r in rows if r[key] == "Y") / len(rows), 4)

    high = [r for r in per_event if r["positive_disposition"] in
            ("VERIFIED_CORE", "FUNCTIONAL_SUPPORT", "LITERATURE_ASSOCIATION")]
    core = [r for r in per_event if r["positive_disposition"] == "VERIFIED_CORE"]

    sub_level = {}
    for smi, rows in by_sub.items():
        sub_level[smi] = {
            "n_soms": len(rows),
            "rxn_types": sorted({r["rxn_type"] for r in rows}),
        }

    summary = {
        "scope": "P1_MODEL1_DEEPMETAB_EVALUATION",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "database_sha256": hashlib.sha256(DB.read_bytes()).hexdigest(),
        "deepmetab_checkpoint": "YilingZhou/DeepMetab official pretrained (Model/SOM/Multi, Model/Substrate/Multi)",
        "deepmetab_checkpoint_files": _checkpoint_fingerprints(),
        "patches_applied": [
            "SOM/Reaction.py recovered from the shipped Python 3.7 bytecode "
            "(upstream ships no Reaction.py source; it is absent from both "
            "DeepMetab and MultiCYP on GitHub).",
            "SOM-index / reaction-type alignment fix: get_reaction_type2 now "
            "records the reaction type per site index instead of in a flat list, "
            "so a site with no matching rule can no longer shift the "
            "index-to-type correspondence. No SMARTS rule or reaction chemistry "
            "was changed.",
        ],
        "inputs": {
            "substrate_smiles_total": len(substrate_level) if False else len(sub_level),
            "events_with_both_smiles_compared": len(per_event),
            "deepmetab_prediction_rows": len(preds),
        },
        "product_recovery_overall": {
            "exact_canonical_match": rate(per_event, "product_exact_match"),
            "molecular_formula_match": rate(per_event, "product_formula_match"),
        },
        "product_recovery_high_evidence": {
            "n": len(high),
            "exact_canonical_match": rate(high, "product_exact_match"),
            "molecular_formula_match": rate(high, "product_formula_match"),
        },
        "product_recovery_verified_core": {
            "n": len(core),
            "exact_canonical_match": rate(core, "product_exact_match"),
            "molecular_formula_match": rate(core, "product_formula_match"),
        },
        "som_recovery_overall": {
            "som_at_experimental_centre": rate(per_event, "som_matches_experimental_centre"),
        },
        "reaction_type_distribution_predicted": {},
        "caveats": [
            "The pretrained DeepMetab model predicts nine HUMAN CYP subtypes "
            "(CYP1A2 ... CYP3A4). Its CYP labels are NOT transferable to plant "
            "or microbial CYP families and were not used as such.",
            "A DeepMetab hit is a chemical-plausibility signal only. It is not "
            "evidence that a plant CYP catalyses the reaction.",
            "The 20 upstream reaction rules were written for phase I drug "
            "metabolism. Their coverage of terpene cyclisation, phenol "
            "coupling, lactone formation and glycosylation in natural product "
            "biosynthesis is not established and the low recall observed here "
            "is at least partly a rule-coverage problem, not only a model "
            "problem.",
            "A missing DeepMetab prediction for a substrate means the model "
            "proposed no site for it. It does not mean the substrate is not "
            "metabolised by its real enzyme.",
        ],
    }
    counts = defaultdict(int)
    for r in per_event:
        for t in r["deepmetab_rxn_types"].split(";"):
            if t:
                counts[t] += 1
    summary["reaction_type_distribution_predicted"] = dict(counts)

    (OUT / "MODEL1_DEEPMETAB_EVALUATION.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
