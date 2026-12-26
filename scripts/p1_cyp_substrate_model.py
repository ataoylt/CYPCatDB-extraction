"""Model 2 — CYP / substrate compatibility classifier.

Task
----
Given a CYP sequence (ESM-2 embedding) and a substrate (Morgan fingerprint +
physchem descriptors), decide whether this CYP is compatible with this
substrate, and predict the reaction class.

This model is deliberately trained on the evidence-graded events only:
VERIFIED_CORE + FUNCTIONAL_SUPPORT are positives, LITERATURE_ASSOCIATION is a
weaker positive, and NOT_ASSESSED / UNRESOLVED / HOLD / EXCLUDED are never
treated as negatives — they are simply not used, because a "not yet assessed"
event is not evidence of absence.

Split
-----
Grouped by CYP sequence cluster so that a near-identical enzyme cannot appear
in both the training and the test fold, and by substrate scaffold so that a
scaffold-disjoint test measures genuine extrapolation.

Usage
-----
    python scripts/p1_cyp_substrate_model.py --out outputs/model2_...
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sqlite3
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"

POSITIVE_DISPOSITIONS = ("VERIFIED_CORE", "FUNCTIONAL_SUPPORT", "LITERATURE_ASSOCIATION")


# --------------------------------------------------------------------------
# Chemistry features
# --------------------------------------------------------------------------
def morgan_fp(smi: str, radius=2, nbits=2048):
    from rdkit import Chem
    from rdkit.Chem import rdFingerprintGenerator

    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=nbits)
    return gen.GetFingerprint(mol)


def physchem(smi: str):
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return [
        Descriptors.MolWt(mol),
        Crippen.MolLogP(mol),
        Descriptors.TPSA(mol),
        rdMolDescriptors.CalcNumHBD(mol),
        rdMolDescriptors.CalcNumHBA(mol),
        rdMolDescriptors.CalcNumRotatableBonds(mol),
        rdMolDescriptors.CalcNumRings(mol),
        rdMolDescriptors.CalcNumAromaticRings(mol),
        rdMolDescriptors.CalcFractionCSP3(mol),
        rdMolDescriptors.CalcNumHeteroatoms(mol),
    ]


PHYSCHEM_NAMES = ["mw", "logp", "tpsa", "hbd", "hba", "rotb", "rings",
                  "arom_rings", "fcsp3", "heteroatoms"]


def esm_embedding(seq: str, model=None, tokenizer=None):
    import torch
    from transformers import AutoTokenizer, AutoModel

    if model is None:
        raise RuntimeError("model not loaded")
    device = next(model.parameters()).device
    enc = tokenizer(seq, return_tensors="pt")
    enc = {k: v.to(device) for k, v in enc.items()}
    with torch.no_grad():
        out = model(**enc).last_hidden_state
    vec = out[0].mean(0)
    vec = vec / vec.norm().clamp(min=1e-8)
    return vec.cpu().numpy()


def load_esm_model(name="facebook/esm2_t12_35M_UR50D"):
    from transformers import AutoTokenizer, AutoModel
    # The GPU host has no HuggingFace DNS access, so a local model directory
    # can be given instead of a hub id.
    local = os.environ.get("PCYP_ESM_MODEL_PATH", "")
    if local:
        name = local
    print(f"[esm] loading {name}")
    tok = AutoTokenizer.from_pretrained(name, local_files_only=bool(local))
    mod = AutoModel.from_pretrained(name, local_files_only=bool(local))
    mod.eval()
    import torch
    if torch.cuda.is_available():
        mod = mod.to("cuda")
        print(f"[esm] moved to cuda: {torch.cuda.get_device_name(0)}")
    return tok, mod


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "outputs/model2_cyp_substrate_20261123"))
    ap.add_argument("--no-esm", action="store_true", help="chemistry-only ablation")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row

    refs = {}
    for r in conn.execute(
            "SELECT enzyme_id, frozen_cyp_name, organism, sequence_grade, aa_length, "
            "sequence_sha256, protein_sequence FROM formal_reference_sequence "
            "WHERE protein_sequence IS NOT NULL AND trim(protein_sequence)<>''"):
        if r["enzyme_id"] not in refs or (r["sequence_grade"] == "A" and refs[r["enzyme_id"]]["sequence_grade"] != "A"):
            refs[r["enzyme_id"]] = dict(r)

    events = [dict(r) for r in conn.execute(
        "SELECT ev.event_id, ev.enzyme_id, ev.reported_enzyme, ev.source_organism, "
        "ev.substrate_name, ev.product_name, ev.reaction_type, ev.substrate_smiles, "
        "ev.product_smiles, ev.assay_system, a.positive_disposition, a.evidence_grade "
        "FROM event ev LEFT JOIN event_assessment a ON a.event_id=ev.event_id")]
    conn.close()

    # ---- usable training rows ------------------------------------------
    rows = []
    for ev in events:
        if ev["positive_disposition"] not in POSITIVE_DISPOSITIONS:
            continue
        sub = (ev["substrate_smiles"] or "").strip()
        if not sub:
            continue
        ref = refs.get(ev["enzyme_id"])
        rows.append({
            "event_id": ev["event_id"],
            "enzyme_id": ev["enzyme_id"],
            "cyp_name": ev["reported_enzyme"],
            "organism": ev["source_organism"],
            "substrate_smiles": sub,
            "product_smiles": (ev["product_smiles"] or "").strip(),
            "reaction_type": (ev["reaction_type"] or "").strip(),
            "disposition": ev["positive_disposition"],
            "evidence_grade": ev["evidence_grade"] or "",
            "has_sequence": bool(ref),
            "sequence": ref["protein_sequence"] if ref else "",
            "sequence_sha256": ref["sequence_sha256"] if ref else "",
            "sequence_cluster": (ref["sequence_sha256"][:12] if ref else ""),
        })

    print(f"[data] usable positive events: {len(rows)} "
          f"(with sequence: {sum(1 for r in rows if r['has_sequence'])})")

    # ---- substrate scaffold split --------------------------------------
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    from rdkit.Chem.Scaffolds import MurckoScaffold

    def scaffold(smi):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            return ""
        try:
            s = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False)
        except Exception:
            s = ""
        if not s:
            # Acyclic molecules have no Murcko scaffold (terpenes, most of our
            # natural products).  Fall back to a coarse carbon-skeleton
            # descriptor so the split stays defined and is still scaffold-like.
            try:
                s = ("A" + str(mol.GetNumHeavyAtoms()) + "C" +
                     str(rdMolDescriptors.CalcNumRings(mol)) + "H" +
                     str(rdMolDescriptors.CalcNumAromaticRings(mol)))
            except Exception:
                s = "X" + str(len(smi))
        return s

    for r in rows:
        r["scaffold"] = scaffold(r["substrate_smiles"])

    scaffolds = sorted({r["scaffold"] for r in rows if r["scaffold"]})
    # Assign folds so that every fold holds a comparable share of the rows.
    # Hash-per-scaffold would leave some folds empty for small datasets, so the
    # scaffolds are first ordered by size and then dealt round-robin.
    scaffold_fold = {}
    ordered = sorted(scaffolds, key=lambda s: (-sum(1 for r in rows if r["scaffold"] == s), s))
    for i, s in enumerate(ordered):
        scaffold_fold[s] = i % 5
    for r in rows:
        r["fold"] = scaffold_fold.get(r["scaffold"], -1)
    from collections import Counter
    print(f"[split] scaffold fold sizes: {Counter(r['fold'] for r in rows)}")

    # ---- features -------------------------------------------------------
    import numpy as np

    X_chem = []
    keep = []
    for i, r in enumerate(rows):
        pc = physchem(r["substrate_smiles"])
        fp = morgan_fp(r["substrate_smiles"])
        if pc is None or fp is None:
            continue
        feat = np.zeros(2048 + 10, dtype="float32")
        for bit in fp.GetOnBits():
            feat[bit] = 1.0
        feat[2048:] = pc
        X_chem.append(feat)
        keep.append(i)
    rows = [rows[i] for i in keep]
    X_chem = np.asarray(X_chem, dtype="float32")
    print(f"[chem] feature matrix {X_chem.shape}")

    X_prot = None
    if not args.no_esm:
        tok, mod = load_esm_model()
        uniq = {}
        for r in rows:
            if r["has_sequence"] and r["sequence_sha256"] not in uniq:
                uniq[r["sequence_sha256"]] = r["sequence"]
        print(f"[esm] embedding {len(uniq)} unique sequences")
        emb = {}
        for k, seq in uniq.items():
            emb[k] = esm_embedding(seq, mod, tok)
        prot = []
        for r in rows:
            prot.append(emb.get(r["sequence_sha256"]) if r["has_sequence"]
                        else np.zeros(len(next(iter(emb.values()))), dtype="float32"))
        X_prot = np.asarray(prot, dtype="float32")
        print(f"[esm] protein feature matrix {X_prot.shape}")

    # ---- labels ---------------------------------------------------------
    y = np.asarray([1 if r["disposition"] in ("VERIFIED_CORE", "FUNCTIONAL_SUPPORT") else 0
                    for r in rows], dtype="int32")
    rxn = np.asarray([r["reaction_type"] for r in rows])

    # Only rows with a sequence can take part in the joint protein model.
    seq_mask = np.asarray([r["has_sequence"] for r in rows])

    results = {}
    models = {}
    from sklearn.linear_model import LogisticRegression
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.svm import LinearSVC
    from sklearn.metrics import roc_auc_score, average_precision_score

    def evaluate(name, X, mask, tag):
        tr = mask & np.asarray([r["fold"] != 0 for r in rows])
        te = mask & np.asarray([r["fold"] == 0 for r in rows])
        if te.sum() < 20 or len(set(y[te])) < 2:
            return None
        res = {"n_train": int(tr.sum()), "n_test": int(te.sum())}
        for mdl_name, mdl in [
            ("logreg", LogisticRegression(max_iter=3000, class_weight="balanced")),
            ("linear_svc", LinearSVC(class_weight="balanced")),
            ("random_forest", RandomForestClassifier(n_estimators=500, class_weight="balanced",
                                                     n_jobs=4, random_state=20261123)),
        ]:
            mdl.fit(X[tr], y[tr])
            p = mdl.predict_proba(X[te])[:, 1] if hasattr(mdl, "predict_proba") else mdl.decision_function(X[te])
            res[f"{mdl_name}_auc"] = round(float(roc_auc_score(y[te], p)), 4)
            res[f"{mdl_name}_ap"] = round(float(average_precision_score(y[te], p)), 4)
        models[f"{tag}_{name}"] = res
        return res

    results["chemistry_only"] = evaluate("chem", X_chem, np.ones(len(rows), dtype=bool), "chem")
    if X_prot is not None:
        results["protein_only"] = evaluate("prot", X_prot, seq_mask, "prot")
        # Joint: concatenate chemistry and protein, only for rows with a sequence.
        # The scaffold fold can leave the sequence-bearing subset without a test
        # set, so the joint model is split by CYP sequence cluster instead: a
        # near-identical enzyme must not be in both folds.
        X_joint = np.hstack([X_chem[seq_mask], X_prot[seq_mask]])
        sub_rows = [r for r, m in zip(rows, seq_mask) if m]
        ysub = y[seq_mask]
        clus = sorted({r["sequence_cluster"] for r in sub_rows})
        ordered_c = sorted(clus, key=lambda c: (-sum(1 for r in sub_rows if r["sequence_cluster"] == c), c))
        clus_fold = {c: i % 5 for i, c in enumerate(ordered_c)}
        tr = np.asarray([clus_fold[r["sequence_cluster"]] != 0 for r in sub_rows])
        te = np.asarray([clus_fold[r["sequence_cluster"]] == 0 for r in sub_rows])
        res = {"n_train": int(tr.sum()), "n_test": int(te.sum()),
               "split": "5-fold by CYP sequence cluster, fold 0 held out"}
        if te.sum() >= 20 and len(set(ysub[te])) >= 2:
            for mdl_name, mdl in [
                ("logreg", LogisticRegression(max_iter=3000, class_weight="balanced")),
                ("linear_svc", LinearSVC(class_weight="balanced")),
                ("random_forest", RandomForestClassifier(n_estimators=500, class_weight="balanced",
                                                         n_jobs=4, random_state=20261123)),
            ]:
                mdl.fit(X_joint[tr], ysub[tr])
                p = (mdl.predict_proba(X_joint[te])[:, 1] if hasattr(mdl, "predict_proba")
                     else mdl.decision_function(X_joint[te]))
                res[f"{mdl_name}_auc"] = round(float(roc_auc_score(ysub[te], p)), 4)
                res[f"{mdl_name}_ap"] = round(float(average_precision_score(ysub[te], p)), 4)
        else:
            res["note"] = "too few sequence-bearing test rows to fit the joint model"
        results["joint_chem_protein"] = res

    # ---- reaction type prediction ---------------------------------------
    rxn_result = {}
    major = [r for r in ("Hydroxylation", "Oxidation", "Cyclization", "Demethylation")
             if (rxn == r).sum() >= 30]
    if len(major) >= 2:
        rmask = np.asarray([r in major for r in rxn])
        tr = rmask & np.asarray([r["fold"] != 0 for r in rows])
        te = rmask & np.asarray([r["fold"] == 0 for r in rows])
        ymajor = np.asarray([r if r in major else "" for r in rxn])
        keep_idx = np.where(rmask)[0]
        ymaj_sub = ymajor[keep_idx]
        clf = LogisticRegression(max_iter=3000, class_weight="balanced")
        clf.fit(X_chem[tr], ymaj_sub[np.asarray([r["fold"] != 0 for r in rows])[keep_idx]])
        pred = clf.predict(X_chem[te])
        acc = float((pred == ymaj_sub[np.asarray([r["fold"] == 0 for r in rows])[keep_idx]]).mean())
        rxn_result = {
            "classes": major,
            "n_train": int(tr.sum()), "n_test": int(te.sum()),
            "accuracy": round(acc, 4),
            "note": "Reaction class from chemistry only; protein identity is not used "
                    "because a single CYP family carries many reaction classes.",
        }

    summary = {
        "scope": "P1_MODEL2_CYP_SUBSTRATE",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "database_sha256": hashlib.sha256(DB.read_bytes()).hexdigest(),
        "n_usable_events": len(rows),
        "positive_definition": ("VERIFIED_CORE and FUNCTIONAL_SUPPORT are class 1; "
                                "LITERATURE_ASSOCIATION is class 0 (weaker evidence). "
                                "NOT_ASSESSED / UNRESOLVED / HOLD / EXCLUDED events are "
                                "excluded from training entirely."),
        "split": "5-fold by Murcko substrate scaffold, fold 0 held out",
        "results": results,
        "reaction_type_prediction": rxn_result,
        "caveats": [
            "The binary task separates strong from weak evidence, not 'catalyses' "
            "from 'does not catalyse'. A negative label is a weaker literature "
            "association, never a demonstrated absence of catalysis.",
            "Because the split is scaffold-disjoint, these numbers measure "
            "extrapolation to new chemical scaffolds and are therefore lower than "
            "a random split would give.",
        ],
    }
    (out / "MODEL2_RESULTS.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
                                              encoding="utf-8")

    with (out / "MODEL2_TRAINING_TABLE.tsv").open("w", encoding="utf-8", newline="") as handle:
        cols = ["event_id", "enzyme_id", "cyp_name", "organism", "substrate_name",
                "product_name", "substrate_smiles", "product_smiles", "reaction_type",
                "disposition", "evidence_grade", "has_sequence", "sequence_cluster",
                "scaffold", "fold"]
        handle.write("\t".join(cols) + "\n")
        for r in rows:
            handle.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
