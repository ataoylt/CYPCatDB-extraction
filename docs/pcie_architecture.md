# PCYPCatDB Chemical Intelligence Engine (PCIE)

Working name for the structure-driven validation layer above raw extraction.
**Not a replacement for literature facts.** Not an auto-curator that rewrites `reaction_type`.

## Hard rule

```text
reported_*  = 文献 / LLM 抽取声称（事实源，只追加旗标，不覆盖）
predicted_* = 结构 / RC / 规则推断（可改、可重算）
consistency = 二者关系（PASS | REVIEW | TYPE_MISMATCH | CONFLICT | FAIL）
```

禁止：

```json
{ "reaction_type": "desaturation" }   // ← 用推断覆盖文献
```

要求：

```json
{
  "reported_type": "hydroxylation",
  "predicted_type": "desaturation",
  "consistency": "TYPE_MISMATCH",
  "validation_level": "STRUCTURE_SUPPORTED"
}
```

`TYPE_MISMATCH` 是**高价值审计信号**，不是自动纠错许可。可能来自：作者笔误、抽取错误、底物/产物/补全结构错误、或多步过程被压成单步标签。

与「主表∪重抽融合」的区别：融合处理的是**两次抽取之间的文献侧冲突**；PCIE 处理的是**文献标签 vs 化学结构**。两侧都遵守 Flag ≠ Delete。

---

## Event identity card (target schema)

```json
{
  "event_id": "...",

  "reported_type": "hydroxylation",

  "predicted_superclass": "Oxidation",
  "predicted_subclass": "Desaturation",
  "prediction_score": 0.91,

  "reaction_signature": {
    "delta_mass": 15.9949,
    "delta_formula": "+O",
    "heavy_atom_change": 1,
    "mcs_ratio": 0.92,
    "bond_delta": 1,
    "ring_delta": 0
  },

  "reaction_center": {
    "atoms": [12],
    "bonds": [],
    "bond_changes": [],
    "rc_type_hint": "Hydroxylation",
    "method": "mcs_local_diff"
  },

  "consistency": "TYPE_MISMATCH",
  "validation_level": "STRUCTURE_SUPPORTED"
}
```

Flat SSOT / candidate columns (additive):

| Column | Source |
|--------|--------|
| `reaction_type` / `reported_type` | Extraction (immutable under PCIE) |
| `predicted_superclass` | Layer 4 |
| `predicted_subclass` / `predicted_type` | Layer 4 |
| `prediction_score` | Layer 4 |
| `reaction_signature` (JSON or `formula_delta` + MCS cols) | Layer 2 |
| `reaction_center` (JSON) | Layer 3 |
| `consistency` / `chem_consistency_status` | Layer 5 |
| `validation_level` | Layer 5 |

---

## Five layers

```text
① Structure Normalization
   name → SMILES → Canonical SMILES → InChIKey
        ↓
② Reaction Signature
   ΔMass, ΔFormula, heavy-atom Δ, MCS ratio, bond/ring Δ
        ↓
③ Reaction Center Extraction
   MCS anchor of invariant core → local graph diff ΔG
   → changed_atoms / changed_bonds / reaction_site
        ↓
④ Reaction Type Inference
   superclass (Oxidation / Cleavage / …)
   → subclass (Hydroxylation / Epoxidation / O-demethylation / …)
        ↓
⑤ Consistency Engine
   reported × predicted × RC × signature × SMARTS
   → PASS | REVIEW | TYPE_MISMATCH | CONFLICT | FAIL
```

Notation: \(RC \approx \Delta G\) where \(G\) is the **molecular graph** (not Gibbs free energy).  
MCS fixes the non-reactive region; the residual atom/bond edits are the reaction center.

### Layer 3 vs RXNMapper

For typical plant CYP single-step pairs (substrate ≈ product), **MCS + local graph diff** is often enough:

| Pattern | Graph cue | RC hint |
|---------|-----------|---------|
| Hydroxylation | C–H → C–OH | atom C\* |
| O-demethylation | R–O–CH₃ → R–OH | O–CH₃ motif |
| Epoxidation | C=C → epoxide | (Cᵢ, Cⱼ) |

RXNMapper remains optional for hard cases (large rearrangements, multi-site, stereo-heavy). Default path for CYP-like pairs should be `ReactionCenterExtractor`, not “always RXNMapper”.

### Layer 5 outcomes

| Status | Meaning |
|--------|---------|
| `PASS` | reported ≈ predicted; signature & RC coherent |
| `REVIEW` | weak signal / incomplete structure / borderline MCS |
| `TYPE_MISMATCH` | structures support a **different** type than reported — keep both |
| `CONFLICT` | signature / RC / SMARTS disagree among themselves |
| `FAIL` | cannot build signature (missing/invalid structures) |

---

## What already exists in-repo

| PCIE layer | Current artifact |
|------------|------------------|
| ① Normalization | chem dry-run entity resolution / SMILES online |
| ② Signature (partial) | `reaction_chem_consistency.py`: `formula_delta`, MCS coverage |
| ③ RC (partial) | `chem_changed_atoms` / `chem_changed_bonds` counts; export “Reaction center” stubs |
| ④ Type inference | **not separated** — must not write into `reaction_type` |
| ⑤ Consistency (partial) | `chem_consistency_status` ∈ {PASS, REVIEW, CONFLICT, FAIL} — extend with `TYPE_MISMATCH` |

Gap: predicted type fields, explicit RC atom indices, and the **non-overwrite contract** as a first-class schema.

---

## Paper framing (draft)

> Existing CYP resources largely curate enzyme–substrate–product events. PCYPCatDB additionally builds a structure-driven **Reaction Signature** and **Reaction Center** layer, enabling automated chemical validation and standardized reaction representation while preserving author-reported labels as the primary fact source.

Literature volume is reproducible; **Signature + RC + Consistency Engine** is the data-layer differentiator, and directly supports downstream tasks: reaction classification, RC/SOM prediction, enzyme function models, GNN training.

---

## Implementation posture

1. Additive columns only; never mutate `reported_type` / extraction `reaction_type` under PCIE.
2. Dry-run on candidate / trust pools before any SSOT promote.
3. Prefer MCS+ΔG RC for CYP-like pairs; gate RXNMapper behind `RC_ELIGIBLE` / hard cases.
4. `TYPE_MISMATCH` feeds curator queues — same spirit as Flag ≠ Delete.

### Dry-run (pcie_v0.1)

- Schema freeze: `docs/pcie_schema.md`, `pcie_schema.py`
- Engine: `pcie_engine.py` (+ `pcie_reaction_center.py`, `pcie_type_inference.py`, `pcie_consistency.py`)
- Runner: `scripts/run_pcie_dryrun.py`
- Outputs: `output/post_extract_dryrun/pcie/`

First trust-pool run (aligned_span_trust × chem SMILES join):

| Metric | N |
|--------|---|
| trust rows | 3496 |
| SMILES joined | 2137 |
| PASS | 1201 |
| TYPE_MISMATCH | 381 |
| CONFLICT | 207 |
| REVIEW | 213 |
| FAIL (mostly no SMILES) | 1494 |

`reported_type` always mirrored `reaction_type` (zero overwrites).

### Triage (post dry-run)

Script: `scripts/pcie_triage_queues.py` → `output/post_extract_dryrun/pcie/triage/`

TYPE_MISMATCH auto-classes: `CONCEPT_CONFUSION` | `NAME_STRUCTURE_COLLAPSE` | `MULTI_STEP_CASCADE` | `OTHER`  
CONCEPT accept writes **`curated_type_suggested` only** — never mutates `reported_type`.

See also: `docs/pcypcatdb_curation_layers.md`, `docs/main_reextract_fusion.md`, `docs/pcie_schema.md`, `reaction_chem_consistency.py`.
