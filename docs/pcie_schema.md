# PCIE Schema Freeze (v0.1)

Status: **frozen for dry-run**. Additive only.

## Immutable (literature / extraction)

| Field | Rule |
|-------|------|
| `reaction_type` | Author/LLM reported label — **PCIE must not overwrite** |
| `reported_type` | Explicit mirror of the above for the identity card |

## Additive (PCIE)

| Field | Layer |
|-------|-------|
| `predicted_superclass` | 4 |
| `predicted_subclass` / `predicted_type` | 4 |
| `prediction_score` | 4 |
| `reaction_signature_json` (+ `sig_*`) | 2 |
| `reaction_center_json` (+ `rc_*`) | 3 |
| `consistency` | 5 |
| `validation_level` | 5 |
| `pcie_note` | 5 |

## `consistency` enum

`PASS` | `REVIEW` | `TYPE_MISMATCH` | `CONFLICT` | `FAIL`

`TYPE_MISMATCH` = structure-supported type differs from reported — **audit asset, not auto-fix**.

## Modules

| File | Role |
|------|------|
| `pcie_schema.py` | Column / enum freeze |
| `pcie_reaction_center.py` | Layer 3 MCS+ΔG |
| `pcie_type_inference.py` | Layers 2+4 |
| `pcie_consistency.py` | Layer 5 |
| `pcie_engine.py` | Orchestration |
| `scripts/run_pcie_dryrun.py` | Trust-pool dry-run |

See `docs/pcie_architecture.md`.
