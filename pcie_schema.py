"""
PCIE schema freeze — additive fields only.

Hard rule: never overwrite extraction `reaction_type` / `reported_type`.
See docs/pcie_architecture.md and docs/pcie_schema.md.
"""

from __future__ import annotations

SCHEMA_VERSION = "pcie_v0.1"

# Layers
LAYER_NORMALIZE = 1
LAYER_SIGNATURE = 2
LAYER_RC = 3
LAYER_TYPE = 4
LAYER_CONSISTENCY = 5

# Consistency vocabulary (extends legacy PASS/REVIEW/CONFLICT/FAIL)
CONSISTENCY_VALUES = (
    "PASS",
    "REVIEW",
    "TYPE_MISMATCH",
    "CONFLICT",
    "FAIL",
)

VALIDATION_LEVELS = (
    "STRUCTURE_UNSUPPORTED",  # no usable dual SMILES
    "SIGNATURE_ONLY",           # Layer 2 only
    "STRUCTURE_SUPPORTED",      # Layer 2+3
    "TYPE_INFERRED",            # Layer 4 ran
    "CROSS_CHECKED",            # Layer 5 full
)

# Additive output columns (flat CSV). reported_type mirrors reaction_type; never mutate source.
PCIE_COLUMNS = (
    "pcie_schema_version",
    "reported_type",
    "predicted_superclass",
    "predicted_subclass",
    "predicted_type",
    "prediction_score",
    "reaction_signature_json",
    "reaction_center_json",
    "consistency",
    "validation_level",
    "pcie_note",
    # denormalized signature / RC for spreadsheet use
    "sig_delta_formula",
    "sig_delta_mass",
    "sig_mcs_ratio",
    "sig_heavy_atom_change",
    "rc_atoms",
    "rc_bonds",
    "rc_type_hint",
    "rc_method",
)

# reported_type is a copy of extraction reaction_type — immutable under PCIE writers
IMMUTABLE_SOURCE_FIELDS = (
    "reaction_type",
    "reported_type",
    "基因",
    "酶",
    "底物",
    "产物",
    "evidence_span",
    "evidence_type",
    "substrate_smiles",
    "product_smiles",
)
