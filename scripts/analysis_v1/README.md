# PCYPCatDB Methods 2.4/2.5 server workflow

This directory implements the missing analyses without writing to the formal database.

## Scientific gates

- The active SQLite path and SHA256 are read from `data/curation/publication_v1/current.json`.
- Default statistics use evidence grade A, no dispute, and `VERIFIED_CORE` only.
- Chemical analysis requires released, RDKit-parseable substrate and product structures.
- Sequence analysis uses formal reference sequences; exact constructs remain explicitly distinguished.
- Pathway mapping is curator controlled. `prepare_inputs.py` creates `pathway_event_map.tsv`; only rows marked `CURATED` are counted by default.
- Pathway coverage is `NA_NO_CURATED_DENOMINATOR` until the catalogue contains literature-supported total step and total CYP-step counts.
- External structures must map by exact accession or enzyme ID. Unmapped files remain HOLD.

## Installation

```bash
conda env create -f scripts/analysis_v1/environment.yml
conda activate pcypcat-analysis
```

The environment pins IQ-TREE 3.1.4. The scripts nevertheless detect
`iqtree3`, `iqtree2`, or `iqtree` in that order, and an explicit
`IQTREE_BIN` always takes precedence.

P2Rank is not distributed in this conda file. Install Java and the official
P2Rank release, then set `P2RANK_CMD` to the executable's **absolute path**.
The complete workflow fails during preflight, before analysis starts, if this
is missing; it will not stop halfway through after the expensive stages.

Verify the server before launching:

```bash
export P2RANK_CMD=/absolute/path/to/p2rank/prank
bash scripts/analysis_v1/preflight.sh
```

## Run order

First prepare the immutable analysis inputs:

```bash
python scripts/analysis_v1/prepare_inputs.py \
  --out outputs/methods_2_4_2_5_server_run/inputs \
  --structure-dir /path/to/verified/pdb_and_alphafold_files
```

Inspect and curate:

`outputs/methods_2_4_2_5_server_run/inputs/pathway_event_map.tsv`

`pathway_event_map_candidates.tsv` contains term-based review suggestions. They are deliberately marked `RULE_CANDIDATE` and are excluded from strict coverage. Copy only verified rows to `pathway_event_map.tsv`, assign a literature-defined `step_id`, and change their status to `CURATED`.

Fill `total_steps`, `total_cyp_steps`, and `denominator_source` in `pathway_catalog.tsv` only from a cited pathway definition. Blank denominators produce NA rather than a fabricated coverage percentage.

Then execute:

```bash
THREADS=32 \
STRUCTURES=/absolute/path/to/184_verified_structures \
P2RANK_CMD=/absolute/path/to/p2rank/prank \
  bash scripts/analysis_v1/run_all.sh outputs/methods_2_4_2_5_server_run
```

Use the directory name `inputs` (plural) everywhere. `run_all.sh` preserves an
existing `inputs/pathway_event_map.tsv`, so the curator-confirmed mappings are
not replaced. Do not prepare or curate a parallel directory named `input`.

`STRUCTURES` has no machine-specific default. It must be an existing absolute
directory synchronized to the server. The current local audit found 184 files:
178 exact filename-to-accession/enzyme mappings and 6 `UNMAPPED_HOLD`; confirm
the same counts in `inputs/prepare_summary.json` and `inputs/structures.tsv`
before interpreting structure-level results.

To include grade B functional support in a separate sensitivity analysis, run `prepare_inputs.py --include-functional-support` into a different output directory. Do not mix it with the strict A-only result.

## Outputs

- `chemical/reaction_network_nodes.tsv`, `reaction_network_edges.tsv`
- `chemical/pathway_coverage.tsv`
- `chemical/chemical_similarity_edges.tsv`, `chemical_similarity_summary.tsv`
- `chemical/murcko_scaffold_summary.tsv`
- `sequence/cluster_030...090_cluster.tsv`
- `sequence/sequences.mafft.faa`, `cyp_reference.treefile`
- `sequence/mmseqs_all_vs_all.tsv`
- `structure/foldseek_all_vs_all.tsv`, `tmalign_pairs.tsv`, `p2rank/`
- `association/event_pair_features.tsv`, `association_results.tsv`
- `SHA256SUMS.json`

## Interpretation limits

- Morgan/Tanimoto similarity is not chemical identity.
- A formal reference sequence is not automatically the exact assayed construct.
- AlphaFold models are predictions and contain no experimentally observed heme by default.
- P2Rank predicts geometric pockets; a predicted pocket is not automatically the catalytic pocket.
- Pairwise event observations are not fully independent. Bootstrap intervals are reported as robustness summaries, not definitive causal inference.

## Software-method note

The implementation used procedural guidance from: Kassis T, Agarwal V, He Y,
Patel D, Brueckner AM. *Scientific Agent Skills: A Library of Procedural
Knowledge for Research Agents*. arXiv:2609.00065 (2026).
https://doi.org/10.48550/arXiv.2609.00065

