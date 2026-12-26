# Main ∪ Re-extract Fusion Strategy

Dry-run only. Does **not** write SSOT / promote.

Script: `scripts/fuse_main_reextract_dryrun.py`  
Outputs: `output/post_extract_dryrun/fusion/`

## Why

Two extracts of the same doubtful PDFs show large exclusive sets (~2.7k main-only soft keys, ~3.2k re-only) and unstable metadata, while soft-aligned gene–substrate–product triples are mostly stable. LLM long-context recall fluctuates; fusion should maximize coverage then expose uncertainty.

## Fusion rules

### 1. Core reaction = UNION

Soft key: `(norm(基因), norm(底物), norm(产物))` per PDF.

| Source | Disposition |
|--------|-------------|
| Soft-aligned in both tables | Merge into one fused row |
| Only in main (overlap PDF) | Keep as `singleton_review` |
| Only in re-extract | Keep as `singleton_review` |
| Main PDF never re-extracted | Pass-through `main_only_pdf` |

### 2. Evidence span prefers re-extract **fill**, not blind overwrite

| Main span | Re span | Action |
|-----------|---------|--------|
| empty | present | **Fill** from re-extract (+ location fields if blank) |
| present | same | Keep; flag `span_both_agree` |
| present | different | **Keep main**; store re in `fusion_span_alt`; pool `aligned_span_conflict` |
| empty | empty | Leave empty; pool `aligned_no_span` |

Empirically: re-extract raised span fill ~44%→73% on overlap rows and almost never changed an existing agreeing span. The rare dual-disagree cases must not silently overwrite.

### 3. Metadata drift → conservative downgrade

- **confidence** rank: `Needs_review < Low < Medium < High` → keep the **lower**.
- **evidence_type**: on conflict prefer the **vaguer** label (`Pathway_inference` / `Review_summary` over `In vitro` / `In vivo`).
- Blank fields: fill from the other side (酶, cofactor, text_section, accessions, …).
- `source_organism`: drop pronoun / salvage noise (`The enzyme`, `NEEDS_SALVAGE`, …).

Uncertainty stays visible for curator / rule QC (`fusion_flags`, side-by-side `fusion_*_main` / `fusion_*_re`).

## Pools (for Gold Standard construction)

| Pool | Meaning | Use |
|------|---------|-----|
| `aligned_span_trust` | Soft-aligned **and** usable `evidence_span` after fill | High-trust **candidate** pool (not auto-SSOT) |
| `aligned_span_conflict` | Both spans present and disagree | Manual span adjudication |
| `aligned_no_span` | Aligned but still no span | Span recovery / drop from gold |
| `singleton_review` | Exclusive to one extract | Priority stratified review |
| `main_only_pdf` | Outside re-extract queue | Unchanged until those PDFs are re-run |

**Correction vs naive wording:** soft-aligned count (~4869) ≠ trust pool. Only aligned rows with a usable span after fusion enter `aligned_span_trust` (~3.5k scale expected, not full 4869).

## Prompt / extractor follow-ups (not executed by this script)

1. Harden `evidence_type` with hard examples (e.g. purified-enzyme assay → `In vitro` only).
2. Post-filter organism noise (same rules as fusion cleaner).
3. CoT for redox: after `reaction_type`, force search for NADPH/NADH/FAD.

## Relation to curation layers

Fits between Raw Extraction (①) and Candidate Event (②):

```text
main extract ∪ re-extract  →  fused.candidate  →  chem dry-run / review queues
                                      ↓
                         (explicit --promote only)
                                      ↓
                                   SSOT
```

See also: `docs/pcypcatdb_curation_layers.md`, `docs/extraction_audit_status.md`.
