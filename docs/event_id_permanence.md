# Permanent event_id policy (PCYPCatDB)

## Rule

```
event_id  ≡  SSOT field「记录ID」
```

Examples already in SSOT: `PCYP_MERGE_000001`, …

| Situation | Action |
|-----------|--------|
| Extract evidence matches existing CYP–substrate–product–PMID | **Reuse** existing `记录ID` as `event_id`; attach new evidence row(s) |
| Truly new catalytic event | Assign next permanent ID **only at promotion** |
| Re-run PDF extract / chem QC / modular export | **Never renumber** existing IDs |

## Dedup key (pre-InChIKey)

Until both compounds have InChIKey:

```
PMID | normalized_enzyme | normalized_substrate_name | normalized_product_name
```

After chemical standardization, prefer:

```
PMID | enzyme_canonical | substrate_inchikey | product_inchikey [| reaction_class]
```

## Anti-pattern

```
16518 extract rows  →  16518 SSOT rows   ❌
```

Correct:

```
16518 evidence candidates
  → N unique events (match existing + new)
  → evidence.tsv rows hang off event_id
```

## Chemical dry-run (candidate denoising)

```bash
# offline-first (cache + SSOT + compound.tsv)
python scripts/chem_dryrun_funnel.py --offline-only

# then expand unresolved names via API cascade
python scripts/chem_dryrun_funnel.py --online
```

Outputs under `output/post_extract_dryrun/chem/`:

- `chem_funnel_summary.md` — candidate funnel
- `chem_candidates.tsv` — all name-level new candidates with reason codes / novelty
- `promotion_ready_candidates.tsv` — unique EventKey promotion-ready set
- `chem_funnel_report.json`

Does **not** write SSOT, change tiers, or run RXNMapper.

Permanent event_id policy: see `docs/event_id_permanence.md`.
