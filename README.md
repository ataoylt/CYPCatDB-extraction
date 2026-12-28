# CYPCatDB literature extraction

Source snapshot of the CYPCatDB literature search, CrewAI extraction, and PDF claim-parsing pipeline described in Supplementary Note S1.

This repository contains literature-extraction code and the PRED3 T1/T2/T3 training package (`model/`). Frozen SQLite databases, PDFs, trained weights, and API keys are not included.

## What is in this snapshot

| File | Role |
| --- | --- |
| `literature_search_strategy.py` | Europe PMC and PubMed query construction and title/abstract filters |
| `p450_data_crew.py` | Sequential CrewAI roles: cache miner, literature extractor, QC |
| `pdf_corpus_extract.py` | Per-paper PDF-to-JSON extraction |
| `claim_extract.py` | Sentence-level enzyme–substrate–product claims |
| `plant_p450_scope.py` | Plant CYP scope rules used by the crew |

Default crew behaviour: `P450_LIT_EXTRACT_SOURCE=snippet_pmids` and `P450_CREW_MERGE_DB_CACHE=0`. QC then uses only the literature table and does not add PMIDs or reaction rows. Cache merge, when enabled, prefers literature rows and labels cache-derived evidence.

## Models (`model/`)

The `model/` directory is the 26 December 2026 PRED3 server package (T1 reaction sites, T2 CYP family, T3 reaction type). It includes source, frozen input tables, ESM-2 embeddings (400 sequences × 480 dimensions), locked splits, and the 26 December 2026 T1/T2/T3 checkpoints under `model/results/`. Manuscript figure archives and `PRED3_results.tar.gz` are not included.

```bash
cd model
pip install -r requirements.txt
bash run.sh
```

Training is intended for the lab GPU machines, not a laptop.

## Setup

Python 3.10–3.13 (CrewAI does not support 3.14).

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
cp .env.example .env
```

Put an OpenAI-compatible key in `.env`. Do not commit `.env`.

## Source literature (`literature/`)

`literature/CYPCatDB_source_literature.xlsx` has one row per unique PMID (911), including **title**, authors, DOI, journal, publisher, year, and bibliographic identifiers. Fifteen source records without a PMID are listed on a separate sheet.

## Database access

The manuscript tables use the CYPCatDB database (2,894 source records; 911 unique PMIDs; literature cutoff 1 August 2026). [Download the database and bibliography](https://cypcatdb.biomedagent.top/downloads/).

## License

MIT. See `LICENSE`.

## Genome annotation and candidate retrieval

[Plant proteome screening and Figure S3 data](genome_annotation/) include the archived hits, 23,662 distinct candidate sequences, linkage tables and masked evaluation code. Candidate links are provisional.
