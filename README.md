# CYPCatDB literature extraction

Source snapshot of the CYPCatDB literature search, CrewAI extraction, and PDF claim-parsing pipeline described in Supplementary Note S1.

This repository contains code only. Frozen reaction records, PDFs, SQLite databases, and API keys are not included.

## What is in this snapshot

| File | Role |
| --- | --- |
| `literature_search_strategy.py` | Europe PMC and PubMed query construction and title/abstract filters |
| `p450_data_crew.py` | Sequential CrewAI roles: cache miner, literature extractor, QC |
| `pdf_corpus_extract.py` | Per-paper PDF-to-JSON extraction |
| `claim_extract.py` | Sentence-level enzyme–substrate–product claims |
| `plant_p450_scope.py` | Plant CYP scope rules used by the crew |

Default crew behaviour: `P450_LIT_EXTRACT_SOURCE=snippet_pmids` and `P450_CREW_MERGE_DB_CACHE=0`. QC then uses only the literature table and does not add PMIDs or reaction rows. Cache merge, when enabled, prefers literature rows and labels cache-derived evidence.

## Setup

Python 3.10–3.13 (CrewAI does not support 3.14).

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
cp .env.example .env
```

Put an OpenAI-compatible key in `.env`. Do not commit `.env`.

## Corresponding database freeze

The manuscript tables use the R10.1 freeze (2,894 source records; 911 unique PMIDs; literature cutoff 1 August 2026). That data package is distributed separately from this code.

## License

MIT. See `LICENSE`.
