#!/usr/bin/env python3
"""MIBiG P450 genes in Streptomyces/Nocardia that already carry PubMed IDs.

Does not treat empty-substrate BGCs as Gold events. Writes a PMID queue for
the same abstract-triage → PDF → biosynthetic_event funnel.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "scripts"))

from harvest_biosynth_microbe import collect_reference_ids  # noqa: E402
from biosynth_microbe_panel import is_p450_gene_annotation  # noqa: E402

MIBIG = REPO / "data" / "mibig" / "mibig_json_4.0"
OUT = REPO / "output" / "np_biosynth" / "phase3"
GENERA = ("streptomyces", "nocardia")


def _tax_name(data: dict) -> str:
    tax = data.get("taxonomy") or {}
    if isinstance(tax, dict):
        return str(tax.get("name") or tax.get("genus") or "")
    return str(tax or "")


def main() -> None:
    if not MIBIG.is_dir():
        raise SystemExit(f"MIBiG JSON missing: {MIBIG}")
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    pmids: list[str] = []
    seen: set[str] = set()
    for path in sorted(MIBIG.glob("BGC*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        tax = _tax_name(data)
        low = tax.lower()
        if not any(g in low for g in GENERA):
            continue
        anns = (data.get("genes") or {}).get("annotations") or []
        p450s = []
        for a in anns:
            if not isinstance(a, dict):
                continue
            name = str(a.get("name") or "")
            prod = str(a.get("product") or a.get("function") or "")
            if is_p450_gene_annotation(name, prod):
                p450s.append(name or prod[:40])
        if not p450s:
            continue
        ids, dois = collect_reference_ids(data)
        if not ids:
            continue
        acc = str(data.get("accession") or path.stem)
        compound = ""
        for c in data.get("cluster", {}).get("compounds") or data.get("compounds") or []:
            if isinstance(c, dict) and c.get("compound"):
                compound = str(c.get("compound"))
                break
        genus = "streptomyces" if "streptomyces" in low else "nocardia"
        for pid in ids[:3]:
            rows.append(
                {
                    "pathway_id": f"mibig_{genus}",
                    "pmid": pid,
                    "doi": dois[0] if dois else "",
                    "bgc_id": acc,
                    "organism": tax,
                    "p450_genes": ";".join(p450s[:8]),
                    "compound": compound,
                    "title": f"{acc} {tax} {compound}".strip(),
                    "year": "",
                    "is_open_access": "",
                    "query": f"MIBiG {acc}",
                }
            )
            if pid not in seen:
                seen.add(pid)
                pmids.append(pid)
    hits = OUT / "mibig_strep_nocardia_hits.csv"
    with hits.open("w", encoding="utf-8-sig", newline="") as f:
        fields = [
            "pathway_id",
            "pmid",
            "doi",
            "bgc_id",
            "organism",
            "p450_genes",
            "compound",
            "title",
            "year",
            "is_open_access",
            "query",
        ]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    pmid_path = OUT / "mibig_strep_nocardia_pmids.txt"
    pmid_path.write_text("\n".join(pmids) + ("\n" if pmids else ""), encoding="utf-8")
    print(f"BGC-PMID rows {len(rows)} unique PMIDs {len(pmids)} → {pmid_path}")
    from collections import Counter

    print("genus rows", dict(Counter(r["pathway_id"] for r in rows)))


if __name__ == "__main__":
    main()
