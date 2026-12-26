#!/usr/bin/env python3
"""Sniper mode: foundational PMIDs for classic NP P450s.

Writes output/np_biosynth/sniper/ and feeds extract_phase2_biosynthetic_events.py.
Drop closed-access PDFs as {pmid}.pdf into:
  output/np_biosynth/sniper/pdfs/
  or output/np_biosynth/phase2/pdfs/
"""

from __future__ import annotations

import csv
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "output" / "np_biosynth" / "sniper"
PDF = OUT / "pdfs"
DROP_ALSO = (
    REPO / "output" / "pdfs",
    REPO / "output" / "np_biosynth" / "phase2" / "pdfs",
    REPO / "output" / "np_biosynth" / "phase3" / "pdfs",
    REPO / "output" / "np_biosynth" / "sniper" / "pdfs",
    Path.home() / "Downloads",
)

# enzyme, pmid, pmcid, note
TARGETS = [
    ("OrdA", "9835571", "PMC90931", "Yu 1998 AEM; yeast feeding OMST→AFB1; CYP64"),
    ("Ord1", "9143099", "PMC168459", "Prieto & Woloshuk 1997 AEM; A. flavus ord1 OMST→AF"),
    ("OrdA", "11996570", "", "Udwary/Townsend 2002 JACS; HOMST intermediate; ACS — drop PDF"),
    ("AvnA", "9097431", "PMC168428", "Yu 1997 AEM; averantin→5'-hydroxyaverantin/averufin; CYP60A1"),
    ("VerA", "32887494", "PMC7503927", "2020 IJMS; HAMA→DMST feeding; OA"),
    ("CypA", "15528514", "PMC525170", "Ehrlich 2004; cypA required for G-group aflatoxins"),
    ("Pyr3/Pyr9", "21224862", "", "Hu 2011 J Antibiot; Ppb3/Ppb4 bioconversion — Nature/Springer"),
    ("CloA", "16538694", "", "Haarmann 2006 ChemBioChem; cloA disruption + lysergic acid feeding"),
    ("TtnD", "20426415", "PMC2876980", "TtnD/TtnF tautomycetin; ACS — drop PDF"),
    ("BcmC/BcmD", "29053243", "PMC5760335", "Bicyclomycin pathway 2018 Biochem; ACS — drop PDF"),
    ("Bcm", "31882990", "PMC6934819", "S. cinnamoneus bicyclomycin genetic/biochemical; OA backup"),
]

# Plant classic characterization papers (Taxol / MIA). Do not mix into fungal sniper/.
PLANT_TARGETS = [
    ("CYP725A1", "11171980", "PMC29286", "Schoendorf 2001 PNAS; taxane 10β-hydroxylase; taxadienyl acetate"),
    ("CYP725A2", "11707604", "PMC61086", "Jennewein 2001 PNAS; taxane 13α-hydroxylase; taxadien-5α-ol"),
    ("CYP725A3", "12729625", "", "Jennewein 2003 ABB; taxoid 14β-hydroxylase"),
    ("CYP725A", "15157877", "", "Chau 2004 Chem Biol; taxoid 7β-hydroxylase; taxusin; Elsevier — drop PDF"),
    ("CYP725A", "15178487", "", "Chau & Croteau 2004 ABB; taxoid 2α-hydroxylase; Elsevier — drop PDF"),
    ("CYP71D12", "10481044", "", "Schröder 1999 FEBS; tabersonine 16-hydroxylase; Wiley — drop PDF"),
    ("CYP72A1", "11135113", "", "Irmler 2000 Plant J; CYP72A1 = secologanin synthase"),
    ("CYP76B6", "11718718", "", "Collu 2001 FEBS; CYP76B6 = geraniol 10-hydroxylase; Wiley — drop PDF"),
    ("CYP71D351", "24108213", "PMC3850188", "Besseau 2013 Plant Physiol; T16H1/T16H2 CYP71D12/CYP71D351"),
    ("CYP72A224", "24103035", "", "Salim 2013 Plant J; 7-deoxyloganic acid 7-hydroxylase; Wiley — drop PDF"),
]


_PATH_ID = {
    "OrdA": "aflatoxin",
    "Ord1": "aflatoxin",
    "AvnA": "aflatoxin",
    "VerA": "aflatoxin",
    "CypA": "aflatoxin",
    "Pyr3/Pyr9": "meroterpenoid",
    "CloA": "ergot",
    "TtnD": "polyketide",
    "BcmC/BcmD": "polyketide",
    "Bcm": "polyketide",
    "CYP725A1": "taxol",
    "CYP725A2": "taxol",
    "CYP725A3": "taxol",
    "CYP725A": "taxol",
    "CYP71D12": "mia_vinblastine",
    "CYP72A1": "mia_vinblastine",
    "CYP76B6": "mia_vinblastine",
    "CYP71D351": "mia_vinblastine",
    "CYP72A224": "mia_vinblastine",
}


def _write_catalog(out: Path, targets: list[tuple[str, str, str, str]]) -> None:
    pdf = out / "pdfs"
    out.mkdir(parents=True, exist_ok=True)
    pdf.mkdir(parents=True, exist_ok=True)
    catalog = out / "foundational_pmids.csv"
    with catalog.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["pathway_id", "enzyme", "pmid", "pmcid", "note", "pdf_present"],
        )
        w.writeheader()
        keep = []
        triage = []
        for enzyme, pmid, pmc, note in targets:
            dest = pdf / f"{pmid}.pdf"
            if not dest.is_file():
                for folder in DROP_ALSO:
                    src = folder / f"{pmid}.pdf"
                    if src.is_file():
                        shutil.copy2(src, dest)
                        break
            present = dest.is_file()
            path_id = _PATH_ID.get(enzyme, "sniper")
            w.writerow(
                {
                    "pathway_id": path_id,
                    "enzyme": enzyme,
                    "pmid": pmid,
                    "pmcid": pmc,
                    "note": note,
                    "pdf_present": "Y" if present else "N",
                }
            )
            keep.append(pmid)
            triage.append(
                {
                    "pathway_id": path_id,
                    "pmid": pmid,
                    "doi": "",
                    "title": note,
                    "year": "",
                    "is_open_access": "Y" if present else "",
                    "decision": "KEEP",
                    "reason": "sniper_foundational",
                    "abstract_chars": "0",
                }
            )
    (out / "triage_keep_pmids.txt").write_text("\n".join(keep) + "\n", encoding="utf-8")
    with (out / "triage.csv").open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "pathway_id",
                "pmid",
                "doi",
                "title",
                "year",
                "is_open_access",
                "decision",
                "reason",
                "abstract_chars",
            ],
        )
        w.writeheader()
        w.writerows(triage)
    missing = [p for p in keep if not (pdf / f"{p}.pdf").is_file()]
    print(f"catalog {catalog}")
    print(f"PDFs present {len(keep) - len(missing)}/{len(keep)}")
    if missing:
        print("NEED_PDF " + " ".join(missing))


def main() -> None:
    mode = (sys.argv[1] if len(sys.argv) > 1 else "fungal").strip().lower()
    if mode in {"plant", "taxol", "mia"}:
        _write_catalog(REPO / "output" / "np_biosynth" / "sniper_plant", PLANT_TARGETS)
    elif mode in {"fungal", "microbe"}:
        _write_catalog(OUT, TARGETS)
    elif mode in {"all", "both"}:
        _write_catalog(OUT, TARGETS)
        _write_catalog(REPO / "output" / "np_biosynth" / "sniper_plant", PLANT_TARGETS)
    else:
        raise SystemExit("usage: sniper_prepare.py [fungal|plant|all]")


if __name__ == "__main__":
    main()
