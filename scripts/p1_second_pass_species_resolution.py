"""Second-pass species resolution for the candidates the first pass left open.

The first pass only accepted an organism when the paper's own wording
attributed the enzyme to it.  94 candidate rows across 43 papers stayed open
because the wording never matched the strict rules: the organism is named in
the abstract or the enzyme is described in a phrase the rules did not cover.

This pass reads the same local PDFs and resolves those rows by a wider set of
paper-internal signals, in this order:

  1. SYMBOL_GENUS_IN_PAPER   the enzyme symbol carries the conventional
                              genus prefix ("GmC4H14" -> Glycine, "CtBBEL22"
                              -> Catharanthus) and the paper names that genus.
  2. ABSTRACT_ORGANISM       the paper's own abstract names exactly one
                              organism and the enzyme symbol occurs in it.
  3. METHODS_ORGANISM        the paper's materials section states the organism
                              the enzyme was obtained from.

Every rule still requires the organism and the enzyme to be connected inside
one paper.  The vertebrate-enzyme guard from the first pass applies here too:
a human isoform is never owned by the plant whose extract was assayed.

No SQLite row is written by this script.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import sqlite3
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import p1_species_name_hygiene as hygiene
from p1_primary_source_species_resolution import (
    HOST_ONLY, is_vertebrate_enzyme, EXTRACT_SOURCE_CONTEXT, CONTRASTIVE,
    genus_prefix, normalise_species, strip_glyph_codes,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
PDF_ROOT = ROOT / "output/pdfs"
LIT = ROOT / "output/literature_from_pdf"
CACHE = ROOT / "work/p1_crossdb_species_resolution_20261122"
RESOLUTION = OUT / "P1_PRIMARY_SOURCE_SPECIES_RESOLUTION.tsv"
OUTPUT = OUT / "P1_SECOND_PASS_SPECIES_RESOLUTION.tsv"

# Conventional genus prefix -> genus name.  Only the prefixes that this
# literature actually uses are listed, and each is checked against the paper
# text before it is accepted.
#
# A prefix is never decisive on its own: the same two letters can belong to
# different genera across this literature ("Ct" is *Catharanthus* in the
# terpenoid-indole-alkaloid papers and *Corydalis tomentella* in the
# benzylisoquinoline papers).  The genus is therefore taken from the paper
# text, and the prefix is only used to narrow the candidates.
PREFIX_GENUS = {
    "Ai": ("Azadirachta",), "At": ("Arabidopsis",), "Bn": ("Brassica",),
    "Ca": ("Catharanthus",), "Cr": ("Crotalaria",),
    "Ct": ("Catharanthus", "Corydalis"),
    "Gm": ("Glycine",), "Gu": ("Glycyrrhiza",),
    "Ls": ("Lactuca",), "Md": ("Malus",), "Mt": ("Medicago",), "Nt": ("Nicotiana",),
    "Os": ("Oryza",), "Pa": ("Pavonia",), "Ps": ("Pisum",), "Pt": ("Populus",),
    "Rr": ("Rosa",), "Sa": ("Santalum",), "Sb": ("Sorghum",), "Sc": ("Scutellaria",),
    "Sg": ("Sarcandra",), "Sl": ("Solanum",), "So": ("Solanum",), "Sp": ("Spinacia",),
    "Sy": ("Synechococcus",), "Ta": ("Triticum",), "Tp": ("Tropaeolum",),
    "Zo": ("Zostera",), "Pg": ("Picea",), "Pm": ("Pinus",), "Ha": ("Helianthus",),
    "Gh": ("Gossypium",), "Dq": ("Dunaliella",), "Pc": ("Pichia",),
}

# Genus names used by this literature whose enzymes carry no genus prefix.
GENERIC_CLUES = {
    "Catharanthus": ("Catharanthus roseus",),
    "Sarcandra": ("Sarcandra glabra",),
    "Tropaeolum": ("Tropaeolum majus",),
    "Populus": ("Populus trichocarpa",),
    "Crotalaria": ("Crotalaria juncea",),
    "Pisum": ("Pisum sativum",),
    "Triticum": ("Triticum aestivum",),
    "Santalum": ("Santalum album",),
}

METHODS_CUE = re.compile(
    r"(?:obtained from|isolated from|derived from|purified from|cloned from|"
    r"amplified from|source organism|cell line|total RNA was prepared)", re.I)

# The organism may not be the recombinant host the enzyme was expressed in.
HOST_CUE = re.compile(
    r"(?:expressed in|cloned in|transformed into|introduced into|host strain|"
    r"host cell|expression host|produced in|purified from .*transformed)", re.I)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def paper_path(pmid: str) -> Path | None:
    candidate = LIT / f"{pmid}.md"
    if candidate.exists():
        return candidate
    for pdf in PDF_ROOT.rglob(f"{pmid}.pdf"):
        return pdf
    return None


def load_paper(pmid: str) -> str:
    path = paper_path(pmid)
    if path is None:
        return ""
    if path.suffix == ".pdf":
        try:
            import fitz
            with fitz.open(path) as doc:
                return strip_glyph_codes("\n".join(page.get_text() for page in doc))
        except Exception:
            return ""
    return strip_glyph_codes(path.read_text(encoding="utf-8", errors="replace"))


def abstract_of(text: str) -> str:
    """The first substantive block of the paper, up to the introduction."""
    body = re.sub(r"^#.*$", "", text, flags=re.M)
    body = re.sub(r"^>.*$", "", body, flags=re.M)
    body = re.sub(r"^##\s*第.*页.*$", "", body, flags=re.M)
    body = re.sub(r"^##.*$", "", body, flags=re.M)
    body = re.sub(r"\n{2,}", "\n", body)
    head = body[:4500]
    marker = re.search(r"\b(?:introduction|background)\b", head, re.I)
    if marker:
        head = head[:marker.start()]
    return head


def methods_of(text: str) -> str:
    match = re.search(
        r"(?:materials and methods|methods|experimental section|plant materials|"
        r"chemical and plant materials)\b", text, re.I)
    if not match:
        return ""
    return text[match.start(): match.start() + 6000]


def genus_in(text: str, genus: str) -> bool:
    return bool(re.search(rf"\b{re.escape(genus)}\b", text, re.I))


def resolve_by_symbol_prefix(enzyme: str, text: str,
                             vocabulary: set[str]) -> tuple[str, str, str] | None:
    """The symbol's conventional genus prefix, confirmed by the paper text.

    The prefix only narrows the candidate genera.  The genus is decided by
    the paper: when several genera share a prefix, only a genus the paper
    actually names can win, and the paper must name a species of it.
    """
    prefix = genus_prefix(enzyme)
    if not prefix:
        return None
    genera = PREFIX_GENUS.get(prefix)
    if not genera:
        return None
    for genus in genera:
        if not genus_in(text, genus):
            continue
        # The paper must name a species of that genus, not only the genus word.
        species = next((name for name in sorted(vocabulary)
                        if name.startswith(genus + " ") and genus_in(text, name)), None)
        if not species or not is_clean_binomial(species):
            continue
        return species, "SYMBOL_GENUS_IN_PAPER", genus
    return None


def resolve_by_abstract(enzyme: str, text: str,
                        vocabulary: set[str]) -> tuple[str, str, str] | None:
    """Exactly one organism in the abstract, with the enzyme named there."""
    head = abstract_of(text)
    if not head:
        return None
    names = [name for name in sorted(vocabulary)
             if re.search(rf"\b{re.escape(name)}\b", head)]
    names = [n for n in names if n.lower() not in HOST_ONLY]
    if len(names) != 1:
        return None
    species = names[0]
    if not is_clean_binomial(species):
        return None
    if not re.search(rf"\b{re.escape(enzyme)}\w*\b", head, re.I):
        return None
    if HOST_CUE.search(head):
        return None
    if EXTRACT_SOURCE_CONTEXT.search(head) and is_vertebrate_enzyme(enzyme):
        return None
    return species, "ABSTRACT_ORGANISM", ""


def resolve_by_methods(enzyme: str, text: str,
                       vocabulary: set[str]) -> tuple[str, str, str] | None:
    """The methods section states where the enzyme came from."""
    section = methods_of(text)
    if not section:
        return None
    names = [name for name in sorted(vocabulary)
             if re.search(rf"\b{re.escape(name)}\b", section)]
    names = [n for n in names if n.lower() not in HOST_ONLY]
    if not names:
        return None
    # The organism must sit in the same sentence as an "obtained from" cue.
    for sentence in re.split(r"(?<=[.;])\s+", section):
        if not METHODS_CUE.search(sentence):
            continue
        # The organism in this sentence is the host the enzyme was expressed
        # in, not the organism it came from.
        if HOST_CUE.search(sentence):
            continue
        for name in names:
            if not is_clean_binomial(name):
                continue
            if re.search(rf"\b{re.escape(name)}\b", sentence) and re.search(
                    rf"\b{re.escape(enzyme)}\w*\b", sentence, re.I):
                return name, "METHODS_ORGANISM", ""
    return None


def is_clean_binomial(name: str) -> bool:
    """A species name, not a fragment of running text."""
    parts = (name or "").split()
    if len(parts) != 2:
        return False
    genus, epithet = parts
    if not genus[:1].isupper() or not genus[1:].islower():
        return False
    if not re.match(r"^[a-z][a-z\-]{2,}$", epithet):
        return False
    # A genus that reads as an English word is a text fragment, not a genus.
    if genus.lower() in {"these", "herb", "arabidopsis", "using", "and", "the"}:
        return False
    return True


def main() -> None:
    taxonomy = json.loads(
        (CACHE / "ncbi_species_taxonomy_local.json").read_text(encoding="utf-8"))
    # The cache keeps every candidate string, including the ones NCBI rejected,
    # as a null value.  Only the accepted, taxid-bearing entries are real
    # species names and may be used as a vocabulary.
    vocabulary = {name for name, record in taxonomy.items()
                  if record and record.get("taxid")
                  and not record.get("rank_not_accepted")}
    print(f"accepted species vocabulary: {len(vocabulary)}", flush=True)

    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    dispositions = {r[0]: r[1] for r in conn.execute(
        "SELECT candidate_event_id, disposition FROM p1_candidate_disposition")}
    conn.close()

    with RESOLUTION.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    open_rows = [r for r in rows
                 if not r["primary_source_species"]
                 and dispositions.get(r["event_id"]) == "TAXONOMY_OR_IDENTITY_PENDING"]
    print(f"open candidate rows: {len(open_rows)}", flush=True)

    papers: dict[str, str] = {}
    results = []
    for row in open_rows:
        pmid = row["pmid"]
        if pmid not in papers:
            papers[pmid] = load_paper(pmid)
        text = papers[pmid]
        enzyme = row["enzyme"]
        if not text or not enzyme:
            continue
        if is_vertebrate_enzyme(enzyme):
            continue
        hit = (resolve_by_symbol_prefix(enzyme, text, vocabulary)
               or resolve_by_abstract(enzyme, text, vocabulary)
               or resolve_by_methods(enzyme, text, vocabulary))
        if not hit:
            continue
        species, evidence_class, detail = hit
        results.append({
            "event_id": row["event_id"],
            "candidate_id": row["candidate_id"],
            "pmid": pmid,
            "enzyme": enzyme,
            "substrate": row["substrate"],
            "product": row["product"],
            "primary_source_species": species,
            "evidence_class": evidence_class,
            "evidence_detail": detail,
            "external_label": row["uniprot_organisms"],
            "ncbi_scientific_name": row["ncbi_scientific_name"],
            "external_conflict": "YES" if row["uniprot_organisms"] and (
                species not in row["uniprot_organisms"]) else "",
        })

    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "event_id", "candidate_id", "pmid", "enzyme", "substrate", "product",
            "primary_source_species", "evidence_class", "evidence_detail",
            "external_label", "ncbi_scientific_name", "external_conflict"],
            delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(results)

    print(json.dumps({
        "scope": "P1_SECOND_PASS_SPECIES_RESOLUTION",
        "accessed_utc": datetime.now(timezone.utc).isoformat(),
        "open_rows": len(open_rows),
        "papers_read": len(papers),
        "resolved": len(results),
        "distinct_species": len({r["primary_source_species"] for r in results}),
        "evidence_class_counts": dict(Counter(r["evidence_class"] for r in results)),
        "output_sha256": sha256(OUTPUT),
        "rule": ("Secondary paper-internal signals only; the organism must be connected "
                 "to the enzyme inside the same paper. No SQLite row is written."),
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
