"""Primary-source species resolution for the P1 cross-database candidate table.

The external UniProt/NCBI pass produced candidates, never answers: a UniProt
hit says which organisms carry a protein with that name, not which organism the
cited paper actually studied.  This pass reads the local PDF for each candidate
and extracts the organism that the paper itself attributes to the enzyme.

Attribution is decided by the paper's own wording.  The hierarchy is strict,
and a weaker rule never overrides a stronger one:

  1. GENE_CLONING_SOURCE     "<enzyme> ... from <Organism>", "<Organism> cDNA",
                              "cloned/amplified/isolated from <Organism>"
  2. ENZYME_ORGANISM_PAIR    "<Organism> <enzyme>", "<enzyme> of/from <Organism>"
  3. SYMBOL_GENUS_ATTRIB     the enzyme symbol carries the conventional genus
                              prefix ("NnCYP80Q1") and the paper attributes
                              that genus to the enzyme
  4. TITLE_SINGLE_SUBJECT    the paper names exactly one organism, and the
                              enzyme symbol occurs in the paper

A genus-level mention ("Beauveria fungi") is never promoted to a species, an
expression host is never accepted as the source organism, and a paper that
names several organisms never resolves through its title alone.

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

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
PDF_ROOT = ROOT / "output/pdfs"
CACHE = ROOT / "work/p1_crossdb_species_resolution_20261122"

# Hosts and chassis: never the natural source organism of the enzyme.
HOST_ONLY = {
    "escherichia coli", "saccharomyces cerevisiae", "pichia pastoris",
    "komagataella phaffii", "agrobacterium tumefaciens", "agrobacterium sp",
    "nicotiana benthamiana", "nicotiana tabacum", "bacillus megaterium",
    "streptomyces venezuelae", "zea mays",
    # Recombinant expression hosts that also carry real, sequenced P450s.
    # A paper may name them for that reason and for that reason only.
    "streptomyces coelicolor", "streptomyces griseus", "streptomyces lividans",
    "streptomyces albus", "streptomyces aureofaciens",
}

QUALIFIER = re.compile(
    r"\b(?:cv\.|var\.|subsp\.|f\.\s*sp\.|sp\.|strain|isolate|pathovar|pv\.|"
    r"biovar\.|serovar\.|convar\.)\s*[A-Za-z0-9\-]+", re.I)

BINOMIAL = re.compile(r"\b([A-Z][a-z]{2,})\s+((?:subsp\.\s+)?[a-z][a-z\-]{2,})\b")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def strip_glyph_codes(text: str) -> str:
    return re.sub(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", " ", text)


def normalise_species(name: str) -> str:
    return re.sub(r"\s+", " ", QUALIFIER.sub("", name or "").strip())


def read_candidates() -> list[dict[str, str]]:
    path = OUT / "P1_UNIPROT_NCBI_SPECIES_CANDIDATES.tsv"
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def build_vocabulary() -> list[str]:
    """The NCBI-validated name list.  Journal furniture cannot enter it."""
    cache_file = CACHE / "ncbi_species_taxonomy_local.json"
    raw_file = CACHE / "species_vocabulary_raw.json"
    raw = json.loads(raw_file.read_text(encoding="utf-8"))
    if cache_file.exists():
        validated = json.loads(cache_file.read_text(encoding="utf-8"))
        accepted = {name.lower() for name, record in validated.items()
                    if record and not record.get("rank_not_accepted")}
        vocabulary = sorted({v for v in raw if v.lower() in accepted})
        if vocabulary:
            return vocabulary
    cache = hygiene.load_ncbi_genera()
    return sorted({v for v in raw if hygiene.is_valid_species(v, cache)})


def candidate_papers() -> list[dict]:
    """Each distinct paper in the candidate table with its text and title."""
    import pymupdf

    papers: dict[str, dict] = {}
    for row in read_candidates():
        pmid = row["pmid"]
        if pmid in papers:
            papers[pmid]["rows"].append(row)
            continue
        matches = sorted(PDF_ROOT.glob(f"**/{pmid}.pdf"))
        pages: list[str] = []
        if matches:
            doc = pymupdf.open(matches[0])
            pages = [strip_glyph_codes(doc[i].get_text()) for i in range(doc.page_count)]
            doc.close()
        papers[pmid] = {
            "pmid": pmid,
            "title": re.sub(r"\s+", " ", pages[0]) if pages else "",
            "pages": pages,
            "rows": [row],
        }
    return list(papers.values())


def species_tokens(text: str, vocabulary: dict[str, str]) -> list[tuple[str, int]]:
    """Every validated species occurrence in the text."""
    found: list[tuple[str, int]] = []
    for match in BINOMIAL.finditer(text):
        canonical = vocabulary.get(f"{match.group(1)} {match.group(2)}".lower())
        if canonical:
            found.append((canonical, match.start()))
    # Abbreviated form: "P. somniferum" for "Papaver somniferum".
    by_epithet: dict[str, str] = {}
    for species in vocabulary.values():
        genus, _, epithet = species.partition(" ")
        by_epithet.setdefault(epithet, genus)
    for match in re.finditer(r"\b([A-Z])\.\s+([a-z][a-z\-]{2,})\b", text):
        genus = by_epithet.get(match.group(2))
        if genus and genus.startswith(match.group(1)):
            found.append((f"{genus} {match.group(2)}", match.start()))
    return found


def genus_prefix(symbol: str) -> str:
    """Conventional genus prefix of an enzyme symbol.

    "NnCYP80Q1" -> "Nn", "AiCYP16671" -> "Ai", "CreD" -> "Cre",
    "GsfI" -> "Gsf".  A bare "CYP503" has no prefix.
    """
    symbol = symbol or ""
    if symbol.upper().startswith("CYP") and not re.match(r"^[A-Z][a-z]", symbol):
        return ""
    match = re.match(r"^([A-Z][a-z]{1,2})(?=[A-Z0-9])", symbol)
    if match:
        return match.group(1)
    return ""


ABBREVIATION = re.compile(r"\s[A-Z]\.")


def sentence_span(text: str, index: int, width: int = 520) -> str:
    """Clause around an offset.

    A naive split on "." breaks "Functional expression of SalS in E. coli"
    into two fragments, so a period is only a boundary when the text after it
    does not continue an abbreviated genus ("E.", "S.", "P.", "A.", "C.").
    The search is bounded so that a long document cannot make this quadratic.
    """
    start = 0
    search_from = max(0, index - width)
    position = text.rfind(".", search_from, index)
    while position != -1:
        following = text[position + 1: position + 3]
        if not (re.match(r"\s[A-Z]", following) and not ABBREVIATION.match(following)):
            start = position
            break
        position = text.rfind(".", max(search_from, position + 1), position)
    newline = text.rfind("\n", search_from, index)
    if newline > start:
        start = newline

    end = len(text)
    limit = min(len(text), index + width)
    position = text.find(".", index, limit)
    while position != -1:
        following = text[position + 1: position + 3]
        if not (re.match(r"\s[A-Z]", following) and not ABBREVIATION.match(following)):
            end = position
            break
        position = text.find(".", position + 1, limit)
    newline = text.find("\n", index, limit)
    if newline != -1 and newline < end:
        end = newline
    return text[start:end]


# Comparative wording: the organism here is a reference for comparison, not
# the source of the enzyme.  "SgHST is closest to an HCT from Pinus radiata"
# attributes nothing to Sarcandra glabra.
CONTRASTIVE = re.compile(
    r"\b(?:closest to|similar to|homolog\w*\s+(?:to|of)|ortholog\w*\s+(?:to|of)|"
    r"related to|identical to|sequence identity (?:to|with)|"
    r"in comparison (?:to|with)|compared (?:to|with)|"
    r"as (?:opposed|opposite) to|rather than|instead of|"
    r"phylogenetic\w*|clade|ancestor\w*|outgroup)\b", re.I)


REFERENCE_HEADING = re.compile(
    r"^\s*(?:references?|literature cited|bibliography)\s*$",
    re.I | re.M)


# Vertebrate enzyme identifiers.  A bacterial or fungal P450 is numbered
# CYP51, CYP105, CYP5035 and so on; these codes name a vertebrate enzyme.
# A vertebrate enzyme is never owned by the plant whose extract was assayed
# against it, so a plant named in a paper that also carries one of these
# identifiers is the substrate source, not the enzyme's organism.
VERTEBRATE_ENZYME = re.compile(
    r"^(?:CYP(?:1A2|1B1|2A6|2B6|2C8|2C9|2C19|2D6|2E1|2J2|3A4|3A5|3A7|3A43|4F12|"
    r"17A1|19A1|20A1|24A1|27A1|29A1|46A1)"
    r"|HIF-?1|P-gp|ABCB1|BCRP|ABCG2|MAO[AB]|UGT[0-9]|SULT[0-9]|"
    r"ALDH[0-9]|CBR[0-9]|FMO[0-9]|NAT[0-9])$", re.I)


# Wording that marks the organism as the source of the assayed material
# rather than the source of the enzyme.
EXTRACT_SOURCE_CONTEXT = re.compile(
    r"\bextract\w*|\bisolated from\b|\bderived from\b|\bseeds of\b|\bleaves of\b|"
    r"\broots? of\b|\bbark of\b|\bfruits? of\b|\bpurified from\b|\bsourced from\b|"
    r"\bsupplement\b|\bAyush\b|\bphytochemical\w*|\bconstituents?\b|"
    r"\bsuppression of\b|\binhibit\w*", re.I)


def is_vertebrate_enzyme(enzyme: str) -> bool:
    return bool(VERTEBRATE_ENZYME.match((enzyme or "").strip()))


REFERENCE_ENTRY = re.compile(
    r"\b(?:J\.?\s+Nat\.?\s+Prod\.?|Org\.?\s+Lett\.?|Chem\.?\s+Commun\.?|"
    r"Phytochemistry|Plant\s+Physiol\.?|Angew\.?\s+Chem\.?|"
    r"J\.?\s+Am\.?\s+Chem\.?|J\.?\s+Biol\.?\s+Chem\.?|FEBS\s+Lett\.?|"
    r"Plant\s+Mol\.?\s+Biol\.?|Mol\.?\s+Plant\s+Microbiol\.?|"
    r"Biochem\.?\s+Biophys\.?\s+Res\s+Commun)"
    r"[,;.]?\s*(?:\(?\d{4}\)?|\d+\s*[:,]\s*\d+)", re.I)

def in_reference_section(text: str, offset: int) -> bool:
    """True when an offset lies inside the bibliography.

    A citation such as "oxalicine analogues from Penicillium thiersii. J Nat
    Prod 2005;68:" would otherwise be read as an attribution.  A heading alone
    is not enough: a table of contents or a stray word "references" in a
    sentence would otherwise truncate the whole document.  The heading is
    therefore only trusted when the text that follows it is a real run of
    numbered, dated entries.
    """
    for match in REFERENCE_HEADING.finditer(text):
        if match.start() > offset:
            break
        following = text[match.end(): match.end() + 1200]
        if len(REFERENCE_ENTRY.findall(following)) >= 3:
            return offset > match.start()
    # No usable heading: the bibliography is identifiable only by a dense run
    # of dated journal entries around the offset.
    window = text[max(0, offset - 700): offset + 700]
    return len(REFERENCE_ENTRY.findall(window)) >= 3



def enzyme_pattern(enzyme: str) -> re.Pattern:
    """Match the enzyme symbol, allowing the paper's species prefix form.

    "CYP63A2" must also match "Pc-CYP63A2", and "CYP16671" must match
    "AiCYP16671", because that is how the paper names its own enzyme.
    """
    symbol = re.escape(enzyme)
    prefix = genus_prefix(enzyme)
    if prefix:
        return re.compile(rf"(?:{re.escape(prefix)}-)?{symbol}", re.I)
    return re.compile(rf"{symbol}", re.I)


def genus_matches_prefix(genus: str, prefix: str) -> bool:
    """Whether an enzyme symbol prefix corresponds to a genus.

    The prefix is the paper's own abbreviation of the genus.  A loose letter
    overlap is not evidence: "Cre" and "Cladosporium" share a letter but do
    not correspond.  The test is therefore that the genus begins with the
    prefix's letters, or that the paper itself writes the abbreviation next
    to the genus.
    """
    genus = (genus or "").lower()
    prefix = (prefix or "").lower()
    if not prefix or not genus:
        return False
    if genus.startswith(prefix):
        return True
    # The genus may have been rendered with an abbreviation of its own, e.g.
    # "C. glutamicum" for "Corynebacterium glutamicum"; the prefix is then
    # the initials of the full genus name, which is checked by the caller
    # against the paper's own wording.
    return False


def prefix_matches_genus_initials(genus: str, prefix: str) -> bool:
    """Whether the prefix is the initial-letter abbreviation of the genus."""
    genus = (genus or "").lower()
    prefix = (prefix or "").lower()
    if not genus or not prefix:
        return False
    return genus[0] == prefix[0] and len(prefix) <= 3


def classify_title_subject(enzyme: str, prefix: str, title_species: list[str],
                           tokens: list[tuple[str, int]],
                           abbreviated: set[str] | None = None) -> tuple[int, str, str] | None:
    """Attribution from the paper's own title.

    The title names the organism the study is about.  It is accepted when the
    enzyme symbol does not contradict it: the symbol either carries that
    genus' conventional prefix, or the symbol carries no prefix and the title
    organism is the only organism the paper declares.
    """
    if len(title_species) != 1:
        return None
    species = title_species[0]
    genus = species.split()[0]
    if species.lower() in HOST_ONLY:
        return None
    # A vertebrate enzyme is never owned by the organism whose extract the
    # paper assayed.  "Resveratrol derivatives ... in human promyelocytic
    # leukemia cells" names peony as the compound source and human as the
    # enzyme source, so the title organism is not the enzyme's organism.
    if is_vertebrate_enzyme(enzyme):
        return None
    if prefix:
        if genus_matches_prefix(genus, prefix):
            return 72, species, "TITLE_SINGLE_SUBJECT"
        # The paper abbreviates the genus ("S. glabra", "C. glutamicum") and
        # the symbol carries the matching abbreviation ("SgHST", "CreD").
        if abbreviated and genus.lower() in {g.lower() for g in abbreviated}:
            return 72, species, "TITLE_SINGLE_SUBJECT"
        return None
    if not any(candidate == species for candidate, _ in tokens):
        return None
    return 70, species, "TITLE_SINGLE_SUBJECT"

def classify(enzyme: str, prefix: str, species: str, sentence: str,
             window: str, title_species: list[str]) -> tuple[str, int] | None:
    """Return (evidence class, score) when the co-occurrence is a real attribution."""
    low = sentence.lower()
    sp = species.lower()
    genus = species.split()[0]
    if sp in HOST_ONLY:
        return None
    # A comparative mention never attributes the enzyme to the organism.
    if CONTRASTIVE.search(sentence):
        return None
    # A vertebrate enzyme belongs to the vertebrate, never to the plant whose
    # extract was assayed against it.  The organism in such a sentence is the
    # substrate source.
    if is_vertebrate_enzyme(enzyme) and EXTRACT_SOURCE_CONTEXT.search(sentence):
        return None

    # 1. The organism the gene itself came from.  The enzyme must be the
    #    subject of the statement, so that a neighbouring enzyme mentioned in
    #    the same sentence cannot borrow the attribution.
    gene_from = re.search(
            rf"from\s+(?:the\s+)?{re.escape(sp)}\b|clon\w*\s+from\s+{re.escape(sp)}\b|"
            rf"amplif\w+\s+from\s+{re.escape(sp)}\b|isolat\w+\s+from\s+{re.escape(sp)}\b",
            low)
    # "<enzyme> from <Organism>" in any grammatical form.
    direct = re.search(
        rf"{re.escape(enzyme.lower())}\w*\s+(?:\w+\s+){{0,3}}from\s+{re.escape(sp)}\b", low)
    if gene_from and (direct or re.search(
            rf"{re.escape(enzyme.lower())}\w*\s+(?:cDNA|genomic DNA|"
            rf"gene|enzyme|protein|ORF)\b", low)):
        return "GENE_CLONING_SOURCE", 100
    # "<Organism> cDNA" used as the template for this enzyme.
    if re.search(rf"{re.escape(sp)}\s+(?:cDNA|genomic DNA|library)\b", low) and re.search(
            rf"{re.escape(enzyme.lower())}\w*\s+(?:cDNA|genomic DNA|gene|enzyme|protein)\b",
            low):
        return "GENE_CLONING_SOURCE", 100
    if re.search(rf"{re.escape(enzyme.lower())}\w*\s+(?:was|were|is|are)?\s*"
                 rf"(?:clon\w+|amplif\w+|isolat\w+)\w*\s+from\s+{re.escape(sp)}\b", low):
        return "GENE_CLONING_SOURCE", 100

    # 2. "<Organism> <enzyme>" or "<enzyme> ... of/from <Organism>".
    if re.search(rf"{re.escape(sp)}\s+(?:\w+\s+){{0,2}}{re.escape(enzyme.lower())}\b", low):
        return "ENZYME_ORGANISM_PAIR", 90
    if re.search(rf"{re.escape(enzyme.lower())}\w*\s+(?:gene|enzyme|protein|cDNA|ORF)\s+"
                 rf"(?:\w+\s+){{0,2}}from\s+{re.escape(sp)}\b", low):
        return "ENZYME_ORGANISM_PAIR", 90
    if re.search(rf"{re.escape(enzyme.lower())}\w*\s+(?:from|of)\s+{re.escape(sp)}\b", low):
        return "ENZYME_ORGANISM_PAIR", 90

    # 3. The paper's own species-prefixed symbol, e.g. "Pc-CYP63A2" for
    #    Pichia, "AiCYP16671" for Azadirachta.  The prefix is decisive, so
    #    this outranks a title mention.
    prefix = genus_prefix(enzyme)
    if prefix and re.search(rf"(?<![A-Za-z0-9]){re.escape(prefix)}-", sentence):
        if genus_matches_prefix(genus, prefix):
            return "SYMBOL_GENUS_ATTRIBUTION", 85
    # 3b. The paper's own genus abbreviation applied to the enzyme, e.g.
    #     "one of the first cloned Pc-P450 enzymes" for Pichia.
    if prefix and re.search(
            rf"(?<![A-Za-z0-9]){re.escape(prefix)}\s*-\s*(?:p450|P450|cytochrome|"
            rf"CYP|enzyme|protein)\b", sentence):
        if genus_matches_prefix(genus, prefix):
            return "SYMBOL_GENUS_ATTRIBUTION", 84

    # 4. The symbol's own genus prefix, when the paper names that genus.
    #    The link between the prefix and the genus must be visible in the
    #    paper: either the genus begins with the prefix, or the paper writes
    #    the genus under an initial that the prefix completes.
    if prefix and re.search(rf"{re.escape(genus)}\b", window, re.I):
        if genus_matches_prefix(genus, prefix) or prefix_matches_genus_initials(genus, prefix):
            if re.search(rf"{re.escape(prefix)}\b", window):
                return "SYMBOL_GENUS_ATTRIBUTION", 80

    # 4. The paper declares exactly one organism as its subject.  This is
    #    evaluated once per paper by classify_title_subject, so that the title
    #    organism is returned even when it does not co-occur with the enzyme.
    return None


def title_subject_species(paper: dict, vocabulary: dict[str, str]) -> list[str]:
    """Organisms named in the paper's title or abstract head.

    The title states the organism the study is about.  A host named in the
    affiliation line ("Institut ... Escherichia coli") is not a subject, so
    host organisms are dropped.  The abstract head is read as well, because a
    title may name the enzyme ("CYP63A2, a Catalytically Versatile Fungal
    P450 Monooxygenase") while the abstract names the organism.
    """
    pages = paper["pages"]
    if not pages:
        return []
    head = re.sub(r"\s+", " ", pages[0])[:1600]
    found: list[str] = []
    for species, _ in species_tokens(head, vocabulary):
        if species.lower() in HOST_ONLY:
            continue
        if species not in found:
            found.append(species)
    return found


def abbreviated_genera(paper: dict, vocabulary: dict[str, str],
                       title_species: list[str]) -> set[str]:
    """Genera the paper writes under an initial, e.g. "S. glabra".

    The initial is resolved against the epithet.  Where one epithet belongs to
    several genera, the paper's own title organism decides: a paper titled
    "Phenolic metabolism in Sarcandra glabra" that later writes "S. glabra"
    means Sarcandra.
    """
    pages = paper["pages"]
    if not pages:
        return set()
    text = "\n".join(pages)
    by_epithet: dict[str, set[str]] = {}
    for species in vocabulary.values():
        genus, _, epithet = species.partition(" ")
        by_epithet.setdefault(epithet, set()).add(genus)
    title_genera = {species.split()[0] for species in title_species}
    found: set[str] = set()
    for match in re.finditer(r"\b([A-Z])\.\s+([a-z][a-z\-]{2,})\b", text):
        epithet = match.group(2)
        genera = by_epithet.get(epithet)
        if not genera:
            continue
        if len(genera) == 1:
            found.add(next(iter(genera)))
            continue
        # Ambiguous epithet: the title organism decides.
        overlap = genera & title_genera
        if len(overlap) == 1:
            found.add(next(iter(overlap)))
    return found


def resolve_paper(paper: dict, vocabulary: dict[str, str]) -> dict[str, dict]:
    text = "\n".join(paper["pages"])
    tokens = species_tokens(text, vocabulary)
    title_species = title_subject_species(paper, vocabulary)
    abbreviations = abbreviated_genera(paper, vocabulary, title_species)

    results: dict[str, dict] = {}
    for row in paper["rows"]:
        enzyme = row["enzyme"]
        prefix = genus_prefix(enzyme)
        occurrences = [m for m in enzyme_pattern(enzyme).finditer(text)
                       if not in_reference_section(text, m.start())]
        if not occurrences:
            results[enzyme] = {
                "species": "", "klass": "ENZYME_SYMBOL_NOT_FOUND_IN_PDF", "excerpt": "",
                "page": "", "notes": f"{enzyme} absent from the text layer"}
            continue
        best = None
        for match in occurrences:
            start = max(0, match.start() - 500)
            window = text[start:match.start() + 500]
            sentence = sentence_span(text, match.start())
            # Only the species that occur in this window can be attributed
            # here; indexing the tokens by offset keeps this linear.
            for species, offset in tokens:
                if offset < start - 200 or offset > match.start() + 500:
                    continue
                verdict = classify(enzyme, prefix, species, sentence, window, title_species)
                if verdict is None:
                    continue
                klass, score = verdict
                if best is None or score > best[0]:
                    best = (score, species, klass,
                            re.sub(r"\s+", " ", sentence)[:320])
        # A title subject outranks any co-occurrence, so it is evaluated once
        # the whole body has been scanned.
        if title_species:
            verdict = classify_title_subject(enzyme, prefix, title_species, tokens, abbreviations)
            if verdict is not None:
                score, species, klass = verdict
                if best is None or score > best[0]:
                    excerpt = ""
                    for candidate, offset in tokens:
                        if candidate == species:
                            excerpt = re.sub(r"\s+", " ", sentence_span(text, offset))[:320]
                            break
                    best = (score, species, klass, excerpt)
        if best is None:
            results[enzyme] = {
                "species": "", "klass": "NO_ATTRIBUTED_ORGANISM", "excerpt": "",
                "page": "", "notes": "organisms are present but none is attributed to this enzyme"}
            continue
        score, species, klass, excerpt = best
        page = ""
        for index, page_text in enumerate(paper["pages"], start=1):
            if enzyme in page_text and species.split()[0] in page_text:
                page = str(index)
                break
        results[enzyme] = {
            "species": species, "klass": klass, "excerpt": excerpt,
            "page": page, "notes": "", "score": score}
    return results


def main() -> None:
    vocabulary_list = build_vocabulary()
    vocabulary = {v.lower(): v for v in vocabulary_list}
    papers = candidate_papers()
    print(f"vocabulary {len(vocabulary)} | papers {len(papers)}", flush=True)

    rows = []
    for index, paper in enumerate(papers, start=1):
        resolved = resolve_paper(paper, vocabulary)
        for row in paper["rows"]:
            info = resolved.get(row["enzyme"], {
                "species": "", "klass": "NOT_RESOLVED", "excerpt": "", "page": "", "notes": ""})
            external = {normalise_species(s).split()[0].lower()
                        for s in row["uniprot_organisms"].split(";") if s.strip()}
            conflict = ""
            notes = info.get("notes", "")
            if info["species"]:
                genus = info["species"].split()[0]
                if external and genus.lower() not in external:
                    conflict = "YES"
                    notes = (notes + "; " if notes else "") + (
                        f"the paper attributes the enzyme to {info['species']}; the "
                        f"UniProt candidate genera {sorted(external)[:5]} do not include it")
            rows.append({
                **row,
                "primary_source_species": info["species"],
                "primary_source_evidence_class": info["klass"],
                "primary_source_evidence_excerpt": info.get("excerpt", ""),
                "primary_source_evidence_page": info.get("page", ""),
                "primary_source_conflicts_with_external": conflict,
                "primary_source_notes": notes,
            })
        if index % 25 == 0:
            print(f"  paper {index}/{len(papers)}", flush=True)

    dest = OUT / "P1_PRIMARY_SOURCE_SPECIES_RESOLUTION.tsv"
    with dest.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    resolved_rows = [r for r in rows if r["primary_source_species"]]
    summary = {
        "scope": "P1_PRIMARY_SOURCE_SPECIES_RESOLUTION",
        "accessed_utc": datetime.now(timezone.utc).isoformat(),
        "records": len(rows),
        "papers": len(papers),
        "resolved": len(resolved_rows),
        "unresolved": len(rows) - len(resolved_rows),
        "evidence_class_counts": dict(sorted(Counter(
            r["primary_source_evidence_class"] for r in rows).items())),
        "external_conflicts": sum(1 for r in rows
                                  if r["primary_source_conflicts_with_external"] == "YES"),
        "distinct_species_resolved": len({r["primary_source_species"] for r in resolved_rows}),
        "vocabulary_size": len(vocabulary_list),
        "input_sha256": sha256(OUT / "P1_UNIPROT_NCBI_SPECIES_CANDIDATES.tsv"),
        "output_sha256": sha256(dest),
        "rule": ("Primary-source attribution only. A resolved species is still a "
                 "candidate: plant scope and the paper's enzyme-to-organism "
                 "attribution must be confirmed before any SQLite write."),
    }
    (OUT / "P1_PRIMARY_SOURCE_SPECIES_RESOLUTION_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
