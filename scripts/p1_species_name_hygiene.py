"""Shared species-name hygiene for the P1 primary-source species resolver.

The title-scan vocabulary used for primary-source species attribution picks up
journal furniture such as "Expression analysis" or "The cytochrome" because
those match the binomial pattern.  NCBI Taxonomy is the arbiter: a genus that
does not resolve to a taxon of rank genus is not a species name and must never
be offered as a source organism.

The NCBI cache is authoritative when it covers a genus.  The morphological
guard is only a fallback for genera the cache does not yet cover, and it is
deliberately permissive on the genus side and strict on the epithet side:
real Latin epithets outnumber the English words that look like them, so the
epithet is checked against a small function-word list while the genus is
decided by taxonomy.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

CACHE_DIR = Path(__file__).resolve().parents[1] / "work/p1_crossdb_species_resolution_20261122"
NCBI_CACHE = CACHE_DIR / "ncbi_genus_taxonomy.json"
# Batch-validated full binomials.  This is the authoritative list: a name
# appears here only when NCBI Taxonomy recognises it as a scientific name.
NCBI_SPECIES_CACHE = CACHE_DIR / "ncbi_species_taxonomy_local.json"

# Lowercase tokens that cannot be a Latin specific epithet.  Kept short on
# purpose: a genuine epithet such as "tuberculosis" or "minor" must pass.
INVALID_EPITHETS = set("""
a an and are as at be been but by can could did do does for from had has have
he her here his how i if in into is it its me my no nor not of on once only or
other our out over own same she so some such than that the their them then
there these they this those through to too under until up very was we were
what when where which while who whom why will with would you your
analysis and are arrangement assessment biology biosynthetic characterization
cloning combined complementation core cytochrome deletion disruption enzyme
enzymes expression expressed full functional further gene genes genetic
heterologously incubation incubations incubating initial isolation localization
metabolism monooxygenase mutagenesis oxidase overexpression plant plants
product products quantitative real time reactions recombinant results screening
sequences structure structures substrate substrates synthesis transport unique
western blot yeast complete additional alone apart beneath beyond combining
compared during even throughout against among though family genus group species
strains variety pathways biosynthesis
""".split())

SAFE_EPITHET_RE = re.compile(r"^[a-z][a-z\-]{2,}$")


def load_ncbi_genera() -> dict[str, dict | None]:
    if NCBI_CACHE.exists():
        try:
            return json.loads(NCBI_CACHE.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            return {}
    return {}


def load_ncbi_species() -> dict[str, dict | None]:
    """Full-binomial NCBI validation, keyed by lower-case name."""
    if NCBI_SPECIES_CACHE.exists():
        try:
            return json.loads(NCBI_SPECIES_CACHE.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            return {}
    return {}


def accepted_species_names() -> set[str]:
    """Names that NCBI recognises and that carry a species-level rank."""
    cache = load_ncbi_species()
    return {name for name, record in cache.items()
            if record and not record.get("rank_not_accepted")}


def is_ncbi_genus(genus: str, cache: dict[str, dict | None] | None = None) -> bool | None:
    """True/False when NCBI covers the genus, None when it does not."""
    cache = load_ncbi_genera() if cache is None else cache
    if not cache or genus not in cache:
        return None
    return bool(cache[genus])


def is_valid_species(name: str, cache: dict[str, dict | None] | None = None) -> bool:
    """Full guard: NCBI Taxonomy where available, morphology otherwise."""
    name = (name or "").strip()
    if not name:
        return False
    parts = name.split()
    if len(parts) == 1:
        return False
    if len(parts) >= 3 and parts[1] in {"subsp.", "var.", "ssp."}:
        return is_valid_species(" ".join(parts[:2]), cache)
    if len(parts) != 2:
        return False
    genus, epithet = parts
    if not genus[:1].isupper() or not genus[1:].islower():
        return False
    if not SAFE_EPITHET_RE.match(epithet):
        return False
    if epithet in INVALID_EPITHETS:
        return False
    verdict = is_ncbi_genus(genus, cache)
    if verdict is None:
        # The genus was never validated; morphology plus the epithet check is
        # the only available evidence.
        return True
    return verdict
