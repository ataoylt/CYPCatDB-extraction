"""
External Data Enrichment — discover repository / dataset links from literature.

Pipeline stage: Literature → External Data Discovery → Staging → QC → SSOT

Does NOT auto-promote to Gold; records provenance in external_source.tsv.
"""

from __future__ import annotations

import hashlib
import json
import re
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from typing import Any

# --- URL patterns ---
_RE_GITHUB = re.compile(
    r"https?://(?:www\.)?github\.com/([A-Za-z0-9_.-]+)/([A-Za-z0-9_.-]+)(?:/tree/[\w./-]+|/blob/[\w./-]+)?",
    re.I,
)
_RE_ZENODO = re.compile(r"https?://(?:www\.)?zenodo\.org/records/(\d+)", re.I)
_RE_FIGSHARE = re.compile(r"https?://(?:www\.)?figshare\.com/(?:articles/[^/\s]+/)?(\d+)", re.I)
_RE_DRYAD = re.compile(r"https?://(?:datadryad\.org/|doi\.org/10\.5061/dryad\.)[\w./-]+", re.I)
_RE_OSF = re.compile(r"https?://(?:www\.)?osf\.io/[\w./-]+", re.I)
_RE_DOI = re.compile(r"10\.\d{4,9}/[^\s\])>\"']+", re.I)

_DATA_SECTION_KEYWORDS = (
    "data availability",
    "code availability",
    "availability of data",
    "supporting information",
    "supplementary data",
    "supplementary table",
    "supplementary material",
    "github",
    "zenodo",
    "figshare",
    "dryad",
    "osf.io",
)

HIGH_VALUE_EXTENSIONS = frozenset(
    {
        ".csv", ".tsv", ".xlsx", ".xls", ".json", ".sdf", ".mol", ".mol2",
        ".rxn", ".smiles", ".smi", ".fasta", ".faa", ".fa", ".gb", ".gbk", ".zip",
    }
)

# Repos likely cited as tools (methods) rather than author data deposits
_TOOL_REPO_HINTS = frozenset(
    {
        "juicebox", "nextdenovo", "geta", "lachesis", "t2tools", "diffsel",
        "alphafold", "bioconductor", "samtools", "gatk", "bedtools",
    }
)

_DATA_REPO_HINTS = frozenset(
    {
        "data", "dataset", "supplement", "supplementary", "reaction", "cyp",
        "p450", "cytochrome", "metabol", "enzyme", "assay", "kinetic", "plant-cyp",
    }
)

EXTERNAL_SOURCE_FIELDS = (
    "external_source_id",
    "literature_id",
    "pmid",
    "doi",
    "source_type",
    "repository_url",
    "repository_owner",
    "repository_name",
    "repository_doi",
    "version",
    "commit_sha",
    "file_path",
    "file_name",
    "file_type",
    "file_sha256",
    "license",
    "access_date",
    "discovery_method",
    "context_snippet",
    "ingestion_status",
    "source_origin",
)


@dataclass
class ExternalLink:
    source_type: str
    repository_url: str
    repository_owner: str = ""
    repository_name: str = ""
    repository_doi: str = ""
    version: str = ""
    discovery_method: str = "fulltext_url"
    context_snippet: str = ""
    file_path: str = ""
    file_name: str = ""
    relation_type: str = ""
    in_availability_section: bool = False
    source_origin: str = "author_repository"
    candidate_file_types: list[str] = field(default_factory=list)


@dataclass
class PaperContext:
    pmid: str = ""
    doi: str = ""
    title: str = ""
    species: set[str] = field(default_factory=set)
    enzymes: set[str] = field(default_factory=set)
    substrates: set[str] = field(default_factory=set)
    products: set[str] = field(default_factory=set)


DISCOVERY_AUDIT_FIELDS = (
    "audit_id",
    "literature_id",
    "pmid",
    "doi",
    "has_external_source",
    "source_type",
    "source_url",
    "dataset_doi",
    "relation_type",
    "discovery_method",
    "relevance_score",
    "relation_confidence",
    "availability_section",
    "source_origin",
    "candidate_file_types",
    "may_contain_reaction_site",
    "may_contain_kinetics",
    "may_contain_accession",
    "directly_downloadable",
    "review_status",
    "context_snippet",
)

LITERATURE_AUDIT_SUMMARY_FIELDS = (
    "literature_id",
    "pmid",
    "doi",
    "title",
    "has_fulltext",
    "has_external_source",
    "n_sources_total",
    "n_high_confidence",
    "n_supplementary_signals",
    "source_types",
    "best_relevance_score",
    "candidate_file_types",
    "review_status",
)

_RE_CYP = re.compile(r"\bCYP\d{2}[A-Z]\d+\b", re.I)
_RE_SUPP_TABLE = re.compile(
    r"(?:supplementary|supporting)\s+table\s+(s?\d+)"
    r"|table\s+(s\d+)"
    r"|additional\s+file\s+(\d+)",
    re.I,
)
_RE_SUPP_GENERIC = re.compile(
    r"(?:supplementary\s+(?:data|material|information|files?)|supporting\s+information)",
    re.I,
)
_RE_SI_URL = re.compile(
    r"https?://[^\s\])>\"']+(?:supplement|supporting|additional[-_]file|media)[^\s\])>\"']*",
    re.I,
)

_FILE_TYPE_GROUPS = {
    "csv_tsv_xlsx": frozenset({".csv", ".tsv", ".xlsx", ".xls"}),
    "sdf_smi_mol": frozenset({".sdf", ".smi", ".smiles", ".mol", ".mol2"}),
    "fasta": frozenset({".fasta", ".faa", ".fa", ".gb", ".gbk"}),
    "archive": frozenset({".zip", ".tar", ".gz", ".tgz", ".7z"}),
}

_CONTENT_HINTS = {
    "reaction_site": ("site", "regio", "position", "hydroxylation at", "epoxidation at", "atom"),
    "kinetics": ("km", "kcat", "ic50", "conversion", "activity", "vmax", "turnover", "rate"),
    "accession": ("uniprot", "genbank", "ncbi", "accession", "fasta", "sequence"),
}


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _http_get_json(url: str, *, timeout: float = 30.0, headers: dict | None = None) -> Any:
    hdrs = {"Accept": "application/json", "User-Agent": "PCYPCatDB-external-data/1.0"}
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, headers=hdrs)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8", errors="replace"))


def extract_links_from_text(text: str) -> list[ExternalLink]:
    """Find GitHub / Zenodo / Figshare / Dryad / OSF links in plain text."""
    if not text:
        return []
    seen: set[str] = set()
    out: list[ExternalLink] = []

    def add(link: ExternalLink) -> None:
        key = link.repository_url.lower().rstrip("/")
        if key in seen:
            return
        seen.add(key)
        out.append(link)

    for m in _RE_GITHUB.finditer(text):
        owner, repo = m.group(1), m.group(2).removesuffix(".git")
        url = f"https://github.com/{owner}/{repo}"
        snippet = text[max(0, m.start() - 80) : m.end() + 80].replace("\n", " ")
        add(
            ExternalLink(
                source_type="GitHub",
                repository_url=url,
                repository_owner=owner,
                repository_name=repo,
                context_snippet=snippet[:240],
            )
        )

    for m in _RE_ZENODO.finditer(text):
        rec_id = m.group(1)
        url = f"https://zenodo.org/records/{rec_id}"
        add(ExternalLink(source_type="Zenodo", repository_url=url, version=rec_id))

    for m in _RE_FIGSHARE.finditer(text):
        fid = m.group(1)
        url = m.group(0).split()[0].rstrip(").,;]")
        add(ExternalLink(source_type="Figshare", repository_url=url, version=fid))

    for m in _RE_DRYAD.finditer(text):
        url = m.group(0).split()[0].rstrip(").,;]")
        add(ExternalLink(source_type="Dryad", repository_url=url))

    for m in _RE_OSF.finditer(text):
        url = m.group(0).split()[0].rstrip(").,;]")
        add(ExternalLink(source_type="OSF", repository_url=url))

    return out


def _normalize_doi(doi: str) -> str:
    return doi.strip().removeprefix("https://doi.org/").removeprefix("http://doi.org/")


def score_link_relevance(link: ExternalLink, context: str = "", paper: PaperContext | None = None) -> float:
    """Backward-compatible wrapper around evidence-combination scoring."""
    score, _ = score_link_relevance_evidence(link, paper=paper, extra_context=context)
    return score


def score_link_relevance_evidence(
    link: ExternalLink,
    *,
    paper: PaperContext | None = None,
    extra_context: str = "",
    file_names: list[str] | None = None,
) -> tuple[float, dict[str, float]]:
    """
    Evidence-combination relevance score (0–1).

    Score = w1*S_avail + w2*S_doi + w3*S_meta + w4*S_file + w5*S_entity
    """
    w1, w2, w3, w4, w5 = 0.30, 0.25, 0.15, 0.15, 0.15
    blob = " ".join(
        [
            link.repository_url,
            link.repository_name,
            link.repository_owner,
            link.context_snippet,
            extra_context,
            " ".join(file_names or []),
            " ".join(link.candidate_file_types or []),
        ]
    ).lower()

    s_avail = 1.0 if link.in_availability_section else 0.0
    if link.discovery_method == "fulltext_supplement":
        s_avail = 0.85

    s_doi = 0.0
    if link.discovery_method in ("crossref_relation", "datacite_relation"):
        rtype = (link.relation_type or "").lower()
        if rtype in ("issupplementedby", "issupplementto", "haspart"):
            s_doi = 1.0
        elif rtype:
            s_doi = 0.55
        else:
            s_doi = 0.7
    if link.source_type in ("Zenodo", "Figshare", "Dryad", "OSF"):
        s_doi = max(s_doi, 0.75)

    s_meta = 0.25
    if any(h in blob for h in _DATA_REPO_HINTS):
        s_meta += 0.45
    if any(h in blob for h in _TOOL_REPO_HINTS):
        s_meta -= 0.55
    if link.source_type == "Supplementary":
        s_meta += 0.35
    s_meta = max(0.0, min(1.0, s_meta))

    names = file_names or []
    exts = {Path(n).suffix.lower() for n in names if n}
    for ft in link.candidate_file_types or []:
        if ft == "csv_tsv_xlsx":
            exts |= _FILE_TYPE_GROUPS["csv_tsv_xlsx"]
        elif ft == "sdf_smi_mol":
            exts |= _FILE_TYPE_GROUPS["sdf_smi_mol"]
        elif ft == "fasta":
            exts |= _FILE_TYPE_GROUPS["fasta"]
        elif ft == "archive":
            exts |= _FILE_TYPE_GROUPS["archive"]
    s_file = 0.0
    if exts & _FILE_TYPE_GROUPS["csv_tsv_xlsx"]:
        s_file = max(s_file, 0.9)
    if exts & _FILE_TYPE_GROUPS["sdf_smi_mol"]:
        s_file = max(s_file, 0.75)
    if exts & _FILE_TYPE_GROUPS["fasta"]:
        s_file = max(s_file, 0.65)
    if exts & _FILE_TYPE_GROUPS["archive"]:
        s_file = max(s_file, 0.4)
    if re.search(r"\.(csv|tsv|xlsx|sdf|fasta)\b", blob):
        s_file = max(s_file, 0.5)

    s_entity = 0.0
    if paper:
        hits = 0
        checks = 0
        if paper.pmid and paper.pmid in blob:
            hits += 1
        if paper.doi and _normalize_doi(paper.doi).lower() in blob:
            hits += 1
        for cyp in paper.enzymes:
            checks += 1
            if cyp.lower() in blob:
                hits += 1
                break
        for sp in paper.species:
            checks += 1
            tok = sp.split()[-1].lower() if sp else ""
            if tok and len(tok) > 4 and tok in blob:
                hits += 1
                break
        for sub in list(paper.substrates)[:8]:
            checks += 1
            tok = sub.lower()[:20]
            if len(tok) > 5 and tok in blob:
                hits += 1
                break
        if checks:
            s_entity = min(1.0, hits / max(2, min(checks, 4)))

    components = {
        "s_availability": s_avail,
        "s_doi_relation": s_doi,
        "s_repo_metadata": s_meta,
        "s_file_type": s_file,
        "s_entity_overlap": s_entity,
    }
    total = w1 * s_avail + w2 * s_doi + w3 * s_meta + w4 * s_file + w5 * s_entity
    return max(0.0, min(1.0, total)), components


def relation_confidence_from_score(
    score: float,
    *,
    link: ExternalLink,
    has_structured_files: bool = False,
) -> str:
    if link.discovery_method == "fulltext_supplement" and link.in_availability_section:
        return "medium" if score >= 0.35 else "low"
    if score >= 0.65 and (link.in_availability_section or has_structured_files):
        return "high"
    if score >= 0.45:
        return "medium"
    return "low"


def filter_relevant_links(
    links: list[ExternalLink],
    *,
    min_score: float = 0.45,
    paper: PaperContext | None = None,
) -> list[ExternalLink]:
    return [lk for lk in links if score_link_relevance(lk, paper=paper) >= min_score]


def data_availability_snippets(text: str, *, window: int = 400) -> list[str]:
    """Return text windows around data-availability keywords."""
    low = text.lower()
    snippets: list[str] = []
    for kw in _DATA_SECTION_KEYWORDS:
        start = 0
        while True:
            i = low.find(kw, start)
            if i < 0:
                break
            snippets.append(text[max(0, i - 50) : i + window].replace("\n", " "))
            start = i + len(kw)
    return snippets


def crossref_related_datasets(doi: str, *, timeout: float = 25.0) -> list[ExternalLink]:
    """Query Crossref for isSupplementedBy / related dataset DOIs."""
    doi = _normalize_doi(doi)
    if not doi:
        return []
    url = f"https://api.crossref.org/works/{urllib.parse.quote(doi)}"
    try:
        data = _http_get_json(url, timeout=timeout)
    except Exception:
        return []
    msg = data.get("message") or {}
    out: list[ExternalLink] = []
    for rel in msg.get("relation", []) or []:
        if not isinstance(rel, dict):
            continue
        rtype = (rel.get("relation-type") or "").lower()
        if rtype not in ("issupplementedby", "haspart", "references", "isreferencedby", "issupplementto"):
            continue
        related = rel.get("related-identifier") or rel.get("id") or ""
        items = related if isinstance(related, list) else [related]
        for item in items:
            if isinstance(item, dict):
                val = (item.get("id") or item.get("value") or "").strip()
                id_type = (item.get("id-type") or item.get("type") or "").lower()
            else:
                val = str(item).strip()
                id_type = "doi" if val.startswith("10.") else ""
            if not val:
                continue
            if id_type in ("doi", "") and val.startswith("10."):
                d = val.removeprefix("doi:")
                out.append(
                    ExternalLink(
                        source_type="CrossrefDataset",
                        repository_url=f"https://doi.org/{d}",
                        repository_doi=d,
                        discovery_method="crossref_relation",
                        relation_type=rtype,
                        source_origin="dataset_repository",
                    )
                )
    return out


def datacite_related_datasets(doi: str, *, timeout: float = 25.0) -> list[ExternalLink]:
    """Query DataCite for related dataset/software DOIs."""
    doi = _normalize_doi(doi)
    if not doi:
        return []
    url = f"https://api.datacite.org/dois/{urllib.parse.quote(doi)}"
    try:
        data = _http_get_json(url, timeout=timeout)
    except Exception:
        return []
    attrs = (data.get("data") or {}).get("attributes") or {}
    out: list[ExternalLink] = []
    for rel in attrs.get("relatedIdentifiers") or []:
        if not isinstance(rel, dict):
            continue
        rtype = (rel.get("relationType") or "").lower()
        rel_type = (rel.get("relatedIdentifierType") or "").lower()
        val = (rel.get("relatedIdentifier") or "").strip()
        if rel_type != "doi" or not val.startswith("10."):
            continue
        if rtype not in (
            "issupplementedby",
            "issupplementto",
            "haspart",
            "ispartof",
            "isreferencedby",
            "references",
            "hasversion",
            "isversionof",
        ):
            continue
        out.append(
            ExternalLink(
                source_type="DataCiteDataset",
                repository_url=f"https://doi.org/{val}",
                repository_doi=val,
                discovery_method="datacite_relation",
                relation_type=rtype,
                source_origin="dataset_repository",
            )
        )
    return out


def find_literature_text(repo_root: Path, *, pmid: str = "", doi: str = "", hint_path: str = "") -> str:
    """Load fulltext markdown if available."""
    parts: list[str] = []
    lit_dir = repo_root / "output/literature_from_pdf"
    candidates: list[Path] = []
    if hint_path:
        p = Path(hint_path)
        if p.is_file():
            candidates.append(p)
    if pmid:
        candidates.extend(lit_dir.glob(f"{pmid}.md"))
        candidates.extend(lit_dir.glob(f"*{pmid}*"))
    if doi:
        safe = doi.replace("/", "_")
        candidates.extend(lit_dir.glob(f"{safe}.md"))
        candidates.extend(lit_dir.glob(f"*{safe}*"))
    for p in candidates:
        try:
            if p.is_file() and p.suffix.lower() in (".md", ".txt"):
                parts.append(p.read_text(encoding="utf-8", errors="replace"))
                break
        except OSError:
            continue
    return "\n".join(parts)


def discover_for_literature(
    *,
    literature_id: str,
    pmid: str = "",
    doi: str = "",
    repo_root: Path,
    hint_path: str = "",
    use_crossref: bool = True,
) -> list[ExternalLink]:
    text = find_literature_text(repo_root, pmid=pmid, doi=doi, hint_path=hint_path)
    links = extract_links_from_text(text)
    # Also scan data-availability windows (may catch URLs split across lines)
    for snip in data_availability_snippets(text):
        for lk in extract_links_from_text(snip):
            if lk.repository_url not in {x.repository_url for x in links}:
                links.append(lk)
                lk.discovery_method = "data_availability_section"

    if use_crossref and doi:
        for lk in crossref_related_datasets(doi):
            if lk.repository_url not in {x.repository_url for x in links}:
                links.append(lk)
    return links


def _url_in_availability_section(text: str, url: str) -> bool:
    for snip in data_availability_snippets(text):
        if url in snip or url.rstrip("/") in snip:
            return True
    return False


def extract_supplementary_signals(text: str) -> list[ExternalLink]:
    """Detect supplementary table / SI mentions (first-class source, may lack URL)."""
    if not text:
        return []
    out: list[ExternalLink] = []
    seen: set[str] = set()

    for m in _RE_SUPP_TABLE.finditer(text):
        groups = [g for g in m.groups() if g]
        tid = groups[0].lower() if groups else m.group(0).lower()
        key = f"table:{tid}"
        if key in seen:
            continue
        seen.add(key)
        snippet = text[max(0, m.start() - 60) : m.end() + 120].replace("\n", " ")
        fts = _file_types_in_text(snippet)
        out.append(
            ExternalLink(
                source_type="Supplementary",
                repository_url="",
                discovery_method="fulltext_supplement",
                context_snippet=snippet[:240],
                in_availability_section=True,
                source_origin="paper_supplement",
                candidate_file_types=fts,
            )
        )

    if _RE_SUPP_GENERIC.search(text):
        key = "generic:supplementary"
        if key not in seen:
            seen.add(key)
            m = _RE_SUPP_GENERIC.search(text)
            assert m
            snippet = text[max(0, m.start() - 40) : m.end() + 100].replace("\n", " ")
            out.append(
                ExternalLink(
                    source_type="Supplementary",
                    repository_url="",
                    discovery_method="fulltext_supplement",
                    context_snippet=snippet[:240],
                    in_availability_section=True,
                    source_origin="paper_supplement",
                    candidate_file_types=_file_types_in_text(text[:8000]),
                )
            )

    for m in _RE_SI_URL.finditer(text):
        url = m.group(0).rstrip(").,;]")
        key = f"url:{url.lower()}"
        if key in seen:
            continue
        seen.add(key)
        snippet = text[max(0, m.start() - 40) : m.end() + 80].replace("\n", " ")
        out.append(
            ExternalLink(
                source_type="Supplementary",
                repository_url=url,
                discovery_method="fulltext_url",
                context_snippet=snippet[:240],
                in_availability_section=True,
                source_origin="paper_supplement",
            )
        )
    return out


def _file_types_in_text(snippet: str) -> list[str]:
    fts: list[str] = []
    low = snippet.lower()
    for grp, exts in _FILE_TYPE_GROUPS.items():
        if any(ext.lstrip(".") in low for ext in exts):
            fts.append(grp)
    return fts


def classify_file_types_from_names(names: list[str]) -> list[str]:
    exts = {Path(n).suffix.lower() for n in names if n}
    found: list[str] = []
    for grp, grp_exts in _FILE_TYPE_GROUPS.items():
        if exts & grp_exts:
            found.append(grp)
    return found


def infer_content_signals(blob: str) -> dict[str, bool]:
    low = blob.lower()
    return {key: any(h in low for h in hints) for key, hints in _CONTENT_HINTS.items()}


def zenodo_list_filenames(record_id: str, *, timeout: float = 25.0) -> list[str]:
    try:
        data = _http_get_json(f"https://zenodo.org/api/records/{record_id}", timeout=timeout)
    except Exception:
        return []
    names: list[str] = []
    for f in data.get("files") or []:
        if isinstance(f, dict):
            names.append(f.get("key") or f.get("filename") or "")
    return [n for n in names if n]


def datacite_doi_filenames(doi: str, *, timeout: float = 25.0) -> list[str]:
    doi = _normalize_doi(doi)
    if not doi:
        return []
    try:
        data = _http_get_json(f"https://api.datacite.org/dois/{urllib.parse.quote(doi)}", timeout=timeout)
    except Exception:
        return []
    attrs = (data.get("data") or {}).get("attributes") or {}
    urls = attrs.get("url") or ""
    names: list[str] = []
    if "zenodo.org" in urls:
        m = _RE_ZENODO.search(urls)
        if m:
            names.extend(zenodo_list_filenames(m.group(1), timeout=timeout))
    return names


def probe_remote_file_types(link: ExternalLink, *, timeout: float = 25.0) -> list[str]:
    """List candidate file types from remote repo metadata (no download)."""
    names: list[str] = []
    if link.source_type == "GitHub" and link.repository_owner and link.repository_name:
        for item in github_list_repo_files(link.repository_owner, link.repository_name, timeout=timeout):
            names.append(item.get("name") or "")
    elif link.source_type == "Zenodo" and link.version:
        names.extend(zenodo_list_filenames(link.version, timeout=timeout))
    elif link.repository_doi:
        names.extend(datacite_doi_filenames(link.repository_doi, timeout=timeout))
    return classify_file_types_from_names(names)


def build_paper_contexts_from_rows(rows: list[dict[str, str]]) -> dict[str, PaperContext]:
    """Build entity overlap context per PMID from SSOT rows."""
    ctx: dict[str, PaperContext] = {}
    for r in rows:
        pmid = (r.get("PubMed_ID") or r.get("pmid") or "").strip()
        if not pmid:
            continue
        if pmid not in ctx:
            ctx[pmid] = PaperContext(
                pmid=pmid,
                doi=_normalize_doi(r.get("DOI") or r.get("doi") or ""),
                title=(r.get("文献标题") or r.get("title") or "").strip(),
            )
        p = ctx[pmid]
        for field, dest in (
            ("source_organism", p.species),
            ("accepted_organism_name", p.species),
            ("酶", p.enzymes),
            ("基因", p.enzymes),
            ("底物", p.substrates),
            ("产物", p.products),
        ):
            val = (r.get(field) or "").strip()
            if val and val not in ("文中未报告", "-", "NA"):
                dest.add(val)
                for m in _RE_CYP.finditer(val):
                    p.enzymes.add(m.group(0).upper())
    return ctx


def discover_audit_for_literature(
    *,
    literature_id: str,
    pmid: str = "",
    doi: str = "",
    repo_root: Path,
    hint_path: str = "",
    paper: PaperContext | None = None,
    use_crossref: bool = True,
    use_datacite: bool = True,
    probe_files: bool = True,
    github_probe_min_score: float = 0.35,
) -> tuple[list[dict[str, str]], bool]:
    """
    Full discovery audit for one literature record.
    Returns (audit_rows, has_fulltext).
    Does NOT write to SSOT or staging.
    """
    text = find_literature_text(repo_root, pmid=pmid, doi=doi, hint_path=hint_path)
    has_fulltext = bool(text.strip())
    doi = _normalize_doi(doi)

    links: list[ExternalLink] = []
    seen_urls: set[str] = set()

    def _add(link: ExternalLink) -> None:
        url_part = (link.repository_url or link.context_snippet[:80]).lower()
        key = f"{link.source_type}|{url_part}"
        if key in seen_urls:
            return
        seen_urls.add(key)
        links.append(link)

    for lk in extract_links_from_text(text):
        lk.discovery_method = "fulltext_url"
        lk.in_availability_section = _url_in_availability_section(text, lk.repository_url)
        if lk.in_availability_section:
            lk.source_origin = "author_repository"
        _add(lk)

    for snip in data_availability_snippets(text):
        for lk in extract_links_from_text(snip):
            lk.discovery_method = "fulltext_url"
            lk.in_availability_section = True
            lk.source_origin = "author_repository"
            _add(lk)

    for lk in extract_supplementary_signals(text):
        _add(lk)

    if use_crossref and doi:
        for lk in crossref_related_datasets(doi):
            _add(lk)

    if use_datacite and doi:
        for lk in datacite_related_datasets(doi):
            _add(lk)

    audit_rows: list[dict[str, str]] = []
    for idx, lk in enumerate(links, start=1):
        file_names: list[str] = []
        if probe_files:
            should_probe = lk.source_type in ("Zenodo", "Figshare", "Dryad", "DataCiteDataset", "CrossrefDataset", "OSF")
            if not should_probe and lk.source_type == "GitHub":
                pre_score, _ = score_link_relevance_evidence(lk, paper=paper)
                should_probe = pre_score >= github_probe_min_score
            if should_probe:
                lk.candidate_file_types = probe_remote_file_types(lk)
                if lk.source_type == "GitHub":
                    file_names = [f.get("name", "") for f in github_list_repo_files(lk.repository_owner, lk.repository_name)]

        score, _comps = score_link_relevance_evidence(lk, paper=paper, file_names=file_names)
        if not lk.candidate_file_types:
            lk.candidate_file_types = classify_file_types_from_names(file_names)
        has_files = bool(lk.candidate_file_types)
        conf = relation_confidence_from_score(score, link=lk, has_structured_files=has_files)
        blob = " ".join([lk.context_snippet, lk.repository_url, " ".join(file_names)])
        signals = infer_content_signals(blob)

        directly_dl = lk.source_type in ("Zenodo", "Figshare", "Dryad", "GitHub", "OSF") and bool(lk.repository_url)
        if conf == "high":
            review = "high_priority"
        elif conf == "medium":
            review = "review"
        else:
            review = "low_priority"

        audit_rows.append(
            {
                "audit_id": f"AUD_{pmid}_{idx:03d}",
                "literature_id": literature_id,
                "pmid": pmid,
                "doi": doi,
                "has_external_source": "Y",
                "source_type": lk.source_type,
                "source_url": lk.repository_url,
                "dataset_doi": lk.repository_doi,
                "relation_type": lk.relation_type,
                "discovery_method": lk.discovery_method,
                "relevance_score": f"{score:.3f}",
                "relation_confidence": conf,
                "availability_section": "Y" if lk.in_availability_section else "N",
                "source_origin": lk.source_origin,
                "candidate_file_types": ";".join(lk.candidate_file_types),
                "may_contain_reaction_site": "Y" if signals["reaction_site"] else "N",
                "may_contain_kinetics": "Y" if signals["kinetics"] else "N",
                "may_contain_accession": "Y" if signals["accession"] or "fasta" in lk.candidate_file_types else "N",
                "directly_downloadable": "Y" if directly_dl else "N",
                "review_status": review,
                "context_snippet": lk.context_snippet[:500],
            }
        )

    return audit_rows, has_fulltext


def discover_for_literature_filtered(
    *,
    literature_id: str,
    pmid: str = "",
    doi: str = "",
    repo_root: Path,
    hint_path: str = "",
    use_crossref: bool = True,
    min_relevance: float = 0.45,
) -> tuple[list[ExternalLink], list[ExternalLink]]:
    """Return (all_links, relevance_filtered_links)."""
    all_links = discover_for_literature(
        literature_id=literature_id,
        pmid=pmid,
        doi=doi,
        repo_root=repo_root,
        hint_path=hint_path,
        use_crossref=use_crossref,
    )
    relevant = filter_relevant_links(all_links, min_score=min_relevance)
    return all_links, relevant


def link_to_external_source_row(
    link: ExternalLink,
    *,
    literature_id: str,
    pmid: str,
    doi: str,
    ext_id: str,
    ingestion_status: str = "discovered",
) -> dict[str, str]:
    file_name = link.file_name or (Path(link.file_path).name if link.file_path else "")
    ext = Path(file_name).suffix.lower() if file_name else ""
    return {
        "external_source_id": ext_id,
        "literature_id": literature_id,
        "pmid": pmid,
        "doi": doi,
        "source_type": link.source_type,
        "repository_url": link.repository_url,
        "repository_owner": link.repository_owner,
        "repository_name": link.repository_name,
        "repository_doi": link.repository_doi,
        "version": link.version,
        "commit_sha": "",
        "file_path": link.file_path,
        "file_name": file_name,
        "file_type": ext.lstrip(".") or "",
        "file_sha256": "",
        "license": "",
        "access_date": date.today().isoformat(),
        "discovery_method": link.discovery_method,
        "context_snippet": link.context_snippet[:500],
        "ingestion_status": ingestion_status,
        "source_origin": "author_repository",
    }


def github_default_branch_commit(owner: str, repo: str, *, timeout: float = 25.0) -> str:
    url = f"https://api.github.com/repos/{owner}/{repo}/commits/HEAD"
    try:
        data = _http_get_json(url, timeout=timeout)
        return (data.get("sha") or "")[:40]
    except Exception:
        return ""


def github_list_repo_files(
    owner: str,
    repo: str,
    *,
    path: str = "",
    max_files: int = 200,
    timeout: float = 25.0,
) -> list[dict[str, Any]]:
    """List files in repo root (non-recursive) via GitHub API."""
    qpath = urllib.parse.quote(path) if path else ""
    url = f"https://api.github.com/repos/{owner}/{repo}/contents/{qpath}".rstrip("/")
    try:
        data = _http_get_json(url, timeout=timeout)
    except Exception:
        return []
    if isinstance(data, dict):
        data = [data]
    files: list[dict[str, Any]] = []
    for item in data:
        if item.get("type") == "file":
            name = item.get("name") or ""
            if Path(name).suffix.lower() in HIGH_VALUE_EXTENSIONS:
                files.append(item)
        elif item.get("type") == "dir" and len(files) < max_files:
            sub = item.get("path") or item.get("name") or ""
            if sub.lower() in ("data", "dataset", "datasets", "supplementary", "supplement", "results"):
                files.extend(
                    github_list_repo_files(owner, repo, path=sub, max_files=max_files - len(files), timeout=timeout)
                )
        if len(files) >= max_files:
            break
    return files[:max_files]


def stage_github_repo(
    link: ExternalLink,
    *,
    staging_root: Path,
    pmid: str,
    max_download: int = 5,
) -> dict[str, Any]:
    """
    Stage high-value files from a GitHub repo into external_staging/github/PMID_xxx/.
    Returns manifest dict (commit_sha, files[]).
    """
    owner, repo = link.repository_owner, link.repository_name
    if not owner or not repo:
        return {"error": "missing_owner_repo"}

    commit = github_default_branch_commit(owner, repo)
    dest = staging_root / "github" / f"PMID_{pmid or 'unknown'}" / f"{owner}_{repo}"
    raw_dir = dest / "raw"
    raw_dir.mkdir(parents=True, exist_ok=True)

    listing = github_list_repo_files(owner, repo)
    manifest: dict[str, Any] = {
        "repository_url": link.repository_url,
        "owner": owner,
        "repo": repo,
        "commit_sha": commit,
        "access_date": date.today().isoformat(),
        "files": [],
    }

    downloaded = 0
    for item in listing:
        if downloaded >= max_download:
            break
        dl_url = item.get("download_url")
        name = item.get("name") or "file"
        if not dl_url:
            continue
        try:
            req = urllib.request.Request(dl_url, headers={"User-Agent": "PCYPCatDB-external-data/1.0"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                content = resp.read()
            out_path = raw_dir / name
            out_path.write_bytes(content)
            manifest["files"].append(
                {
                    "file_name": name,
                    "file_path": item.get("path") or name,
                    "file_sha256": _sha256_bytes(content),
                    "size_bytes": len(content),
                    "local_path": str(out_path.relative_to(staging_root)),
                }
            )
            downloaded += 1
        except Exception as exc:
            manifest["files"].append({"file_name": name, "error": str(exc)[:200]})

    (dest / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    return manifest
