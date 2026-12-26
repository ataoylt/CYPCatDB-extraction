"""
通过 PubChem（Isomeric SMILES 优先）与 UniProt（物种精准检索）批量注释反应表。
"""

from __future__ import annotations

import csv
import json
import os
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

_PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name"
_UNIPROT = "https://rest.uniprot.org/uniprotkb/search"

_SKIP_COMPOUND = frozenset(
    {"", "-", "na", "n/a", "文中未报告", "文中未报告产物"}
)
_SKIP_ENZYME = frozenset(
    {"", "-", "cyp450", "cyp450_unspecified", "cyp450（推测）"}
)

_CHINESE = re.compile(r"[\u4e00-\u9fff]+")
_PAREN_EN = re.compile(r"\(([A-Za-z0-9][A-Za-z0-9\-,\s']{2,})\)")
_BINOMIAL = re.compile(
    r"\b([A-Z][a-z]+)\s+([a-z][a-z]+(?:\s+[a-z][a-z]+)?)\b"
)

# 常见模式：标题/摘要中的物种
_ORGANISM_HINTS = [
    (re.compile(r"Arabidopsis thaliana", re.I), "Arabidopsis thaliana"),
    (re.compile(r"Glycine max", re.I), "Glycine max"),
    (re.compile(r"Oryza sativa", re.I), "Oryza sativa"),
    (re.compile(r"Zea mays", re.I), "Zea mays"),
    (re.compile(r"Solanum lycopersicum", re.I), "Solanum lycopersicum"),
    (re.compile(r"Panax ginseng", re.I), "Panax ginseng"),
    (re.compile(r"Centella asiatica", re.I), "Centella asiatica"),
]


def _env_float(name: str, default: float) -> float:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        return float(raw)
    except ValueError:
        return default


def _env_int(name: str, default: int) -> int:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        return int(raw)
    except ValueError:
        return default


def _ssl_ctx() -> ssl.SSLContext:
    ctx = ssl.create_default_context()
    v = (os.environ.get("DEEPSEEK_SSL_VERIFY") or "").strip().lower()
    if v in ("0", "false", "no", "off"):
        ctx.check_hostname = False
        ctx.verify_mode = ssl.CERT_NONE
    return ctx


def _http_get(url: str, *, timeout: int = 45) -> tuple[int, str]:
    req = urllib.request.Request(
        url,
        headers={
            "User-Agent": "plant_cyp450_crew/0.1 (bio_enrich)",
            "Accept": "application/json, text/plain",
        },
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=_ssl_ctx()) as resp:
            return resp.status, resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace") if e.fp else ""
        return e.code, body
    except (urllib.error.URLError, TimeoutError, OSError) as e:
        return -1, str(e)


def _load_cache(path: Path) -> dict[str, Any]:
    if path.is_file():
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            return {}
    return {}


def _save_cache(path: Path, data: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=0), encoding="utf-8")


def normalize_compound_name(compound_name: str | None) -> str | None:
    if compound_name is None:
        return None
    s = str(compound_name).strip()
    if not s or s.lower() in _SKIP_COMPOUND:
        return None
    from smiles_cascade import expand_pathway_abbrev, is_blocked_bare_abbrev

    expanded = expand_pathway_abbrev(s)
    if expanded:
        return expanded
    m = _PAREN_EN.search(s)
    if m:
        inner = m.group(1).strip()
        outer = s[: m.start()].strip(" ,;")
        # carlactonoic acid (CLA) → 保留全称，禁止括号内裸缩写污染 PubChem
        if outer and re.search(r"[A-Za-z]{4,}", outer):
            if is_blocked_bare_abbrev(inner) or (len(inner) <= 8 and inner.isupper()):
                return outer[:200]
        if re.search(r"[A-Za-z]{3,}", inner) and not is_blocked_bare_abbrev(inner):
            return inner
    no_zh = _CHINESE.sub(" ", s)
    no_zh = re.sub(r"[（）]", " ", no_zh)
    no_zh = re.sub(r"\s+", " ", no_zh).strip(" ,;")
    if no_zh and re.search(r"[A-Za-z]{2,}", no_zh):
        return no_zh[:200]
    if re.search(r"[A-Za-z]{3,}", s):
        return _CHINESE.sub("", s).strip()[:200]
    return None


def normalize_enzyme_query(gene_or_enzyme: str | None) -> str | None:
    from enzyme_validate import normalize_enzyme_for_table

    return normalize_enzyme_for_table(gene_or_enzyme)


def normalize_organism_name(text: str | None) -> str:
    """规范为双名法学名（如 Glycine max）。"""
    if not text:
        return ""
    s = str(text).strip()
    for pat, name in _ORGANISM_HINTS:
        if pat.search(s):
            return name
    m = _BINOMIAL.search(s)
    if m:
        return f"{m.group(1)} {m.group(2)}".strip()
    s = _CHINESE.sub("", s).strip()
    if _BINOMIAL.search(s):
        m = _BINOMIAL.search(s)
        return f"{m.group(1)} {m.group(2)}".strip() if m else ""
    return ""


_BAD_EPITHETS = frozenset(
    {
        "genome",
        "provides",
        "insights",
        "transcriptomics",
        "biosynthesis",
        "metabolism",
        "analysis",
        "review",
        "plant",
        "cell",
        "cells",
    }
)


def infer_organism_from_literature_title(title: str) -> str:
    """从文献标题弱推断物种（仅匹配已知模式或可靠双名法，避免误抓英文标题词）。"""
    if not title:
        return ""
    for pat, name in _ORGANISM_HINTS:
        if pat.search(title):
            return name
    m = _BINOMIAL.search(title)
    if m:
        genus, epithet = m.group(1), m.group(2).split()[0]
        if epithet.lower() in _BAD_EPITHETS:
            return ""
        if genus[0].isupper() and epithet[0].islower() and len(epithet) >= 4:
            return f"{genus} {epithet}"
    return ""


def _has_stereo_in_smiles(smiles: str) -> bool:
    return bool(smiles) and ("@" in smiles or "/" in smiles or "\\" in smiles)


def get_compound_from_pubchem(
    compound_name: str,
    *,
    cache: dict[str, Any] | None = None,
    delay_sec: float | None = None,
) -> dict[str, str]:
    """
    API 级联解析 SMILES（PubChem → CIR → OPSIN → ChEBI）。
    返回 {query, isomeric_smiles, canonical_smiles, smiles_used, has_stereo, smiles_source}。
    """
    from smiles_cascade import get_smiles

    delay = delay_sec if delay_sec is not None else _env_float("P450_PUBCHEM_DELAY_SEC", 0.35)
    query = normalize_compound_name(compound_name)
    if not query:
        return {
            "query": "",
            "isomeric_smiles": "",
            "canonical_smiles": "",
            "smiles_used": "",
            "has_stereo": "N",
            "smiles_source": "",
        }
    cache_key = query.lower()
    if cache is not None and cache_key in cache:
        hit = cache[cache_key]
        if isinstance(hit, dict):
            return hit
        if isinstance(hit, str) and hit:
            return {
                "query": query,
                "isomeric_smiles": hit,
                "canonical_smiles": hit,
                "smiles_used": hit,
                "has_stereo": "Y" if _has_stereo_in_smiles(hit) else "N",
                "smiles_source": "cache",
            }
    rec = get_smiles(compound_name, cache=cache, delay_sec=delay)
    return rec


def get_smiles_from_pubchem(
    compound_name: str,
    *,
    cache: dict[str, Any] | None = None,
    delay_sec: float | None = None,
) -> str | None:
    """兼容旧接口：返回优先立体异构的 SMILES。"""
    rec = get_compound_from_pubchem(compound_name, cache=cache, delay_sec=delay_sec)
    return rec.get("smiles_used") or None


def _uniprot_cache_key(gene: str, organism: str, taxonomy_id: str) -> str:
    return f"{gene}|org:{organism}|tax:{taxonomy_id}"


def _organisms_match(expected: str, actual: str) -> bool:
    if not expected or not actual:
        return True
    e = expected.lower().split()
    a = actual.lower()
    if len(e) >= 2:
        return e[0] in a and e[1] in a
    return e[0] in a if e else True


def _sanitize_organism_for_query(organism_name: str) -> str:
    org = normalize_organism_name(organism_name)
    if not org or org.lower() in ("unknown plant", "unknown", "plant"):
        return ""
    return org


def _uniprot_search_json(query: str, delay_sec: float) -> dict[str, str]:
    qs = urllib.parse.urlencode(
        {
            "query": query,
            "fields": "accession,organism_name,organism_id,sequence,gene_primary,protein_name",
            "format": "json",
            "size": "1",
        }
    )
    url = f"{_UNIPROT}?{qs}"
    status, body = _http_get(url)
    if delay_sec > 0:
        time.sleep(delay_sec)
    out = {
        "uniprot_accession": "",
        "uniprot_organism": "",
        "uniprot_organism_id": "",
        "sequence": "",
    }
    if status != 200:
        return out
    try:
        results = json.loads(body).get("results") or []
        if results:
            r0 = results[0]
            out["uniprot_accession"] = str(
                r0.get("primaryAccession") or r0.get("accession") or ""
            )
            org = r0.get("organism") or {}
            if isinstance(org, dict):
                out["uniprot_organism"] = str(org.get("scientificName") or "")
                out["uniprot_organism_id"] = str(org.get("taxonId") or "")
            else:
                out["uniprot_organism"] = str(r0.get("organism_name") or "")
                out["uniprot_organism_id"] = str(r0.get("organism_id") or "")
            seq = r0.get("sequence")
            if isinstance(seq, dict):
                out["sequence"] = str(seq.get("value") or "")
            elif seq is not None:
                out["sequence"] = str(seq)
    except json.JSONDecodeError:
        pass
    return out


def _uniprot_query_attempts(gene: str, org: str, taxon: str) -> list[tuple[str, str]]:
    """降级查询：gene+物种 → protein+物种 → 文本+物种 → gene+界 → protein+界 → 文本+界。"""
    attempts: list[tuple[str, str]] = []
    if org:
        attempts.extend(
            [
                (f'(gene:{gene}) AND (organism_name:"{org}")', "gene+organism"),
                (f'(protein_name:{gene}) AND (organism_name:"{org}")', "protein+organism"),
                (f'({gene}) AND (organism_name:"{org}")', "text+organism"),
            ]
        )
    attempts.extend(
        [
            (f"(gene:{gene}) AND (taxonomy_id:{taxon})", "gene+taxon"),
            (f"(protein_name:{gene}) AND (taxonomy_id:{taxon})", "protein+taxon"),
            (f"({gene}) AND (taxonomy_id:{taxon})", "text+taxon"),
        ]
    )
    return attempts


def get_uniprot_entry(
    gene_name: str,
    *,
    organism_name: str = "",
    taxonomy_id: str = "3193",
    cache: dict[str, Any] | None = None,
    delay_sec: float | None = None,
) -> dict[str, str]:
    """
    UniProt 检索（多级降级）：gene / protein_name / 自由文本 × 物种或 taxonomy_id。
    """
    gene = normalize_enzyme_query(gene_name)
    org = _sanitize_organism_for_query(organism_name)
    taxon = (taxonomy_id or "3193").strip()
    delay = delay_sec if delay_sec is not None else _env_float("P450_UNIPROT_DELAY_SEC", 1.0)

    empty = {
        "gene": gene or "",
        "query_organism": org,
        "query_mode": "",
        "uniprot_accession": "",
        "uniprot_organism": "",
        "uniprot_organism_id": "",
        "enzyme_fasta": "",
        "species_warning": "",
    }
    if not gene:
        return empty

    cache_key = _uniprot_cache_key(gene, org, taxon)
    if cache is not None and cache_key in cache:
        hit = cache[cache_key]
        if isinstance(hit, dict):
            return hit

    acc = u_org = u_oid = seq = ""
    query_mode = ""
    for q, mode in _uniprot_query_attempts(gene, org, taxon):
        hit = _uniprot_search_json(q, delay)
        if hit.get("uniprot_accession") and hit.get("sequence"):
            acc = hit["uniprot_accession"]
            u_org = hit["uniprot_organism"]
            u_oid = hit["uniprot_organism_id"]
            seq = hit["sequence"]
            query_mode = mode
            break

    fasta = f">{acc} {gene} {u_org}\n{seq}" if acc and seq else ""

    warning = ""
    if org and u_org and not _organisms_match(org, u_org):
        warning = f"期望物种 {org}，UniProt 返回 {u_org}"
    if org and query_mode.endswith("+taxon"):
        warning = (warning + "; " if warning else "") + "物种查询未命中，已降级到界级检索"

    rec = {
        "gene": gene,
        "query_organism": org,
        "query_mode": query_mode or "miss",
        "uniprot_accession": acc,
        "uniprot_organism": u_org,
        "uniprot_organism_id": u_oid,
        "enzyme_fasta": fasta,
        "species_warning": warning,
    }
    if cache is not None:
        cache[cache_key] = rec
    return rec


def get_fasta_from_uniprot(
    gene_name: str,
    *,
    organism_name: str = "",
    taxonomy_id: str = "3193",
    cache: dict[str, Any] | None = None,
    delay_sec: float | None = None,
) -> str | None:
    rec = get_uniprot_entry(
        gene_name,
        organism_name=organism_name,
        taxonomy_id=taxonomy_id,
        cache=cache,
        delay_sec=delay_sec,
    )
    return rec.get("enzyme_fasta") or None


SMILES_PROGRESS_COLS = (
    "compound_query",
    "smiles_used",
    "isomeric_smiles",
    "canonical_smiles",
    "has_stereo",
    "smiles_source",
    "status",
    "updated_at",
)

_MISS_COLS = [
    "compound_query",
    "raw_examples",
    "occurrence_count",
    "roles",
    "manual_smiles",
    "synonyms_tried",
    "smiles_source",
    "llm_fill_status",
]


def _atomic_write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def _load_smiles_progress(path: Path) -> dict[str, dict[str, str]]:
    """从进度表恢复已查询的化合物 SMILES（断点续跑）。"""
    if not path.is_file():
        return {}
    out: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            q = (row.get("compound_query") or "").strip()
            if not q:
                continue
            out[q] = {
                "query": q,
                "smiles_used": (row.get("smiles_used") or "").strip(),
                "isomeric_smiles": (row.get("isomeric_smiles") or "").strip(),
                "canonical_smiles": (row.get("canonical_smiles") or "").strip(),
                "has_stereo": (row.get("has_stereo") or "N").strip(),
                "smiles_source": (row.get("smiles_source") or "").strip(),
            }
    return out


def _save_smiles_progress(path: Path, records: dict[str, dict[str, str]]) -> None:
    """将全部化合物 SMILES 查询结果写入进度表。"""
    now = time.strftime("%Y-%m-%dT%H:%M:%S")
    rows: list[dict[str, str]] = []
    for name in sorted(records.keys()):
        rec = records[name]
        rows.append(
            {
                "compound_query": name,
                "smiles_used": rec.get("smiles_used", ""),
                "isomeric_smiles": rec.get("isomeric_smiles", ""),
                "canonical_smiles": rec.get("canonical_smiles", ""),
                "has_stereo": rec.get("has_stereo", "N"),
                "smiles_source": rec.get("smiles_source", ""),
                "status": "hit" if (rec.get("smiles_used") or "").strip() else "miss",
                "updated_at": now,
            }
        )
    _atomic_write_csv(path, list(SMILES_PROGRESS_COLS), rows)


def _load_existing_miss_rows(path: Path) -> dict[str, dict[str, str]]:
    if not path.is_file():
        return {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        return {(r.get("compound_query") or "").strip(): r for r in csv.DictReader(f) if (r.get("compound_query") or "").strip()}


def _export_pubchem_miss(
    repo_root: Path,
    compound_smiles: dict[str, dict[str, str]],
    rows: list[dict[str, str]],
) -> Path:
    """导出 PubChem 未命中的化合物及出现次数（保留已有 manual_smiles / 同义词补全进度）。"""
    miss_names: set[str] = set()
    for name, rec in compound_smiles.items():
        if not rec.get("smiles_used"):
            miss_names.add(name)

    counts: dict[str, int] = {}
    role_rows: dict[str, list[str]] = {}
    for r in rows:
        for role, col in (("substrate", "底物"), ("product", "产物")):
            q = normalize_compound_name(r.get(col))
            if q and q in miss_names:
                counts[q] = counts.get(q, 0) + 1
                role_rows.setdefault(q, []).append(role)

    out = repo_root / "output" / "compounds_pubchem_miss.csv"
    existing = _load_existing_miss_rows(out)
    miss_rows: list[dict[str, str]] = []
    for name in sorted(miss_names, key=lambda x: -counts.get(x, 0)):
        prev = existing.get(name, {})
        miss_rows.append(
            {
                "compound_query": name,
                "raw_examples": prev.get("raw_examples") or name,
                "occurrence_count": str(counts.get(name, 0)),
                "roles": ",".join(sorted(set(role_rows.get(name, [])))),
                "manual_smiles": (prev.get("manual_smiles") or "").strip(),
                "synonyms_tried": (prev.get("synonyms_tried") or "").strip(),
                "smiles_source": (prev.get("smiles_source") or "").strip(),
                "llm_fill_status": (prev.get("llm_fill_status") or "").strip(),
            }
        )
    _atomic_write_csv(out, _MISS_COLS, miss_rows)
    return out


ENRICH_EXTRA_COLS = (
    "source_organism",
    "substrate_smiles",
    "substrate_smiles_isomeric",
    "substrate_has_stereo",
    "product_smiles",
    "product_smiles_isomeric",
    "product_has_stereo",
    "genbank_id",
    "enzyme_fasta",
    "uniprot_accession",
    "uniprot_organism",
    "uniprot_query_mode",
    "uniprot_species_warning",
    "sequence_source",
    "local_sequence_id",
)

def _gene_name_variants(gene: str) -> list[str]:
    g = (gene or "").strip()
    if not g:
        return []
    variants = [g]
    if g.upper().startswith("LPCYP"):
        variants.append("Lp" + g[2:])
    if g.upper().startswith("LP") and len(g) > 2:
        variants.append(g[2:])
    core = re.sub(r"^LPCYP", "CYP", g, flags=re.I)
    if core != g:
        variants.append(core)
    seen: set[str] = set()
    out: list[str] = []
    for v in variants:
        k = v.lower()
        if k not in seen:
            seen.add(k)
            out.append(v)
    return out


_NCBI_ACC_CAPTURE = (
    r"(?:XP|NP|WP|YP|AP|ZP)_\d{5,10}(?:\.\d+)?"
    r"|(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|A0A[A-Z0-9]{7,10})(?:\.\d+)?"  # UniProt
    r"|[A-Z]{1,2}\d{5,8}(?:\.\d+)?"  # KJ/KM/LC/OP/OM…
)


def scrape_genbank_accession_from_text(text: str, gene: str) -> str:
    """从文献正文/备注中打捞 GenBank 核酸或蛋白登录号（含 Materials and Methods 表）。"""
    from ncbi_protein import is_ncbi_protein_accession, normalize_genbank_accession

    body = text or ""
    if not body.strip():
        return ""
    acc_re = _NCBI_ACC_CAPTURE

    def _accept(raw: str) -> str:
        acc = normalize_genbank_accession(raw)
        return acc if is_ncbi_protein_accession(acc) else ""

    for variant in _gene_name_variants(gene):
        patterns = [
            # SbMAX1a, LC422681 / SbMAX1a; LC422681
            re.compile(
                rf"(?:^|[\s,;])(?:[A-Za-z]{{0,3}})?{re.escape(variant)}\s*[,;:]\s*"
                rf"({acc_re})",
                re.I,
            ),
            # LC422681 (SbMAX1a/CYP711A31, …) — 核酸号在前
            re.compile(
                rf"({acc_re})\s*\([^)]*{re.escape(variant)}",
                re.I,
            ),
            # SbMAX1a/CYP711A31 … LC422681 同句
            re.compile(
                rf"{re.escape(variant)}[^.\n]{{0,120}}?\b({acc_re})\b",
                re.I,
            ),
            # (SbMAX1a/CYP711A31, Sobic.…) 前接 LC422681
            re.compile(
                rf"\b({acc_re})\s*\([^)]*{re.escape(variant)}",
                re.I,
            ),
        ]
        for pat in patterns:
            m = pat.search(body)
            if m:
                hit = _accept(m.group(1))
                if hit:
                    return hit
    return ""


def resolve_genbank_accession_for_row(
    repo_root: Path,
    row: dict[str, str],
    *,
    gene: str,
) -> str:
    """优先用表内 genbank_id；否则从 ai_notes 与关联 PDF 正文中打捞。"""
    from ncbi_protein import is_ncbi_protein_accession, normalize_genbank_accession

    for key in ("genbank_id", "uniprot_accession"):
        raw = (row.get(key) or "").strip()
        if raw and is_ncbi_protein_accession(raw):
            return normalize_genbank_accession(raw)
    for blob in (row.get("ai_notes") or "", row.get("证据") or ""):
        hit = scrape_genbank_accession_from_text(blob, gene)
        if hit:
            return hit
    sf = (row.get("source_file") or "").strip()
    if sf:
        md = repo_root / "output" / "literature_from_pdf" / f"{Path(sf).stem}.md"
        if md.is_file():
            body = md.read_text(encoding="utf-8", errors="replace")
            hit = scrape_genbank_accession_from_text(body, gene)
            if hit:
                return hit
    return ""


def get_enzyme_entry_with_local_fallback(
    gene_name: str,
    *,
    organism_name: str = "",
    taxonomy_id: str = "3193",
    genbank_id: str = "",
    cache: dict[str, Any] | None = None,
    delay_sec: float | None = None,
    repo_root: Path | None = None,
) -> dict[str, str]:
    """GenBank 登录号直连 NCBI → UniProt → 本地 PCPD → NCBI 基因名兜底。"""
    from ncbi_protein import (
        fetch_ncbi_fasta_by_accession,
        is_ncbi_protein_accession,
        normalize_genbank_accession,
    )

    gb = normalize_genbank_accession(genbank_id)
    if gb and is_ncbi_protein_accession(gb):
        ncbi_acc = fetch_ncbi_fasta_by_accession(gb, cache=cache)
        if ncbi_acc.get("enzyme_fasta"):
            return ncbi_acc

    ent = get_uniprot_entry(
        gene_name,
        organism_name=organism_name,
        taxonomy_id=taxonomy_id,
        cache=cache,
        delay_sec=delay_sec,
    )
    ent.setdefault("sequence_source", "uniprot" if ent.get("enzyme_fasta") else "")
    ent.setdefault("local_sequence_id", "")
    if ent.get("enzyme_fasta"):
        return ent
    try:
        from enzyme_validate import is_auxiliary_non_cyp_enzyme, is_vague_enzyme_name
        from pcpd_sequence_db import (
            _local_fallback_enabled,
            _lookup_keys_for_gene,
            lookup_local_sequence,
        )

        if is_vague_enzyme_name(gene_name) or is_auxiliary_non_cyp_enzyme(gene_name):
            return ent
        if not _local_fallback_enabled():
            return ent
        root = repo_root or Path.cwd()
        loc = lookup_local_sequence(
            gene_name, organism_name=organism_name, repo_root=root
        )
        if not loc.get("enzyme_fasta") and (
            os.environ.get("P450_NCBI_FALLBACK") or "1"
        ).strip().lower() not in ("0", "false", "no"):
            from ncbi_protein import fetch_ncbi_protein_fasta

            for k in _lookup_keys_for_gene(gene_name):
                ncbi = fetch_ncbi_protein_fasta(k, organism_name=organism_name)
                if ncbi.get("enzyme_fasta"):
                    loc = ncbi
                    break
        if loc.get("enzyme_fasta"):
            ent["enzyme_fasta"] = loc["enzyme_fasta"]
            if not ent.get("uniprot_accession"):
                ent["uniprot_accession"] = loc.get("uniprot_accession", "")
            if not ent.get("uniprot_organism"):
                ent["uniprot_organism"] = loc.get("uniprot_organism", "")
            ent["query_mode"] = loc.get("query_mode", "pcpd_local")
            ent["sequence_source"] = loc.get("sequence_source", "pcpd_local")
            ent["local_sequence_id"] = loc.get("local_sequence_id", "")
    except Exception:
        pass
    return ent


def enrich_reaction_table(
    repo_root: Path,
    *,
    input_csv: Path | None = None,
    output_csv: Path | None = None,
) -> tuple[Path, dict[str, int]]:
    raw_in = (os.environ.get("P450_ENRICH_INPUT") or "").strip()
    if input_csv is not None:
        inp = input_csv
    elif raw_in:
        p = Path(raw_in).expanduser()
        inp = p if p.is_absolute() else (repo_root / p)
    else:
        enriched_default = repo_root / "output" / "reactions_enriched.csv"
        cleaned_default = repo_root / "output" / "reactions_cleaned.csv"
        # 默认用较新的表：避免全量重抽后仍误读旧的 reactions_enriched.csv
        if cleaned_default.is_file() and enriched_default.is_file():
            inp = (
                cleaned_default
                if cleaned_default.stat().st_mtime >= enriched_default.stat().st_mtime
                else enriched_default
            )
        elif cleaned_default.is_file():
            inp = cleaned_default
        elif enriched_default.is_file():
            inp = enriched_default
        else:
            inp = cleaned_default
    raw_out = (os.environ.get("P450_ENRICH_OUTPUT") or "").strip()
    if output_csv is not None:
        out = output_csv
    elif raw_out:
        p = Path(raw_out).expanduser()
        out = p if p.is_absolute() else (repo_root / p)
    else:
        out = repo_root / "output" / "reactions_enriched.csv"
    cache_dir = repo_root / "output" / "cache"
    smiles_cache_path = cache_dir / "pubchem_smiles.json"
    fasta_cache_path = cache_dir / "uniprot_fasta.json"
    progress_path = repo_root / "output" / "compounds_smiles_progress.csv"
    smiles_cache = _load_cache(smiles_cache_path)
    fasta_cache = _load_cache(fasta_cache_path)

    with inp.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f"输入表为空: {inp}")

    lim = _env_int("P450_ENRICH_LIMIT", 0)
    if lim > 0:
        rows = rows[:lim]

    compounds: set[str] = set()
    # (gene, organism) 去重
    enzyme_queries: set[tuple[str, str]] = set()
    enzyme_genbank: dict[tuple[str, str], str] = {}
    for r in rows:
        sq = normalize_compound_name(r.get("底物"))
        pq = normalize_compound_name(r.get("产物"))
        if sq:
            compounds.add(sq)
        if pq:
            compounds.add(pq)
        g = normalize_enzyme_query(r.get("酶") or r.get("基因"))
        if g:
            org = normalize_organism_name(r.get("source_organism") or "")
            if not org:
                org = infer_organism_from_literature_title(r.get("文献标题") or "")
            enzyme_queries.add((g, org))
            key = (g, org)
            if key not in enzyme_genbank:
                gb = resolve_genbank_accession_for_row(repo_root, r, gene=g)
                if gb:
                    enzyme_genbank[key] = gb

    taxon = (os.environ.get("P450_UNIPROT_TAXONOMY") or "3193").strip()
    stats = {
        "rows": len(rows),
        "unique_compounds": len(compounds),
        "unique_enzyme_queries": len(enzyme_queries),
        "smiles_hit": 0,
        "smiles_stereo": 0,
        "fasta_hit": 0,
        "genbank_hit": 0,
        "species_warning": 0,
    }

    print(
        f"待查询化合物 {len(compounds)} 个；酶×物种 {len(enzyme_queries)} 组（API 级联 SMILES）…"
    )
    compound_smiles = _load_smiles_progress(progress_path)
    for name in compounds:
        if name in compound_smiles:
            continue
        ck = name.lower()
        hit = smiles_cache.get(ck)
        if isinstance(hit, dict) and hit.get("query"):
            compound_smiles[name] = hit
    resumed = sum(1 for n in compounds if n in compound_smiles)
    if resumed:
        print(f"  断点续跑：进度表/缓存 已有 {resumed}/{len(compounds)} 条", flush=True)
    source_counts: dict[str, int] = {}
    flush_every = max(1, _env_int("P450_ENRICH_FLUSH_EVERY", 10))
    for i, name in enumerate(sorted(compounds), 1):
        if name in compound_smiles:
            rec = compound_smiles[name]
        else:
            rec = get_compound_from_pubchem(name, cache=smiles_cache)
            compound_smiles[name] = rec
        if rec.get("smiles_used"):
            stats["smiles_hit"] += 1
            src = (rec.get("smiles_source") or "unknown").lower()
            source_counts[src] = source_counts.get(src, 0) + 1
        if rec.get("has_stereo") == "Y":
            stats["smiles_stereo"] += 1
        if i % flush_every == 0 or i == len(compounds):
            _save_cache(smiles_cache_path, smiles_cache)
            _save_smiles_progress(progress_path, compound_smiles)
            _export_pubchem_miss(repo_root, compound_smiles, rows)
            print(f"  级联 [{i}/{len(compounds)}] 命中 {stats['smiles_hit']}（已落盘进度表）", flush=True)
    _save_cache(smiles_cache_path, smiles_cache)
    _save_smiles_progress(progress_path, compound_smiles)
    if source_counts:
        print(f"  SMILES 来源分布: {source_counts}", flush=True)

    enzyme_entries: dict[tuple[str, str], dict[str, str]] = {}
    gb_resolved = sum(1 for k in enzyme_queries if enzyme_genbank.get(k))
    if gb_resolved:
        print(f"  GenBank 登录号：已从表/文献定位 {gb_resolved}/{len(enzyme_queries)} 组", flush=True)
    for i, (gene, org) in enumerate(sorted(enzyme_queries), 1):
        ent = get_enzyme_entry_with_local_fallback(
            gene,
            organism_name=org,
            taxonomy_id=taxon,
            genbank_id=enzyme_genbank.get((gene, org), ""),
            cache=fasta_cache,
            repo_root=repo_root,
        )
        enzyme_entries[(gene, org)] = ent
        if ent.get("enzyme_fasta"):
            stats["fasta_hit"] += 1
            qm = ent.get("query_mode") or ""
            if qm.startswith("ncbi_accession") or qm.startswith("ncbi_nuccore"):
                stats["genbank_hit"] += 1
        if ent.get("species_warning"):
            stats["species_warning"] += 1
        if i % 20 == 0:
            _save_cache(fasta_cache_path, fasta_cache)
            print(f"  UniProt [{i}/{len(enzyme_queries)}] 命中 {stats['fasta_hit']}", flush=True)
    _save_cache(fasta_cache_path, fasta_cache)

    miss_path = _export_pubchem_miss(repo_root, compound_smiles, rows)
    print(f"级联未命中清单: {miss_path.resolve()}（{miss_path.stat().st_size} bytes）")

    out_fields = list(rows[0].keys()) + [
        c for c in ENRICH_EXTRA_COLS if c not in rows[0]
    ]
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=out_fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            sub_q = normalize_compound_name(r.get("底物"))
            prod_q = normalize_compound_name(r.get("产物"))
            org = normalize_organism_name(r.get("source_organism") or "")
            if not org:
                org = infer_organism_from_literature_title(r.get("文献标题") or "")
            r["source_organism"] = org
            enz_q = normalize_enzyme_query(r.get("酶") or r.get("基因"))

            sub_rec = compound_smiles.get(sub_q, {}) if sub_q else {}
            prod_rec = compound_smiles.get(prod_q, {}) if prod_q else {}
            # PubChem 未命中时保留输入表已有 SMILES（如 LLM / manual 合并结果）
            keep_sub = (r.get("substrate_smiles") or "").strip()
            keep_prod = (r.get("product_smiles") or "").strip()
            keep_sub_iso = (r.get("substrate_smiles_isomeric") or "").strip()
            keep_prod_iso = (r.get("product_smiles_isomeric") or "").strip()
            r["substrate_smiles"] = sub_rec.get("smiles_used", "") or keep_sub
            r["substrate_smiles_isomeric"] = (
                sub_rec.get("isomeric_smiles", "") or keep_sub_iso
            )
            r["substrate_has_stereo"] = sub_rec.get("has_stereo", "") or (
                r.get("substrate_has_stereo") or ""
            )
            r["product_smiles"] = prod_rec.get("smiles_used", "") or keep_prod
            r["product_smiles_isomeric"] = (
                prod_rec.get("isomeric_smiles", "") or keep_prod_iso
            )
            r["product_has_stereo"] = prod_rec.get("has_stereo", "") or (
                r.get("product_has_stereo") or ""
            )

            ent = enzyme_entries.get((enz_q, org), {}) if enz_q else {}
            gb_row = resolve_genbank_accession_for_row(repo_root, r, gene=enz_q or "")
            r["genbank_id"] = (
                ent.get("genbank_id")
                or gb_row
                or enzyme_genbank.get((enz_q, org), "")
                or r.get("genbank_id", "")
            )
            r["enzyme_fasta"] = ent.get("enzyme_fasta", "")
            r["uniprot_accession"] = ent.get("uniprot_accession", "") or r.get(
                "uniprot_accession", ""
            )
            r["uniprot_organism"] = ent.get("uniprot_organism", "")
            r["uniprot_query_mode"] = ent.get("query_mode", "")
            r["uniprot_species_warning"] = ent.get("species_warning", "")
            r["sequence_source"] = ent.get("sequence_source", "")
            r["local_sequence_id"] = ent.get("local_sequence_id", "")
            w.writerow(r)

    print(
        f"\n完成：行 {stats['rows']}；SMILES {stats['smiles_hit']}/{stats['unique_compounds']}；"
        f"含立体标记 {stats['smiles_stereo']}；FASTA {stats['fasta_hit']}/{stats['unique_enzyme_queries']}；"
        f"GenBank直连 {stats['genbank_hit']}；物种警告 {stats['species_warning']}"
    )
    print(f"输出: {out.resolve()}")
    return out, stats
